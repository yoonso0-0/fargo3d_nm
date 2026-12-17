# bhlwind on the stellarai cluster (GPU, plus CPU)

How to build and run the `bhlwind` setup on stellarai-amd.princeton.edu.
GPU nodes have 8× NVIDIA B200 each (compute capability 10.0, `sm_100`).
CPU nodes have 96 cores each.

FARGO3D builds with `make`, not CMake: `make` runs `scripts/make.py`, which
drives `src/makefile`. Run every command below from the repository root.

## 1. Environment

```sh
source cluster/env.sh
```

This loads three modules, in this order:

| Module | Why |
|---|---|
| `anaconda3/2025.12` | The build scripts call `python`. The system only has `python3`. |
| `cudatoolkit/13.2` | `nvcc` with `sm_100` support. Sets `CUDA_HOME`. |
| `openmpi/cuda-13.2/gcc/5.0.10` | CUDA-aware OpenMPI 5. It pulls in `hpcx-latest/hpcx-stack`. |

It also sets these variables:

- `FARGO_ARCH=STELLARAI` selects the arch block in `src/makefile`: gcc 14, `mpicc`, `nvcc -arch=sm_100`.
- `CUDA=$CUDA_HOME`.
- `PYTHONWARNINGS` silences regex warnings from the old build scripts.

The sbatch scripts source the same file, so the build and the run always
use the same modules.

## 2. Build (on the login node)

**Build on the login node, not on a compute node.** The GPU compute nodes
carry only the OpenMPI runtime, with no `mpicc` and no MPI headers. There,
`mpicc` resolves to anaconda's wrapper, which fails. The build uses
`make -j8`, which is fine on the login node.

### GPU build

```sh
source cluster/env.sh
make SETUP=bhlwind PARALLEL=1 GPU=1 MPICUDA=1
```

- It takes about 10 s and produces `./fargo3d`, linked against `libcudart.so.13` and the CUDA-aware `libmpi.so.40`.
- `MPICUDA=1` passes device pointers straight to MPI (GPU-to-GPU communication).
- Build options are sticky: they are saved in `std/.lastflags`, so a later plain `make` reuses them.
- For a clean rebuild, run `make mrproper` and then the `make` line again.
- Do not pass `jobs=N` to `make`: that path in `scripts/make.py` breaks under Python 3.

### CPU build

```sh
source cluster/env.sh
make SETUP=bhlwind PARALLEL=1 GPU=0
```

Both builds write the same `./fargo3d`. Switching between GPU and CPU means
rebuilding. If you want both binaries at once, keep two checkouts.

## 3. Run (Slurm)

Every job is submitted from the repository root. Outputs go to
`outputs/bhlwind/`, because the .par file sets `OutputDir @outputs/bhlwind`
and paths are relative to the submit directory.

### GPU: `cluster/bhlwind_gpu.sbatch`

```sh
sbatch cluster/bhlwind_gpu.sbatch                         # 1 rank, 1 B200
sbatch --ntasks=2 --gres=gpu:2 cluster/bhlwind_gpu.sbatch # 2 ranks, 2 B200s
```

- Use one MPI rank per GPU, and always change `--ntasks` and `--gres=gpu:N` together. A node has 8 GPUs.
- The GPU build must be launched with `mpirun`, even for a single rank. It picks its GPU from `OMPI_COMM_WORLD_LOCAL_RANK`, which only `mpirun` sets. The script already does this.
- The default QOS is `gpu-test` (30 min). For longer runs, override the QOS and time limit:

  ```sh
  sbatch --qos=gpu-short --time=04:00:00 cluster/bhlwind_gpu.sbatch
  ```

  | QOS | Time limit |
  |---|---|
  | `gpu-test` | 30 min |
  | `gpu-short` | 4 h |
  | `gpu-medium` | 1 day |
  | `gpu-long` | unlimited |
- The log goes to `slurm-bhlwind-gpu-<jobid>.out`. It first prints `nvidia-smi` (which should show `NVIDIA B200, 10.0`), then lines like `... runs on the GPU` for each kernel.

### CPU: `cluster/bhlwind_cpu.sbatch`

```sh
sbatch cluster/bhlwind_cpu.sbatch                 # 2 ranks
sbatch --ntasks=8 cluster/bhlwind_cpu.sbatch      # 8 ranks
```

- The default QOS is `test` (30 min). The others are `short` (4 h), `medium` (1 day) and `long`.
- The log goes to `slurm-bhlwind-cpu-<jobid>.out`.

### Restart

To restart from output *n*, add `-S n` to the `mpirun` line in the script:

```sh
mpirun -np "$SLURM_NTASKS" ./fargo3d -S 1 setups/bhlwind/bhlwind.par
```

### Monitoring

```sh
squeue -u $USER
sacct -j <jobid> -o JobID,State,Elapsed,ExitCode,NodeList
scancel <jobid>
```

## 4. Output

`outputs/bhlwind/` contains:

- `nested_meshes.txt`: the base grid (level 0) and the level-1 patch at 1 < r < 3.
- One `outputNNNNN/` directory per snapshot, holding `gas{dens,energy,vx,vy,vz,tracer}N_grid{0,1}.dat`.

Grid 0 is the base mesh, stored as 64 × 128 (θ, r). Grid 1 is the patch,
stored as 128 × 64. See `setups/bhlwind/README.md` for how to read the
tracer.

The default run goes to t = 0.04 and writes outputs 0–2. It takes a few
seconds on one B200.

This setup was verified on 2026-12-16 with these results:

- 1 GPU and 2 GPUs: bitwise identical.
- GPU against a 2-rank CPU build: the largest relative difference was 6e-16.

Quick checks on a good run:

- The injected wind mass, Σ tracer × cell volume using the finest cell available at each radius, equals 4π r_in² ρ_w v_w t: 0.5027 at t = 0.02 and 1.0053 at t = 0.04.
- On the fine grid, `gasvy` (radial velocity) on the inner face equals `WindSpeed` (2.0).

## 5. Source changes made for this build

These changes are in tracked files:

| File | Change |
|---|---|
| `src/makefile` | New `STELLARAI` arch block: gcc/mpicc, `nvcc -arch=sm_100`, `ENVRANK=OMPI_COMM_WORLD_LOCAL_RANK`. |
| `setups/bhlwind/bhlwind.opt` | `BLOCK_X/Y/Z` defines for `GPU=1`. Every GPU build requires them. |
| `src/prototypes.h` | Prototypes for 8 `extern "C"` functions in `.cu` files (`EXECUP`, `EXECDOWN`, `DOWNFLUX`, …). GCC 14 rejects implicit declarations. |
| `src/defout.c` | **Memory-corruption fix.** See below. |
| `src/define.h`, `src/allocate.c`, `src/lowtasks.cu`, `src/copy_field.c`, `src/cpvel.c` | **GPU layout fix for Nx = 1.** See below. |
| `src/select_device.c` | **Multi-GPU fix.** See below. |

**`OutputDir @...` overflow (`src/defout.c`).** With an output directory
that starts with `@`, `SubsDef()` copied up to 999 bytes into the 512-byte
`OUTPUTDIR` parameter. `strncpy` zero-pads the rest of the buffer, so it
zeroed the globals stored after `OUTPUTDIR`: `NX`, `NY`, `NZ`, `NTOT`,
`NINTERM`, `GM`, `GAMMA`, `FUNCARCHFILE`, `INHIBREFDIM*` and others. On
this toolchain the GPU run then segfaulted. The faulty code is shared by
CPU and GPU builds, so any build can be hit, depending on where the linker
places those globals. It is worth re-checking any earlier run that used
`OutputDir @...`: compare its `variables.par` against the .par file.

**GPU memory layout when Nx = 1 (`GPU_YZ_LAYOUT` in `src/define.h`).**
bhlwind is built with `-DX -DNOGHOSTX` and Nx = 1. For that case the patch
descriptors (`J_create_fluid.c`) store fields in the padded 3D layout
`l = i + j*Pitch_gpu + k*Stride_gpu`, with Pitch_gpu = 64. That is the
layout the kernels use. However, `CreateField` and every host↔device and
device↔device copy switched to a y-contiguous 2D layout whenever
`Nx+2*NGHX == 1`. As a result:

- copies into legacy `Field`s (for example `Total_Density`) ran past the end of their allocation, which caused the error `Error 1 in Host2Dev3D()`;
- copies of the patch fields scrambled the data.

These routines now choose their layout with `GPU_YZ_LAYOUT`, which is false
whenever X is compiled in. Builds without X keep the old behaviour. The
same edit fixes a typo: `Host2Dev3D` and `Dev2Host3D` guarded `Nz` with
`#ifdef Y` where `#ifdef Z` belongs.

**Every rank on GPU 0 (`src/select_device.c`).** Commit 4490200 changed
the guard around `SelectDevice()` in `main.c` from upstream's
`#ifndef MPICUDA` to `#ifdef MPICUDA`. So CUDA-aware runs called it after
`MPI_Init`. It then did two things:

1. It re-chose the device with `cudaChooseDevice`, which put every rank on the same GPU and overrode the per-rank choice made by `EarlyDeviceSelection()`.
2. It called `cudaDeviceReset()`, which tore down the context in which OpenMPI had already created CUDA resources. Multi-rank runs then segfaulted in `MPI_Finalize`.

`SelectDevice()` now keeps the early per-rank device and skips the reset
in MPICUDA builds. It still prints the device information.

Performance note: with Nx = 1 this layout keeps one 512-byte row per (j, k)
cell, so GPU memory accesses along y are strided. That is irrelevant for the
default resolution, but it limits efficiency at high resolution.
