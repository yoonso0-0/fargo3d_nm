# Build/run environment for FARGO3D on the Princeton stellarai GPU nodes
# (8x NVIDIA B200, compute capability 10.0 = sm_100).
# Usage:  source cluster/env.sh      (from the repository root)
#
# Order matters: anaconda3 goes first so the CUDA and OpenMPI modules
# prepend ahead of it on PATH.
module purge
module load anaconda3/2025.12              # provides `python`; the build scripts call `python`, not `python3`
module load cudatoolkit/13.2               # nvcc with sm_100 support; sets CUDA_HOME
module load openmpi/cuda-13.2/gcc/5.0.10   # CUDA-aware OpenMPI 5 built against CUDA 13.2

export FARGO_ARCH=STELLARAI                # arch block added to src/makefile
export CUDA="$CUDA_HOME"                   # the makefile defaults to /usr/local/cuda otherwise
export PYTHONWARNINGS=ignore::SyntaxWarning   # silence regex-escape warnings from the old build scripts under Python 3.13
