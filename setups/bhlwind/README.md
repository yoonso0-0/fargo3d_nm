# Axisymmetric central wind

Build and run the CPU example from the repository root.

```sh
make SETUP=bhlwind PARALLEL=1 GPU=0
mpiexec -n 2 ./fargo3d setups/bhlwind/bhlwind.par
```

On macOS with Conda MPICH, use `MPICH_CC=/usr/bin/clang` before
`make` if the wrapper compiler is missing. Set `FI_PROVIDER=tcp`
before `mpiexec` if the default provider stalls during shutdown.

The example uses code units and a nonrotating frame.
A uniform stream travels along −z. The outer boundary supplies that
stream upstream and allows only outward radial flow downstream.
One periodic azimuthal cell spans the full circle. A fixed grid doubles
the radial and polar resolution from r = 1 to 3.

| Parameter | Meaning |
| --- | --- |
| GM | Gravitational parameter of the point mass at r = 0 |
| WindDensity | Density in the inner ghost cells |
| WindSpeed | Radial velocity on the r = 1 face |
| WindMach | WindSpeed divided by the wind sound speed |
| AmbientDensity | Density of the incoming stream |
| AmbientSpeed | Speed of the stream (v_inf) |
| AmbientSoundSpeed | Sound speed of the stream |

Sound speeds are adiabatic, c² = Gamma P/ρ, so the pressures are
WindDensity (WindSpeed/WindMach)²/Gamma and
AmbientDensity AmbientSoundSpeed²/Gamma.
GM reaches the potential through `-DCENTRAL_GM=GM` in bhlwind.opt.
Other setups keep GM = G MSTAR = 1. Write every real parameter with a
decimal point (1.0 or 1.0e-3, not 1 or 1e-3). Otherwise the build
declares it as an integer or a string.

At r = 1 the radial face velocity is WindSpeed at every latitude,
including during pressure work and transport.
Inner ghost cells have constant WindDensity, the wind pressure above,
and zero tangential velocity. The first active cell's density and
pressure evolve freely. The prescribed wind mass loss is
4π r_in² WindDensity WindSpeed. No gas can accrete through this
boundary. The massless entry in planets/zero.cfg supplies no gravity.

The parameters are illustrative. The default run ends at t = 0.04
and tests startup only. Check the first radial face of gasvy on both
grids for WindSpeed at every output. For longer runs, choose an outer
radius appropriate to the focusing and wind interaction scales and
keep radial ghost cells at positive radius (10 ghost cells per side).

## Passive wind tracer

This setup enables `-DPASSIVE_TRACER`. The cell-centered field
`Tracer` stores wind mass density ρC. Initially C = 0 everywhere.
The inner boundary injects C = 1 and the upstream outer boundary
supplies C = 0. Downstream, both densities are extrapolated from the
last active cell. Both have even parity at the poles.

The solver reconstructs C and transports ρC with the gas mass flux.
Fine ghost cells receive the interpolated density times the bounded
interpolated fraction. At synchronization, the solver averages ρ,
ρC and internal energy density by cell volume and normal velocities
by face area. Fine-grid fluxes replace coarse fluxes at interfaces.
There is no feedback on the gas and no explicit tracer diffusion.
Intermediate fractions can arise from numerical mixing.

For output number n and grid g, divide `gastracer{n}_grid{g}.dat`
by `gasdens{n}_grid{g}.dat` cell by cell to recover C. Grid 0 is
the base mesh. Each patch in the parameter file gets a distinct
number in declaration order, including patches on the same level.
For the default double-precision run, read
the fine grid at t = 0.04 with

```python
from pathlib import Path
import numpy as np

out = Path("outputs/bhlwind/output00002")
rho = np.fromfile(out / "gasdens2_grid1.dat").reshape(128, 64)
rho_wind = np.fromfile(out / "gastracer2_grid1.dat").reshape(rho.shape)
wind_fraction = rho_wind / rho  # [polar angle, radius]
```

To measure total wind mass, sum ρC times cell volume, excluding
coarse cells covered by the fine grid. Before wind reaches the outer
boundary the expected mass is 4π r_in² WindDensity WindSpeed t.

Use `-S 1` to restart from merged output 1. Tracer-enabled restarts
require tracer files on every grid. Older snapshots lack the wind
history needed to reconstruct them.

After the MPI build, run `python test_suite/bhlwind_tracer.py` from
the repository root. The tests check the first cell's pressure work,
independence from patch order when one patch limits the timestep,
mass conservation and fraction bounds across two refinement levels,
spherical averages, and byte-for-byte agreement after restart.
