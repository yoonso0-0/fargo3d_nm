# Axisymmetric central wind on an (R, z) mesh

Build and run the CPU example from the repository root.

```sh
make SETUP=bhlcyl PARALLEL=1 GPU=0
mpiexec -n 2 ./fargo3d setups/bhlcyl/bhlcyl.par
```

On macOS with Conda MPICH, use `MPICH_CC=/usr/bin/clang` before
`make` if the wrapper compiler is missing. Set `FI_PROVIDER=tcp`
before `mpiexec` if the default provider stalls during shutdown.

This is the cylindrical counterpart of `setups/bhlwind`. The build
has no azimuthal dimension at all (`-DY -DZ`, no `-DX`), so there is
no azimuthal velocity, no azimuthal momentum and no `Nx`, `NOGHOSTX`
or `InhibRefDim1` to manage. Y is the cylindrical radius R, from the
axis R = 0, and Z is z. The example uses code units and a
nonrotating frame. A uniform stream enters at z = Zmin and travels
along +z. A point mass GM sits at the origin.

| Parameter | Meaning |
| --- | --- |
| GM | Gravitational parameter of the point mass at the origin |
| WindRadius | Radius r_w of the wind region, r = sqrt(R² + z²) |
| WindDensity | Uniform wind density inside r_w |
| WindSpeed | Radial wind speed v_w |
| WindMach | WindSpeed divided by the wind sound speed |
| AmbientDensity | Density of the incoming stream |
| AmbientSpeed | Speed of the stream (v_inf) |
| AmbientSoundSpeed | Sound speed of the stream |

Sound speeds are adiabatic, c² = Gamma P/ρ. GM reaches the
potential through `-DCENTRAL_GM=GM` in bhlcyl.opt. Write every real
parameter with a decimal point (1.0 or 1.0e-3, not 1 or 1e-3).
Otherwise the build declares it as an integer or a string.

## Wind region

`-DWIND_MASK` (src/wind_mask.c) overwrites every cell whose centre
has r < WindRadius with the prescribed wind state

    ρ = WindDensity,         v = WindSpeed r̂,
    c = WindSpeed/WindMach,  P = ρ c²/Gamma.

Every face of such a cell receives the radial wind velocity at the
face centre, so all flow out of the region is prescribed. Gas that
enters the region is replaced, so the region also acts as the sink.
The overwrite runs at the end of every boundary update. That is
after every ghost fill, before the pressure work, between the
source step and transport, and after the final source half-step, on
every patch of every level. The first ghost fill comes before
output 0, so every snapshot shows the wind state inside r_w.

The nominal wind mass loss rate at the mask surface is
4π WindRadius² WindDensity WindSpeed.
The boundary of the region is a staircase of cells, so resolve
r_w with several cells on the finest level that covers it. In the
default nesting the finest level has 32 cells per r_w.
Exclude masked cells when measuring the mass of the evolved flow.

## Boundaries

The axis R = 0 is reflecting: ρ, e and Vz are even, Vy is odd, and
Vy = 0 on the axis face. The outer radius and the upstream edge
z = Zmin hold the ambient stream. The downstream edge z = Zmax
copies the last active cell and allows only outflow. All templates
live in this directory's boundaries.txt, which replaces
std/boundaries.txt for this setup instead of adding to it.

## Flow near the axis

In builds with CYLINDRICAL and no X, the van Leer reconstruction of
the R sweep (src/vanleer_y_a.c, src/vanleer_y_b.c) places each cell's
value at its volume centroid in R, not at its midpoint. The two differ
most next to the axis: the centroid of the first cell is at 2/3 of its
width. Slopes use the Mignone (2014) limiter for unequal centroid
spacing. In a free-wind benchmark with the original inverse-square mask,
no gravity and no stream, the density in
the first cells off the axis exceeds the density at the same spherical
radius farther out by 4.1 % with the midpoint reconstruction, and by
2.1 % with the centroid one.

The stock code carries Vy as two half-cell momenta and moves both
with the mean of the cell's two face mass fluxes. Next to the axis the
mass flux through an R face grows as R², so that mean is twice the
right flux in the first cell. The first faces off the axis then lose
too much radial momentum, gas collects on the axis, and the BHL bow
shock and contact form a spurious nose there.

`-DSTAGGERED_VY` (src/stagvy.c, set in bhlcyl.opt) replaces the R
sweep of the two half momenta. It updates Vy on control volumes
centred on the R faces, from one cell centre to the next.

- A cell's mass flux is split between its two halves in proportion to
  their volumes.
- The momentum includes the first moment of a limited linear Vy
  profile, so a linear Vy is advected exactly.
- The result goes back into the stock half momenta, so the z sweep,
  the pressure step and nested-mesh synchronisation are unchanged.

In the original inverse-square mask benchmark, the error in Vy on
the first R face off the axis is −13 % with the stock scheme, −6.4 %
with centroid reconstruction alone, and +0.1 % with both. The axis
density bias above falls to −0.03 % with both. With both, the BHL bow
shock and contact cross the axis flat, as in a 3D Cartesian run at
the same resolution.

`-DSTAGGERED_VY` works only in CPU builds without X. A GPU=1 build
stops with an error while it is set; remove it from bhlcyl.opt to get
the stock scheme. The staggered sweep holds the input velocities on radial
ghost faces outside the patch fixed during its slope iterations. Fluxes of
Vy momentum are not corrected where the R edge meets coarser cells.

## Nested meshes

The GRIDINFO lines have only the two dimensions that exist:
`Rmin zmin Rmax zmax level`. Patches may touch the axis. Each must
lie inside its parent with at least 5 parent cells to spare from
the parent's other edges. The grids actually built are listed in
`<OutputDir>/nested_meshes.txt`.

When levels are synchronised, a coarse cell takes the volume average
of the fine cells it contains, and a coarse face takes the area
average of the coincident fine faces. This happens only in the band
of 4 coarse cells inside each internal patch edge. Deeper coarse
cells under a patch keep their own coarse solution, while fine
fluxes replace coarse fluxes at the patch edges. For analysis, use
the finest grid that covers each point.

MPI splits every grid along z only. Keep at least 10 cells per rank
in z on every level.

## Reading the output

For output number n and grid g, `gasdens{n}_grid{g}.dat` holds
Nz × Ny doubles ([z][R]). Grid 0 is the base mesh. Each patch gets
the next number in declaration order. Cell edges, including 10 ghost
cells on each side, are in `domain_{g}_y.dat` (R) and
`domain_{g}_z.dat` (z). Vy is stored on the lower R face of each
cell and Vz on the lower z face.

```python
from pathlib import Path
import numpy as np

out = Path("outputs/bhlcyl")
R = np.loadtxt(out / "domain_2_y.dat")[10:-10]
z = np.loadtxt(out / "domain_2_z.dat")[10:-10]
rho = np.fromfile(out / "output00002/gasdens2_grid2.dat").reshape(len(z) - 1, len(R) - 1)
volume = np.outer(np.diff(z), np.pi * np.diff(R**2))  # full 2π in azimuth
```

The default parameters are illustrative. The default run ends at
t = 0.2 and only tests startup. No tracer, accretion-rate diagnostic
or GPU run is provided or tested for this setup. GPU builds also
need `-DSTAGGERED_VY` removed (see above).

## Tests

After the MPI build, run `python test_suite/bhlcyl.py` from the
repository root. It checks the following:

- the exact wind state in masked cells and faces on every grid;
- Vy = 0 on the axis;
- the volume and area averages in the restriction bands of both levels;
- byte-for-byte agreement of merged output between 1 and 2 ranks;
- byte-for-byte agreement after a 2-rank restart from merged output;
- the wind mass growth against 4π r_w² ρ_w v_w, within 2 %;
- the free-wind density on the axis against off-axis cells at the
  same spherical radius, within 2.5 %;
- finite evolved fields in a fast, light wind at a refinement corner.

`python test_suite/bhlcyl_axis.py` runs the free wind on a uniform
mesh and checks Vy on the first six R faces off the axis against the
exact wind velocity, within 1 %. The stock scheme fails it.
