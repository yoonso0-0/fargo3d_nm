"""Near-axis radial velocity in a free wind (-DSTAGGERED_VY).

Run from the repository root after building the double-precision MPI
bhlcyl setup. With no gravity and no stream, the wind from the mask
expands freely, so between the mask and the wind front the radial
velocity on an R face is exactly WindSpeed R / r. The stock
half-momentum transport of Vy misses this by about 13 % on the first
face off the axis. The staggered transport gets it within 0.5 %.
"""

from pathlib import Path
import sys
import tempfile

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from bhlcyl import Grid, evolve, parameters, write_case  # noqa: E402

FACES = range(1, 7)          # first six R faces off the axis
SHELL = (1.3, 2.0)           # free-wind radii sampled at t = 1, z < 0
TOLERANCE = 0.01


def check_free_wind(work):
    # A fast, cold wind on a uniform dR = dz = 0.0625 mesh. At t = 1
    # the shocked shell starts near r = 2.2.
    par = write_case(work, patches=[], GM=0.0, AmbientSpeed=0.0,
                     WindDensity=1.0, WindSpeed=4.0, WindMach=15.491933384829668,
                     Ny=64, Ymax=4.0, Nz=128, Zmin=-4.0, Zmax=4.0,
                     Ntot=4, Ninterm=4, DT=0.25)
    evolve(par)
    v_w = float(parameters(work)["WindSpeed"])
    grid = Grid(work, 0)
    vy = grid.read(work / "output00001", "vy")
    _, zc = grid.centres()
    errors = []
    for j in FACES:
        R = grid.R[j]
        r = np.hypot(R, zc)
        sample = (r > SHELL[0]) & (r < SHELL[1]) & (zc < 0)
        assert sample.sum() >= 5, f"face {j} has too few samples"
        errors.append(np.mean(vy[sample, j] / (v_w * R / r[sample]) - 1))
    print("  v_R / exact - 1 on faces 1-6:",
          " ".join(f"{e:+.4f}" for e in errors))
    np.testing.assert_allclose(errors, 0.0, atol=TOLERANCE)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(dir=".") as tmp:
        root = Path(tmp).resolve().relative_to(Path.cwd())
        check_free_wind(root / "freewind")
        print("Near-axis free-wind velocity passed.")
