"""Run from the repository root after building the double-precision MPI bhlcyl setup."""

from pathlib import Path
import subprocess
import tempfile

import numpy as np

PATCHES = ["0.0 -3.0 3.0 3.0 1", "0.0 -1.5 1.5 1.5 2"]
FIELDS = ("dens", "energy", "vy", "vz")


def write_case(work, patches=PATCHES, **overrides):
    work.mkdir(parents=True, exist_ok=True)
    par = work / "test.par"
    params = Path("setups/bhlcyl/bhlcyl.par").read_text().split("#GRIDINFO")[0]
    overrides["OutputDir"] = str(work)
    with par.open("w") as out:
        for line in params.splitlines():
            key = line.split()[0] if line.strip() else ""
            print(f"{key} {overrides.pop(key)}" if key in overrides else line, file=out)
        for key, value in overrides.items():
            print(f"{key} {value}", file=out)
        print("#GRIDINFO", *patches, sep="\n", file=out)
    return par


def evolve(par, ranks=2, restart=None):
    command = ["mpiexec", "-n", str(ranks), "./fargo3d", "-m"]
    if restart is not None:
        command.extend(["-S", str(restart)])
    subprocess.run([*command, par], check=True, timeout=300,
                   stdout=subprocess.DEVNULL)


def parameters(work):
    params = {}
    for line in (work / "test.par").read_text().split("#GRIDINFO")[0].splitlines():
        words = line.split()
        if len(words) >= 2 and not words[0].startswith("#"):
            params[words[0]] = words[1]
    return params


class Grid:
    """Active-cell edges of one grid, read from domain_<g>_{y,z}.dat."""

    def __init__(self, work, number):
        def edges(axis):
            e = np.loadtxt(work / f"domain_{number}_{axis}.dat")
            return e[10:-10]  # NGHY = NGHZ = 10

        self.R, self.z = edges("y"), edges("z")
        self.number = number
        self.shape = (len(self.z) - 1, len(self.R) - 1)

    def read(self, snapshot, field):
        n = int(snapshot.name[-5:])
        path = snapshot / f"gas{field}{n}_grid{self.number}.dat"
        return np.fromfile(path).reshape(self.shape)

    def centres(self):
        return 0.5 * (self.R[1:] + self.R[:-1]), 0.5 * (self.z[1:] + self.z[:-1])

    def volume(self):
        return np.outer(np.diff(self.z), np.pi * np.diff(self.R**2))


def masks(grid, radius):
    """Masked cells, and faces (stored at lower edges) touching a masked cell."""
    Rc, zc = grid.centres()
    # Centre of the cell below each lower face, including the first ghost.
    Rb = np.concatenate([[2 * Rc[0] - Rc[1]], Rc[:-1]])
    zb = np.concatenate([[2 * zc[0] - zc[1]], zc[:-1]])
    cell = np.add.outer(zc**2, Rc**2) < radius**2
    yface = cell | (np.add.outer(zc**2, Rb**2) < radius**2)
    zface = cell | (np.add.outer(zb**2, Rc**2) < radius**2)
    return cell, yface, zface


def check_wind_state(work, snapshot, ngrids):
    p = {k: float(v) for k, v in parameters(work).items()
         if k.startswith(("Wind", "Gamma"))}
    rw, rho_w, v_w = p["WindRadius"], p["WindDensity"], p["WindSpeed"]
    c2 = (v_w / p["WindMach"])**2
    e_w = rho_w * c2 / (p["Gamma"] * (p["Gamma"] - 1))
    for g in range(ngrids):
        grid = Grid(work, g)
        rho, e, vy, vz = (grid.read(snapshot, f) for f in FIELDS)
        assert np.all(np.isfinite(rho) & (rho > 0) & np.isfinite(e) & (e > 0)), (
            f"{snapshot.name} grid {g} has invalid density or internal energy"
        )
        assert np.all(np.isfinite(vy) & np.isfinite(vz))
        np.testing.assert_array_equal(vy[:, 0], 0.0)  # axis
        cell, yface, zface = masks(grid, rw)
        assert cell.any(), f"grid {g} has no masked cells"
        np.testing.assert_array_equal(rho[cell], rho_w)
        np.testing.assert_allclose(e[cell], e_w, rtol=1e-14)
        Rc, zc = grid.centres()
        R, Z = np.meshgrid(grid.R[:-1], zc)
        np.testing.assert_allclose(vy[yface], (v_w * R / np.hypot(R, Z))[yface], rtol=1e-14, atol=1e-15)
        R, Z = np.meshgrid(Rc, grid.z[:-1])
        np.testing.assert_allclose(vz[zface], (v_w * Z / np.hypot(R, Z))[zface], rtol=1e-14, atol=1e-15)


def active_mass(work, snapshot, ngrids, radius):
    """Mass outside the mask, using only the finest grid that covers each cell."""
    mass = 0.0
    for g in range(ngrids):
        grid = Grid(work, g)
        Rc, zc = grid.centres()
        use = ~masks(grid, radius)[0]
        if g + 1 < ngrids:
            child = Grid(work, g + 1)
            inside_R = (Rc > child.R[0]) & (Rc < child.R[-1])
            inside_z = (zc > child.z[0]) & (zc < child.z[-1])
            use &= ~np.outer(inside_z, inside_R)
        mass += np.sum((grid.read(snapshot, "dens") * grid.volume())[use])
    return mass


def check_wind_mass(work):
    # Before the disturbance reaches the outer boundary, the external mass
    # grows by 4 pi Rw^2 rho_w v_w t and the flow is spherically symmetric.
    par = write_case(work, GM=0.0, AmbientSpeed=0.0, Ntot=20, Ninterm=10, DT=0.05)
    evolve(par)
    for n in (1, 2):
        check_wind_state(work, work / f"output{n:05d}", 3)
    m0 = active_mass(work, work / "output00000", 3, 1.0)
    rates = []
    for n in (1, 2):
        m = active_mass(work, work / f"output{n:05d}", 3, 1.0)
        rates.append((m - m0) / (n * 0.5))
    expected = 4 * np.pi * 1.0 * 2.0
    print(f"  wind mass rate {rates[0]:.4f}, {rates[1]:.4f} (expected {expected:.4f})")
    np.testing.assert_allclose(rates, expected, rtol=0.02)

    # At t = 1, sample the first radial column and oblique rays at the
    # same spherical radius in the freely expanding wind.
    grid = Grid(work, 2)
    density = grid.read(work / "output00002", "dens")
    R, z = grid.centres()
    radius = 1.45
    off_axis = np.flatnonzero((R >= 0.25 * radius) & (R <= 0.9 * radius))
    columns = np.r_[0, off_axis]
    z_samples = np.sqrt(radius**2 - R[columns]**2)
    for sign in (-1, 1):
        polar, *oblique = [np.interp(sign * zs, z, density[:, j])
                           for zs, j in zip(z_samples, columns)]
        reference = np.median(oblique)
        print(f"  wind polar density bias (z sign {sign:+d}) {polar / reference - 1:+.2%}")
        np.testing.assert_allclose(polar, reference, rtol=0.025)


def check_light_wind(work):
    # A fast, light wind near a refinement corner. The old staggered
    # iteration spread ghost NaNs to active faces before t = 0.15.
    par = write_case(work, GM=3.75,
                     WindDensity=0.00009521135, WindSpeed=94.5265457802, WindMach=5.0,
                     Ny=30, Ymax=6.0, Nz=60, Zmin=-6.0, Zmax=6.0,
                     CFL=0.3, DT=0.005, Ntot=40, Ninterm=10)
    evolve(par, ranks=1)
    for n in range(5):
        check_wind_state(work, work / f"output{n:05d}", 3)


def check_restriction(work, snapshot, ambient_density):
    """Coarse cells within MEANWIDTH = 4 cells of an internal patch edge hold
    the volume (cells) or area (faces) mean of the fine cells. Deeper coarse
    cells keep their own solution; only interface fluxes are corrected."""
    for parent, child in [(0, 1), (1, 2)]:
        cg, fg = Grid(work, parent), Grid(work, child)
        # Parent cells covered by the child.
        j0, j1 = np.searchsorted(cg.R, fg.R[[0, -1]])
        k0, k1 = np.searchsorted(cg.z, fg.z[[0, -1]])
        assert np.allclose(cg.R[[j0, j1]], fg.R[[0, -1]]) and np.allclose(cg.z[[k0, k1]], fg.z[[0, -1]])
        nz, ny = k1 - k0, j1 - j0
        # Band of covered cells next to internal edges (R = 0 is the axis).
        jj, kk = np.meshgrid(np.arange(ny), np.arange(nz))
        band = (jj >= ny - 4) | (kk < 4) | (kk >= nz - 4)
        if fg.R[0] > 0:
            band |= jj < 4
        cell, yface, zface = (m[k0:k1, j0:j1] for m in masks(cg, 1.0))
        vol = fg.volume()

        def pairs(a):
            return a.reshape(nz, 2, ny, 2).sum(axis=(1, 3))

        for field in ("dens", "energy"):
            expected = pairs(fg.read(snapshot, field) * vol) / pairs(vol)
            actual = cg.read(snapshot, field)[k0:k1, j0:j1]
            check = band & ~cell
            np.testing.assert_allclose(actual[check], expected[check], rtol=1e-13,
                                       err_msg=f"{field} grid {parent}")
            if field == "dens":
                change = np.abs(actual[check] / ambient_density - 1).max()
                assert change > 1e-2, f"band of grid {parent} is undisturbed"
        # Faces between two band cells. Fine faces on even indices coincide.
        below_y = np.roll(band, 1, axis=1); below_y[:, 0] = False
        below_z = np.roll(band, 1, axis=0); below_z[0, :] = False
        dz = np.diff(fg.z).reshape(nz, 2, 1)
        vy = fg.read(snapshot, "vy")[:, ::2].reshape(nz, 2, ny)
        expected = (vy * dz).sum(axis=1) / dz.sum(axis=1)
        actual = cg.read(snapshot, "vy")[k0:k1, j0:j1]
        check = band & below_y & ~yface
        np.testing.assert_allclose(actual[check], expected[check], rtol=1e-13, atol=1e-14,
                                   err_msg=f"vy grid {parent}")
        area = np.diff(fg.R**2).reshape(1, ny, 2)
        vz = fg.read(snapshot, "vz")[::2, :].reshape(nz, ny, 2)
        expected = (vz * area).sum(axis=2) / area.sum(axis=2)
        actual = cg.read(snapshot, "vz")[k0:k1, j0:j1]
        check = band & below_z & ~zface
        np.testing.assert_allclose(actual[check], expected[check], rtol=1e-13, atol=1e-14,
                                   err_msg=f"vz grid {parent}")


def check_default(root):
    """Default parameters except the end time: wind state, restriction,
    rank independence and restart."""
    # Run to t = 1 so that the wind disturbs the restricted bands.
    runs = {}
    for ranks in (1, 2):
        work = root / f"ranks{ranks}"
        evolve(write_case(work, Ntot=20, Ninterm=10), ranks=ranks)
        runs[ranks] = work
        for n in range(3):
            check_wind_state(work, work / f"output{n:05d}", 3)
        check_restriction(work, work / "output00002", 1.0)

    # The domain is split along z, so this exercises the merged output.
    for n in range(3):
        for g in range(3):
            for field in FIELDS:
                name = f"output{n:05d}/gas{field}{n}_grid{g}.dat"
                a, b = (runs[r] / name for r in (1, 2))
                assert a.read_bytes() == b.read_bytes(), name

    work = runs[2]
    reference = work / "reference"
    (work / "output00002").rename(reference)
    evolve(work / "test.par", ranks=2, restart=1)
    files = sorted(reference.glob("gas*.dat"))
    assert len(files) == 3 * len(FIELDS)
    for path in files:
        assert path.read_bytes() == (work / "output00002" / path.name).read_bytes(), path.name


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(dir=".") as tmp:
        root = Path(tmp).resolve().relative_to(Path.cwd())
        check_default(root / "default")
        print("Wind state, restriction, 1 vs 2 ranks and restart passed.")
        check_wind_mass(root / "mass")
        print("Wind mass injection and polar density checks passed.")
        check_light_wind(root / "light_wind")
        print("Light-wind refinement-corner regression passed.")
