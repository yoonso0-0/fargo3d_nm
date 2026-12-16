"""Run from the repository root after building the double-precision MPI bhlwind setup."""

from pathlib import Path
import subprocess
import tempfile

import numpy as np


def check_mass(directory, n):
    """Integrate only the finest available cells in each spherical shell."""
    mass = 0.0
    for grid, nz, nr, outer in [(0, 64, 128, 9.0), (1, 128, 32, 2.0)]:
        def read(field):
            path = directory / f"gas{field}{n}_grid{grid}.dat"
            return np.fromfile(path, dtype=np.float64).reshape(nz, nr)

        rho, tracer = read("dens"), read("tracer")
        assert np.all(np.isfinite(rho) & (rho > 0))
        fraction = tracer / rho
        assert np.all((fraction >= -1e-12) & (fraction <= 1 + 1e-12))
        if n == 0:
            assert not np.any(tracer)

        r = np.linspace(1, outer, nr + 1)
        theta = np.linspace(0, np.pi, nz + 1)
        volume = -2 * np.pi / 3 * np.outer(np.diff(np.cos(theta)), np.diff(r**3))
        active = r[:-1] >= (2 if grid == 0 else 1)
        shell_mass = np.sum((tracer * volume)[:, active])
        if grid == 0 and n == 2:
            assert shell_mass > 1, "Wind never crossed the refinement boundary"
        mass += shell_mass

    # No wind has reached r=9 by t=0.5. The injection rate is 4 pi r_in^2 rho_w v_w.
    expected = 4 * np.pi * 4 * 4 * (n * 0.25)
    np.testing.assert_allclose(mass, expected, rtol=1e-12)


def write_case(work, patches, **overrides):
    work.mkdir(exist_ok=True)
    par = work / "test.par"
    params = Path("setups/bhlwind/bhlwind.par").read_text().split("#GRIDINFO")[0]
    overrides["OutputDir"] = str(work)
    with par.open("w") as out:
        for line in params.splitlines():
            key = line.split()[0] if line.strip() else ""
            print(f"{key} {overrides[key]}" if key in overrides else line, file=out)
        print("#GRIDINFO", *patches, sep="\n", file=out)
    return par


def evolve(par, restart=None):
    command = ["mpiexec", "-n", "2", "./fargo3d"]
    if restart is not None:
        command.extend(["-S", str(restart)])
    subprocess.run([*command, par], check=True, timeout=120)


def check_crossing(work):
    # Move the interface inward and raise the wind flux for a short crossing test.
    par = write_case(work, ["0.0 1.0 0.0 6.283185307179586 2.0 3.141592653589793 1"],
                     WindDensity=4.0, WindSpeed=4.0, Ntot=10, Ninterm=5, DT=0.05)
    evolve(par)
    for n in range(3):
        check_mass(work / f"output{n:05d}", n)

    final = work / "output00002"
    reference = work / "reference"
    final.rename(reference)
    evolve(par, restart=1)
    check_mass(final, 2)
    for path in reference.glob("gas*.dat"):
        assert path.read_bytes() == (final / path.name).read_bytes(), path.name
    print("Wind mass, fraction bounds, refinement crossing and restart passed.")


def check_pressure_work(work):
    # Initially stationary gas, matching density and pressure on both sides
    # of r=1. Only artificial viscosity accelerates the next radial face.
    dt, dr = 0.0001, 1 / 16
    evolve(write_case(work, [], GM=0.0, AmbientSpeed=0.0, WindSpeed=1.0,
                      WindMach=10.0, DT=dt, Ntot=1, Ninterm=1))
    q = 1.41**2  # CVNR^2 rho (delta v)^2
    velocity = dt * q / dr
    area = (1 + dr)**2
    volume = ((1 + dr)**3 - 1) / 3  # per unit solid angle
    # Fixed v_in=1 in the time-centered pressure work and in transport.
    term = dt / 3 * (velocity * area - 1) / volume
    energy = (0.009 + dt * q / dr) * (1 - term) / (1 + term)
    # The hot first cell is a local maximum, so its limited slope is zero.
    expected = energy + dt * (0.009 - energy * velocity * area) / volume
    actual = np.fromfile(work / "output00001/gasenergy1_grid0.dat").reshape(64, 128)
    np.testing.assert_allclose(actual[:, 0], expected, rtol=1e-13)


INNER = "0.0 1.0 0.0 6.283185307179586 3.0 3.141592653589793 1"


def check_patch_order(work):
    patches = [INNER, "0.0 5.0 0.0 6.283185307179586 7.0 3.141592653589793 1"]
    for i in range(2):
        case = work / f"order{i}"
        par = write_case(case, patches, GM=0.0, AmbientSpeed=0.0, WindSpeed=0.1,
                         WindMach=1.0, Ntot=1, Ninterm=1, DT=0.003)
        evolve(par)
        # Increase sound speed only on the inner patch. Its CFL limit must
        # apply whether it is first or last in the level's patch list.
        path = case / f"output00000/gasenergy0_grid{i+1}.dat"
        (np.fromfile(path) * 10000).tofile(path)
        evolve(par, restart=0)
        patches.reverse()

    for first, second in [(0, 0), (1, 2), (2, 1)]:
        for field in ("dens", "energy", "tracer", "vx", "vy", "vz"):
            a = work / f"order0/output00001/gas{field}1_grid{first}.dat"
            b = work / f"order1/output00001/gas{field}1_grid{second}.dat"
            assert a.read_bytes() == b.read_bytes(), (field, first)


def check_three_levels(work):
    # The wind crosses the inner edge of the upstream half-patch. Independent
    # interpolation of rho and rho*C previously gave C > 1 here at t=1.
    patches = [INNER, "0.0 1.5 0.0 6.283185307179586 2.75 1.5707963267948966 2"]
    evolve(write_case(work, patches, Ntot=20, Ninterm=5, DT=0.05))
    for n in range(1, 5):
        def read(grid, field):
            path = work / f"output{n:05d}/gas{field}{n}_grid{grid}.dat"
            return np.fromfile(path).reshape(64 if grid == 0 else 128, -1)

        mass = 0.0
        grids = [(1, 9, np.pi), (1, 3, np.pi), (1.5, 2.75, np.pi/2)]
        for grid, (lo, hi, angle) in enumerate(grids):
            rho, tracer = read(grid, "dens"), read(grid, "tracer")
            assert np.all(np.isfinite(rho) & (rho > 0))
            assert np.all((tracer/rho >= -1e-12) & (tracer/rho <= 1 + 1e-12))
            if grid < 2:
                np.testing.assert_array_equal(read(grid, "vy")[:, 0], 2.0)
            theta = np.linspace(0, angle, rho.shape[0] + 1)
            r = np.linspace(lo, hi, rho.shape[1] + 1)
            solid_angle = -2 * np.pi * np.diff(np.cos(theta))
            volume = np.outer(solid_angle, np.diff(r**3) / 3)
            if grid == 0:
                volume[:, :32] = 0
            elif grid == 1:
                volume[:64, 16:56] = 0
            mass += np.sum(tracer * volume)
        np.testing.assert_allclose(mass, 8 * np.pi * n * 0.25, rtol=1e-12)

    check_restriction(work / "output00004")


def check_restriction(snapshot):
    # First four parent cells inside the upstream patch at t=1.
    r = 1.5 + np.arange(9) / 64
    theta = np.linspace(0, np.pi/2, 129)
    solid_angle = -2 * np.pi * np.diff(np.cos(theta))
    volume = np.outer(solid_angle, np.diff(r**3) / 3)

    def read(grid, field):
        return np.fromfile(snapshot / f"gas{field}4_grid{grid}.dat").reshape(128, -1)

    def pairs(a):
        return a.reshape(64, 2, 4, 2).sum(axis=(1, 3))

    for field in ("dens", "energy", "tracer"):
        expected = pairs(read(2, field)[:, :8] * volume) / pairs(volume)
        np.testing.assert_allclose(read(1, field)[:64, 16:20], expected, atol=1e-13, rtol=1e-12)
    # The interface velocity itself belongs to the coarse grid.
    radial = read(2, "vy")[:, 2:8:2].reshape(64, 2, 3)
    weights = solid_angle.reshape(64, 2, 1)
    expected = (radial * weights).sum(axis=1) / weights.sum(axis=1)
    np.testing.assert_allclose(read(1, "vy")[:64, 17:20], expected, atol=1e-13, rtol=1e-12)
    polar = read(2, "vz")[::2, :8].reshape(64, 4, 2)
    weights = np.diff(r**2).reshape(1, 4, 2)
    expected = (polar * weights).sum(axis=2) / weights.sum(axis=2)
    np.testing.assert_allclose(read(1, "vz")[:64, 16:20], expected, atol=1e-13, rtol=1e-12)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(dir=".") as tmp:
        root = Path(tmp).resolve().relative_to(Path.cwd())
        check_pressure_work(root / "work")
        check_patch_order(root)
        check_crossing(root / "crossing")
        check_three_levels(root / "nested")
        print("Pressure work, patch ordering and spherical mesh transfers passed.")
