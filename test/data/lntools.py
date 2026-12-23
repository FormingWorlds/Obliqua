"""Generate tidal k2 for the porous layer with Kamata's LNTools.

Use prog_vargrid.exe from https://doi.org/10.5281/zenodo.7804175.
The SHA256 of LNTools.tar.gz is
3df95ee0ce04dcb8727e3af635eab97a3eac2892fd06e47384d74f96f2770d57.
Omit the diagnostic print and stop at src/mod_poro.f90 line 874 to run porous models.
Build with compile.sh (gfortran, LAPACK and BLAS). From the Obliqua root run
python test/data/lntools.py /path/to/bin/prog_vargrid.exe output_files/lntools
and compare output_files/lntools/lntools.csv with test/data/lntools.csv.
Pass the executable path and an output directory. The table uses the tidal response,
with a solid lid above the porous layer. The surface of an exposed porous layer
has a different liquid boundary condition in the two codes.
"""

from __future__ import annotations

import itertools
import re
import subprocess
import sys
from pathlib import Path

INPUT = """4
1821.6, 1801.6, 1751.6, 700
cv, cp, cv, cl_st
3000, -1, 3300, 7640
60, 60, 60, 0
200, -1, 200, 200
1e30, 1e30, 1e30, 0
{phi}
3300
{melt}
200
-1
{kl}
{perm}
1.0
{alpha}
-1
-1
-1
-1
2
4.11e-5
"""


def solve(exe, folder, alpha, kl, phi, exponent, melt):
    """Calculate the complex tidal Love number for one porous layer.

    Parameters
    ----------
    exe, folder : pathlib.Path
        LNTools executable and output directory.
    alpha, phi : float
        Biot coefficient and melt volume fraction.
    kl : float
        Melt bulk modulus in GPa.
    exponent : int
        Base 10 logarithm of mobility in m²/(Pa s) at a viscosity of 1 Pa s.
    melt : float
        Intrinsic melt density in kg/m³.

    Returns
    -------
    tuple of float
        Real and imaginary parts of the degree 2 tidal Love number.
    """
    path = folder / f"{alpha}_{kl}_{phi}_{exponent}_{melt}"
    path.mkdir(parents=True, exist_ok=True)
    file = path / "model.txt"
    file.write_text(
        INPUT.format(phi=phi, melt=melt, alpha=alpha, kl=kl, perm=10.0**exponent)
    )
    assert file.read_text().splitlines()[7:10] == [str(phi), "3300", str(melt)]
    p = subprocess.run(
        [exe, file.name],
        cwd=path,
        text=True,
        capture_output=True,
        check=True,
        timeout=30,
    )
    (path / "log.txt").write_text(p.stdout + p.stderr)
    mean = re.findall(r"Mean density .*? of Layer #2: +([0-9.E+-]+)", p.stdout)
    assert (
        len(mean) == 1 and abs(float(mean[0]) - ((1 - phi) * 3300 + phi * melt)) < 0.1
    ), mean
    tidal = p.stdout.split("Tidal Love numbers:")[1].split("Load Love numbers:")[0]
    matches = re.findall(r"Re\[k\]\s*=\s*(\S+), Im\[k\]\s*=\s*(\S+)", tidal)
    assert len(matches) == 1, (path, p.stdout[-600:])
    real, imag = map(float, matches[0])
    assert real > 0 and imag < 0
    return real, imag


if __name__ == "__main__":
    exe, directory = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve()
    directory.mkdir(parents=True, exist_ok=True)
    cases = itertools.product(
        (3300, 2970, 2640),
        ((0.99, 1), (0.99, 200), (0.01, 1)),
        (0.1, 0.3),
        range(-5, -1),
    )
    with (directory / "lntools.csv").open("w") as out:
        print("alpha,Kl_GPa,phi,log10_mobility,rho_melt_kg_m3,Re_k2,Im_k2", file=out)
        for melt, (alpha, kl), phi, exponent in cases:
            real, imag = solve(
                exe, directory / "models", alpha, kl, phi, exponent, melt
            )
            print(
                alpha,
                kl,
                phi,
                exponent,
                melt,
                real,
                imag,
                sep=",",
                file=out,
                flush=True,
            )
