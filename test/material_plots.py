"""Draw the figures of the page "Rheology and tidal spectrum" from the numerical tests.

Run from the root with `python test/material_plots.py`. The script calls Julia with the local project. Install
proteus-mpl in the Python environment.
"""

import os
import subprocess
import tempfile
from pathlib import Path

import numpy as np
from fluid_plots import OUT, ROOT, legend, panels
from proteus_mpl.validation import save

COMMAND = "python test/material_plots.py"
LAWS = ("Maxwell", "Andrade", "Burgers", "Sundberg-Cooper")


def rheology(rows):
    """Plot the imaginary part of the modulus of 4 laws against the frequency, and the relative errors.

    The columns are the frequency times the Maxwell time, then for each law the real and imaginary parts of the closed
    form and of the code, divided by the rigid modulus.
    """
    fig, axes = panels()
    x = rows[:, 0]
    for i, law in enumerate(LAWS):
        reference, own = (
            rows[:, j] + 1j * rows[:, j + 1] for j in (4 * i + 1, 4 * i + 3)
        )
        axes[0].loglog(x, reference.imag, color=f"C{i}", label=law)
        axes[0].plot(x[::4], own.imag[::4], "x", color=f"C{i}")
        axes[1].loglog(
            x, np.maximum(np.abs(own / reference - 1), 1e-17), ".", color=f"C{i}"
        )
    axes[1].axhline(1e-12, color="0.5", ls=":", label="Test limit")
    axes[0].set(ylabel="Im μ / rigid modulus", ylim=(1e-7, 2))
    axes[1].set(ylabel="Relative error", ylim=(5e-18, 1e-11))
    for ax in axes:
        ax.set_xlabel("Frequency × Maxwell time")
    legend(fig, axes, 5)
    return fig


def spectrum(rows):
    """Plot the sum of the squared Hansen numbers against the eccentricity, and the relative errors.

    The columns are the eccentricity, the order m, the closed form and the sum over the spectrum of the code.
    """
    fig, axes = panels()
    e = np.linspace(0, 0.992, 300)
    axes[0].semilogy(
        e,
        (1 + 3 * e**2 + 3 * e**4 / 8) / (1 - e**2) ** 4.5,
        color="0.5",
        label="Closed form",
    )
    for m, marker in ((0, "s"), (2, "x")):
        ecc, _, reference, own = rows[rows[:, 1] == m].T
        style = dict(mfc="none", color=f"C{m // 2}")
        axes[0].plot(ecc, own, marker, label=f"Obliqua, m = {m}", **style)
        axes[1].semilogy(
            ecc, np.maximum(np.abs(own / reference - 1), 1e-17), marker, **style
        )
    axes[1].axhline(1e-10, color="0.5", ls=":", label="Test limit")
    axes[0].set_ylabel("Sum of the squared numbers")
    axes[1].set(ylabel="Relative error", ylim=(5e-18, 1e-8))
    for ax in axes:
        ax.set(xlabel="Eccentricity", xlim=(-0.03, 1.03))
    legend(fig, axes, 4)
    return fig


def render(folder):
    """Render the light and dark plots from the output of the Julia tests."""
    figures = (
        ("rheology", rheology, (41, 17), "closed forms"),
        ("spectrum", spectrum, (10, 4), "spectrum against closed forms"),
    )
    for name, draw, shape, test in figures:
        rows = np.loadtxt(folder / f"{name}.csv", delimiter=",")
        assert rows.shape == shape, (name, rows.shape)
        for path in save(lambda: draw(rows), name, OUT, test_id=test, command=COMMAND):
            path.write_text(path.read_text().replace(" \n", "\n"))


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as work:
        subprocess.run(
            ["julia", "--project=.", "test/runtests.jl", "unit"],
            cwd=ROOT,
            env=dict(os.environ, OBLIQUA_PLOT_DIR=work),
            check=True,
        )
        render(Path(work))
