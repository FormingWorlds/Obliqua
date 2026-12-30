"""Draw the figures of the page "Rheology and tidal spectrum" from the numerical tests.

Run from the root with `python test/material_plots.py`. The script calls Julia with the local project. Install
proteus-mpl in the Python environment.
"""

import numpy as np
from fluid_plots import legend, panels, relative_error, render

COMMAND = "python test/material_plots.py"
LAWS = ("Maxwell", "Andrade", "Burgers", "Sundberg-Cooper")


def rheology(rows):
    """Plot the imaginary part of the modulus of 4 laws against the frequency, and the largest relative error.

    The columns are the frequency times the Maxwell time, for each law the real and imaginary parts from the sum of
    compliances and from the code, divided by the rigid modulus, and the largest relative error of a part.
    """
    fig, axes = panels()
    x, error = rows[:, 0], np.maximum(rows[:, -1], 1e-17)
    # each law has 4 columns, the imaginary parts are the second and the fourth
    reference, own = rows[:, 2:-1:4], rows[:, 4:-1:4]
    for i, law in enumerate(LAWS):
        axes[0].loglog(x, reference[:, i], color=f"C{i}", label=law)
        axes[0].plot(x[::4], own[::4, i], "x", color=f"C{i}")
    axes[1].loglog(x, error, ".", color="0.5", label="Largest error")
    axes[1].axhline(1e-12, color="0.5", ls=":", label="Test limit")
    axes[0].set(ylabel="Im μ / rigid modulus", ylim=(1e-7, 2))
    axes[1].set(ylabel="Relative error", ylim=(5e-18, 1e-11))
    for ax in axes:
        ax.set_xlabel("Frequency × Maxwell time")
    legend(fig, axes, 6)
    return fig


def spectrum(rows):
    """Plot the sum of the squared Hansen coefficients against the eccentricity, and the relative errors.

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
        axes[1].semilogy(ecc, relative_error(own, reference), marker, **style)
    axes[1].axhline(1e-10, color="0.5", ls=":", label="Test limit")
    axes[0].set_ylabel("Sum of the squared coefficients")
    axes[1].set(ylabel="Relative error", ylim=(5e-18, 1e-8))
    for ax in axes:
        ax.set(xlabel="Eccentricity", xlim=(-0.03, 1.03))
    legend(fig, axes, 4)
    return fig


RHEOLOGY = (
    (
        "rheology",
        rheology,
        (41, 18),
        "Viscoelastic laws against the sum of compliances",
    ),
)
SPECTRUM = (("spectrum", spectrum, (10, 4), "spectrum against closed forms"),)

if __name__ == "__main__":
    render("test_rheology_laws.jl", RHEOLOGY, COMMAND)
    render("test_hansen.jl", SPECTRUM, COMMAND)
