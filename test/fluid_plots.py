"""Draw the figures of the page "Magma ocean" from the numerical tests.

Run from the root with `python test/fluid_plots.py`. The script calls Julia with the local project. Install
proteus-mpl in the Python environment.
"""

import os
import subprocess
import tempfile
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from porous_plots import OUT, ROOT, check_legend
from proteus_mpl.validation import save

RADIUS = 6371e3  # m


def panels():
    """Return a figure with 2 panels below a space for the legend. The text of the SVG stays text."""
    plt.rcParams["svg.fonttype"] = "none"
    plt.rcParams["font.family"] = list(
        dict.fromkeys([*plt.rcParams["font.family"], "DejaVu Sans"])
    )
    fig, axes = plt.subplots(1, 2, figsize=(7.6, 4.2))
    fig.subplots_adjust(left=0.1, right=0.97, top=0.8, bottom=0.15, wspace=0.3)
    return fig, axes


def legend(fig, axes, ncol):
    """Put 1 legend for both panels above them."""
    handles = [h for ax in axes for h in ax.get_legend_handles_labels()[0]]
    check_legend(
        fig,
        fig.legend(
            handles=handles, loc="upper center", ncol=ncol, frameon=False, fontsize=9
        ),
    )


def relative_error(own, reference):
    """Return the relative error, with 1e-17 in place of 0 so that a logarithmic axis can show it."""
    error = np.abs(own - reference) / np.abs(reference)
    return np.where(error == 0, 1e-17, error)


def ocean(rows):
    """Plot the Love numbers of an ocean without friction against LNTools, and the relative errors.

    The columns are depth (m), frequency (rad/s) and the real part of k from LNTools and from `fluid1d-relax`.
    """
    fig, axes = panels()
    for i, km in enumerate((50, 200)):
        pick = np.abs(rows[:, 0] / 1e3 - km) < 1
        _, omega, reference, own = rows[pick].T
        axes[0].plot(
            omega * 1e4, reference, "_", ms=16, color=f"C{i}", label=f"LNTools, {km} km"
        )
        axes[0].plot(
            omega * 1e4, own, "x", color=f"C{i}", label=f"fluid1d-relax, {km} km"
        )
        axes[1].semilogy(
            omega * 1e4, relative_error(own, reference), "x", color=f"C{i}"
        )
    axes[1].axhline(1e-5, color="0.5", ls=":", label="Test limit")
    axes[0].set_ylabel("Real part of k")
    axes[1].set(ylabel="Relative error", ylim=(1e-8, 1e-4))
    for ax in axes:
        ax.set(xlabel="Frequency (10⁻⁴ rad/s)", xlim=(1, 5.5))
    legend(fig, axes, 3)
    return fig


def ocean_porous(rows):
    """Plot the dissipation of an ocean on a porous layer against LNTools, and the relative errors.

    The columns are porosity, mobility (m²/(Pa s)), frequency (rad/s), then the real and imaginary parts of k from
    LNTools and from `fluid1d-relax`.
    """
    fig, axes = panels()
    porosity, mobility, omega, re_ref, im_ref, re_own, im_own = rows.T
    for i, w in enumerate(np.unique(omega)):
        for phi, style in ((0.1, "--"), (0.3, "-")):
            pick = (omega == w) & (porosity == phi)
            label = f"{w * 1e4:.1f} × 10⁻⁴ rad/s" if phi == 0.3 else None
            axes[0].loglog(
                mobility[pick], -im_own[pick], style, color=f"C{i}", label=label
            )
            axes[0].plot(mobility[pick], -im_ref[pick], "o", mfc="none", color=f"C{i}")
    for own, reference, name, marker, limit, color in (
        (re_own, re_ref, "Real part", "s", 1e-3, "C3"),
        (im_own, im_ref, "Imaginary part", "x", 2e-2, "C4"),
    ):
        error = relative_error(own, reference)
        axes[1].loglog(mobility, error, marker, mfc="none", color=color, label=name)
        axes[1].axhline(limit, color=color, ls=":", label=f"Limit, {name.lower()}")
    axes[0].set_ylabel("Minus imaginary part of k")
    axes[1].set(ylabel="Relative error", ylim=(1e-8, 1e-1))
    for ax in axes:
        ax.set(xlabel="Mobility (m²/(Pa s))", xlim=(5e-7, 2e-4))
    legend(fig, axes, 4)
    return fig


def thin_ocean(rows):
    """Plot the dissipation of a thin ocean with friction against equation 28 of Farhat et al. (2025), and the errors.

    The columns are depth (m), surface gravity (m/s²), 3/5 of the density ratio, frequency and friction rate (1/s), then
    the imaginary part of k from the equation, `fluid0d` and `fluid1d-relax`.
    """
    fig, axes = panels()
    depth, _, _, omega, drag, reference, shallow, column = rows.T
    deep = depth > 3e4
    H, gravity, xi = rows[deep][0, :3]
    w0_squared = 6 * gravity * H / RADIUS**2
    resonance = np.sqrt((1 - xi) * w0_squared)
    for i, rate in enumerate(np.unique(drag)):
        pick = deep & (drag == rate)
        axes[0].loglog(omega[pick], -column[pick], "x", color=f"C{i}")
        near = resonance + rate * np.linspace(-20, 20, 401)  # resolves the narrow peak
        x = np.sort(np.append(np.logspace(-4.7, -3.3, 150), near))
        x = x[(x > 10**-4.7) & (x < 10**-3.3)]
        k = -xi * w0_squared / (x * (x - 1j * rate) - resonance**2)  # equation 28
        axes[0].plot(x, -k.imag, color=f"C{i}", label=f"Friction {rate:.0e} 1/s")
    for own, name, marker, limit, color in (
        (shallow, "fluid0d", "s", 1e-12, "C3"),
        (column, "fluid1d-relax", "x", 1e-3, "C4"),
    ):
        error = relative_error(own, reference)
        axes[1].loglog(omega, error, marker, mfc="none", color=color, label=name)
        axes[1].axhline(limit, color=color, ls=":", label=f"Limit {name}")
    axes[0].set(xlabel="Frequency (rad/s)", ylabel="Minus imaginary part of k")
    axes[1].set(xlabel="Frequency (rad/s)", ylabel="Relative error", ylim=(3e-18, 1e-1))
    axes[1].set_xlim(axes[0].get_xlim())
    legend(fig, axes, 4)
    return fig


def render(test_file, figures, command):
    """Run the Julia file `test_file` and draw the light and dark plots from the CSV files that it stores.

    `figures` has the name, function, shape of the table and test id of each plot.
    """
    with tempfile.TemporaryDirectory() as work:
        subprocess.run(
            ["julia", "--project=.", f"test/{test_file}"],
            cwd=ROOT,
            env=dict(os.environ, OBLIQUA_PLOT_DIR=work),
            check=True,
        )
        for name, draw, shape, test in figures:
            rows = np.loadtxt(Path(work) / f"{name}.csv", delimiter=",")
            assert rows.shape == shape, (name, rows.shape)
            for path in save(
                lambda: draw(rows), name, OUT, test_id=test, command=command
            ):
                path.write_text(path.read_text().replace(" \n", "\n"))


FIGURES = (
    ("ocean", ocean, (16, 4), "Surface ocean without friction against LNTools"),
    ("ocean_porous", ocean_porous, (18, 7), "Ocean on a porous layer against LNTools"),
    (
        "thin_ocean",
        thin_ocean,
        (24, 8),
        "Thin ocean with friction against Farhat et al. (2025)",
    ),
)

if __name__ == "__main__":
    render("test_fluid_references.jl", FIGURES, "python test/fluid_plots.py")
