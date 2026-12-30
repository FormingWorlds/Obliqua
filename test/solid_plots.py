"""Draw the figures of the page "Solid layers" from the numerical tests.

Run from the root with `python test/solid_plots.py`. The script calls Julia with the local project. Install
proteus-mpl in the Python environment.
"""

import csv
import os
import subprocess
import tempfile
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from porous_plots import check_legend
from proteus_mpl.validation import save

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "docs/src/assets/validation"
COMMAND = "python test/solid_plots.py"
LAWS = ("maxwell", "andrade", "burgers")


def error(love, solver, part):
    """Return the relative error of the real (0) or imaginary (1) part. Solver 1 is the first after the reference."""
    return np.abs(love[:, 2 * solver + part] / love[:, part] - 1)


def set_fonts():
    """Keep the text of the SVG as text, with a fallback font for subscripts."""
    plt.rcParams["svg.fonttype"] = "none"
    plt.rcParams["font.family"] = list(
        dict.fromkeys([*plt.rcParams["font.family"], "DejaVu Sans"])
    )


def alma3(love):
    """Plot the degree 2 tidal Love number against the period, and the largest relative errors of all 120 values.

    The limits are the tolerances in `test_solid_references.jl`.
    """
    set_fonts()
    with open(ROOT / "test/data/alma3.csv", newline="") as f:
        rows = list(csv.DictReader(f))
    period = np.array([float(r["period_kyr"]) for r in rows])
    fig, axes = plt.subplots(2, 2, figsize=(7.6, 6.4), sharex=True)
    fig.subplots_adjust(
        left=0.12, right=0.97, top=0.86, bottom=0.1, hspace=0.12, wspace=0.32
    )
    handles = []
    for i, law in enumerate(LAWS):
        case = [r["law"] == law and r["kind"] == "tide" and r["n"] == "2" for r in rows]
        for part, sign in ((0, 1), (1, -1)):
            ax = axes[0, part]
            ax.plot(period[case], sign * love[case, 2 + part], color=f"C{i}")
            ax.plot(
                period[case], sign * love[case, part], "o", mfc="none", color=f"C{i}"
            )
        handles.append(
            Line2D([], [], color=f"C{i}", label=f"solid1d, {law.capitalize()}")
        )
    handles.append(
        Line2D([], [], color="0.5", marker="o", mfc="none", ls="none", label="ALMA3")
    )
    periods = np.unique(period)
    solvers = (
        ("solid1d", "s", (1e-6, 1e-5)),
        ("solid1d-relax", "x", (1e-3, 5e-3)),
    )
    for part in (0, 1):
        ax = axes[1, part]
        for solver, (name, marker, limits) in enumerate(solvers, start=1):
            err = error(love, solver, part)
            worst = [err[period == p].max() for p in periods]
            color = f"C{solver + 2}"
            ax.plot(periods, worst, marker, color=color, label=f"{name} error")
            ax.axhline(limits[part], color=color, ls=":", label=f"{name} limit")
        ax.set(xscale="log", yscale="log", ylim=(1e-11, 1e-1), xlabel="Period (kyr)")
    axes[0, 0].set_ylabel("Re k₂")
    axes[0, 1].set(ylabel="−Im k₂", yscale="log")
    axes[1, 0].set_ylabel("Error of Re")
    axes[1, 1].set_ylabel("Error of Im")
    handles += axes[1, 0].get_legend_handles_labels()[0]
    check_legend(
        fig,
        fig.legend(
            handles=handles, loc="upper center", ncol=4, frameon=False, fontsize=8.5
        ),
    )
    return fig


def lntools(love):
    """Plot the relative error of every Love number of the table of LNTools.

    The limits are the tolerances in `test_solid_references.jl`; `fluid1d-relax` has the limit of `solid1d-relax`.
    """
    set_fonts()
    fig, axes = plt.subplots(1, 2, figsize=(7.6, 4.2), sharey=True)
    fig.subplots_adjust(left=0.11, right=0.97, top=0.82, bottom=0.14, wspace=0.08)
    number = np.arange(1, len(love) + 1)
    limit_shooting = np.where((number >= 37) & (number <= 40), 3e-5, 1e-6)
    for part, ax in enumerate(axes):
        for solver, (name, marker, limit, limit_label) in enumerate(
            (
                ("solid1d", "s", limit_shooting, "Limit solid1d"),
                ("solid1d-relax", "x", 1e-3, "Limit solid1d-relax and fluid1d-relax"),
                ("fluid1d-relax", "o", None, None),
            )
        ):
            shown = np.isfinite(love[:, 2 * solver + 2 + part])
            if part:  # an elastic case has no imaginary part; 1e-14 is the absolute limit of the test
                shown &= np.abs(love[:, 1]) > 1e-14
            ax.semilogy(
                number[shown],
                error(love[shown], solver + 1, part),
                marker,
                mfc="none",
                color=f"C{solver}",
                label=name,
            )
            if limit is not None:
                ax.step(
                    number,
                    np.broadcast_to(limit, number.shape),
                    where="mid",
                    color=f"C{solver}",
                    ls=":",
                    label=limit_label,
                )
        ax.set(xlabel="Case", ylim=(1e-11, 1e-2))
        ax.set_title("Imaginary part" if part else "Real part", fontsize=11)
    axes[0].set_ylabel("Relative error")
    check_legend(
        fig,
        fig.legend(
            *axes[0].get_legend_handles_labels(),
            loc="upper center",
            ncol=3,
            frameon=False,
            fontsize=9,
        ),
    )
    return fig


def sphere(love):
    """Plot the tidal Love numbers of a uniform sphere against its rigidity, and the relative errors.

    The columns are solver (1 for solid1d, 0 for fluid1d-relax), degree, rigidity and phase, then the real and
    imaginary parts of the closed form and of the solver.
    """
    set_fonts()
    is_solid1d, degree, rigidity, phase = love[:, :4].T
    values = love[:, 4:]
    fig, axes = plt.subplots(1, 2, figsize=(7.6, 4.2))
    fig.subplots_adjust(left=0.1, right=0.97, top=0.8, bottom=0.15, wspace=0.32)
    x = np.logspace(-4.5, 3.5, 200)
    for i, n in enumerate((2, 3, 4)):
        axes[0].plot(
            x, 3 / (2 * (n - 1)) / (1 + x), color=f"C{i}", label=f"Closed form, n = {n}"
        )
    for flag, name, marker in ((1, "solid1d", "s"), (0, "fluid1d-relax", "x")):
        own = is_solid1d == flag
        for i, n in enumerate((2, 3, 4)):
            pick = own & (phase == 0) & (degree == n)
            axes[0].plot(
                rigidity[pick], values[pick, 2], marker, mfc="none", color=f"C{i}"
            )
        points = np.unique(rigidity[own])
        for part, face in ((0, "none"), (1, None)):
            pick = own & ((phase > 0) | (part == 0))
            err = error(values[pick], 1, part)
            worst = [err[rigidity[pick] == p].max() for p in points]
            axes[1].plot(
                points,
                worst,
                marker,
                mfc=face,
                color=f"C{3 + part}",
                label=f"{name}, {'imaginary' if part else 'real'} part",
            )
    axes[1].axhline(2e-6, color="0.5", ls=":", label="Test limit")
    axes[0].set(xscale="log", xlabel="Effective rigidity x", ylabel="Tidal Love number")
    axes[1].set(
        xscale="log",
        yscale="log",
        xlabel="Effective rigidity x",
        ylabel="Largest relative error",
        ylim=(1e-13, 1e-5),
    )
    handles = [h for ax in axes for h in ax.get_legend_handles_labels()[0]]
    check_legend(
        fig,
        fig.legend(
            handles=handles, loc="upper center", ncol=3, frameon=False, fontsize=9
        ),
    )
    return fig


def heating(share):
    """Plot the share of each layer in the tidal work for the 6 cases, and the relative errors.

    The columns are the bottom, middle and top layer of LNTools, `solid1d`, `solid1d-relax` and `fluid1d-relax`.
    """
    set_fonts()
    fig, axes = plt.subplots(1, 2, figsize=(7.6, 4.2))
    fig.subplots_adjust(left=0.1, right=0.97, top=0.78, bottom=0.14, wspace=0.28)
    case = np.arange(1, len(share) + 1)
    reference = share[:, :3]
    for i, layer in enumerate(("Bottom", "Middle", "Top")):
        label = f"{layer} layer, LNTools"
        axes[0].semilogy(case, reference[:, i], "_", ms=18, color=f"C{i}", label=label)
        axes[0].plot(case, share[:, 6 + i], "x", color=f"C{i}")
    solvers = (("solid1d", "s"), ("solid1d-relax", "x"), ("fluid1d-relax", "o"))
    for i, (name, marker) in enumerate(solvers):
        own = share[:, 3 * i + 3 : 3 * i + 6]
        worst = np.abs(own / reference - 1).max(axis=1)
        color = f"C{3 + i}"
        axes[1].semilogy(
            case, worst, marker, mfc="none", color=color, label=f"{name}, layer"
        )
        total = np.abs(own.sum(axis=1) - 1)
        axes[1].plot(
            case, total, marker, color=color, alpha=0.5, ls=":", label=f"{name}, sum"
        )
    axes[1].axhline(1e-2, color="0.5", ls="--", label="Limit, layer")
    axes[1].axhline(1e-3, color="0.5", ls=":", label="Limit, sum")
    axes[0].set(xlabel="Case", ylabel="Share of the tidal work")
    axes[1].set(xlabel="Case", ylabel="Relative error")
    axes[0].axis((0.5, 6.5, 1e-5, 3))
    axes[1].axis((0.5, 6.5, 1e-6, 5e-2))
    handles = [h for ax in axes for h in ax.get_legend_handles_labels()[0]]
    check_legend(
        fig,
        fig.legend(
            handles=handles, loc="upper center", ncol=4, frameon=False, fontsize=8
        ),
    )
    return fig


def render(folder):
    """Render the light and dark plots from the output of the Julia tests."""
    figures = (
        ("alma3", alma3, (120, 6), "Love numbers of a layered planet against ALMA3"),
        (
            "lntools_solid",
            lntools,
            (46, 8),
            "Love numbers of a compressible planet with inertia against LNTools",
        ),
        ("heating", heating, (6, 12), "Heating of each layer against LNTools"),
        (
            "sphere",
            sphere,
            (72, 8),
            "Uniform incompressible sphere against the closed form",
        ),
    )
    for name, draw, shape, test in figures:
        love = np.loadtxt(folder / f"{name}.csv", delimiter=",")
        assert love.shape == shape, (name, love.shape)
        for path in save(lambda: draw(love), name, OUT, test_id=test, command=COMMAND):
            path.write_text(path.read_text().replace(" \n", "\n"))


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as work:
        subprocess.run(
            ["julia", "--project=.", "test/test_solid_references.jl"],
            cwd=ROOT,
            env=dict(os.environ, OBLIQUA_PLOT_DIR=work),
            check=True,
        )
        render(Path(work))
