"""Draw the validation figures from the numerical tests.

Run from the root with `python test/porous_plots.py`. The script calls Julia
with the local project. Install proteus-mpl in the Python environment.
"""

import os
import subprocess
import tempfile
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import to_rgb
from matplotlib.lines import Line2D
from proteus_mpl.validation import save

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "docs/src/assets/validation"
COMMAND = "python test/porous_plots.py"


def check_legend(fig, legend):
    """Check that the legend lies outside the plot panels."""
    fig.canvas.draw()
    box = legend.get_window_extent()
    assert fig.bbox.contains(*box.min) and fig.bbox.contains(*box.max)
    for ax in fig.axes:
        assert not box.overlaps(ax.get_tightbbox(fig.canvas.get_renderer()))


def love(data):
    """Plot the Love number of both solvers and of LNTools, and the largest relative errors.

    The columns of `data` are those of `test/data/lntools.csv` (Biot coefficient, melt modulus in GPa, porosity,
    log10 mobility, melt density in kg/m³, Re k and Im k of LNTools), then Re k and Im k of solid1d-mush-relax and
    of fluid1d-relax. The top panels show the 24 cases with alpha = 0.99 and a melt modulus of 1 GPa; the bottom
    panels take the largest error over all cases. The limits (%) are the tolerances
    in `test_two_phase.jl`.
    """
    plt.rcParams["svg.fonttype"] = "none"
    # φ, superscripts and subscripts come from the fallback font
    plt.rcParams["font.family"] = list(
        dict.fromkeys([*plt.rcParams["font.family"], "DejaVu Sans"])
    )
    fig, axes = plt.subplots(
        2, 2, figsize=(7.6, 6.4), sharex=True, gridspec_kw={"height_ratios": [2, 1]}
    )
    fig.subplots_adjust(
        left=0.11, right=0.97, top=0.85, bottom=0.095, hspace=0.12, wspace=0.3
    )
    powers = np.arange(-5, -1)
    mobility = 10.0**powers
    densities = (3300, 2970, 2640)
    colours = [f"C{i}" for i in range(len(densities))]
    shown = (data[:, 0] == 0.99) & (data[:, 1] == 1)
    for density, colour in zip(densities, colours, strict=True):
        for phi, style in ((0.1, "-"), (0.3, "--")):
            case = data[shown & (data[:, 4] == density) & (data[:, 2] == phi)]
            case = case[np.argsort(case[:, 3])]
            assert np.array_equal(case[:, 3], powers)
            for j, sign in ((0, 1), (1, -1)):
                ax = axes[0, j]
                ax.plot(mobility, sign * case[:, 7 + j], style, color=colour)
                ax.plot(
                    mobility, sign * case[:, 5 + j], "o", mfc="none", color=colour, ms=6
                )
    axes[0, 0].set_ylabel("Re k₂")
    axes[0, 1].set_ylabel("−Im k₂")
    axes[0, 1].set_yscale("log")
    for j in range(2):
        for col, marker, name in (
            (7, "s", "solid1d-mush-relax error"),
            (9, "x", "fluid1d-relax error"),
        ):
            error = np.abs(data[:, col + j] / data[:, 5 + j] - 1)
            worst = [100 * error[data[:, 3] == p].max() for p in powers]
            axes[1, j].plot(
                mobility, worst, marker=marker, color="0.3", ls="none", ms=5, label=name
            )
        limits = [1, 1, 1, 3] if j else [0.5] * 4
        axes[1, j].plot(
            mobility,
            limits,
            ls="none",
            marker="_",
            ms=14,
            color="C3",
            label="Test limit",
        )
        axes[1, j].set_ylim(0, max(limits) * 1.15)
        axes[1, j].set_xscale("log")
        axes[1, j].set_xticks(mobility)
    axes[1, 0].set_ylabel("Largest error (%)")
    fig.supxlabel("Mobility (m²/(Pa s))", y=0.015, fontsize=11)
    for ax in axes.flat:
        ax.minorticks_off()
    handles = [
        Line2D([], [], color=c, label=f"{d} kg/m³")
        for d, c in zip(densities, colours, strict=True)
    ]
    handles += [
        Line2D([], [], color="0.3", ls="-", label="solid1d-mush-relax, φ = 0.1"),
        Line2D([], [], color="0.3", ls="--", label="solid1d-mush-relax, φ = 0.3"),
        Line2D([], [], color="0.3", marker="o", mfc="none", ls="none", label="LNTools"),
    ]
    handles += axes[1, 0].get_legend_handles_labels()[0]
    leg = fig.legend(
        handles=handles, loc="upper center", ncol=3, frameon=False, fontsize=9
    )
    check_legend(fig, leg)
    return fig


def darcy(data):
    """Plot the permeability in m² and the values from the three laws."""
    plt.rcParams["svg.fonttype"] = "none"
    fig, ax = plt.subplots(figsize=(6.3, 4.1))
    fig.subplots_adjust(left=0.15, right=0.96, top=0.81, bottom=0.18)
    for j, mm in enumerate((1, 10)):
        x, y = data[:, 0], data[:, j + 1]
        ax.loglog(x, y, label=f"{mm} mm")
        # McKenzie (1984), equations 4.3 and 4.4, at 0.01 and 0.2; the Stokes limit in pure melt
        ref = (mm * 1e-3) ** 2 * np.array(
            [0.01**3 / (1000 * 0.99**2), 0.2**5.5 / 1.4, 2 / 9]
        )
        ax.scatter(
            [0.01, 0.2, 1],
            ref,
            marker="o",
            facecolor="none",
            edgecolor=plt.rcParams["text.color"],
            label=None if j else "Reference",
            zorder=4,
        )
    ax.set(xlabel="Melt volume fraction", ylabel="Permeability (m$^2$)")
    leg = fig.legend(loc="upper center", ncol=3, frameon=False)
    check_legend(fig, leg)
    return fig


def darcy_heat(data):
    """Plot the Darcy heat in W and the difference of the peaks from Hay et al. (2025).

    The dots are every third published value and the largest value of each curve. The test range is the known
    difference of each peak in `test_two_phase.jl`, plus and minus 1 percentage point.
    """
    plt.rcParams["svg.fonttype"] = "none"
    fig, (ax, peaks) = plt.subplots(1, 2, figsize=(7.6, 4.6), width_ratios=[1.7, 1])
    fig.subplots_adjust(left=0.1, right=0.97, top=0.77, bottom=0.14, wspace=0.33)
    colors = {1: "C1", 10: "C2", 200: "C4"}
    ticks = np.arange(len(colors))
    text = plt.rcParams["text.color"]
    grey = str(np.mean(to_rgb(plt.rcParams["xtick.color"])))
    points = {"marker": ".", "ms": 4, "linestyle": "none", "color": text}
    known = {0.01: (0.1, 0.2, 11.8), 0.99: (2.4, 8.5, 11.8)}  # %
    for alpha, line, symbol, shift in ((0.01, "--", "s", -0.2), (0.99, "-", "o", 0.2)):
        excess = []
        for modulus, color in colors.items():
            curve = data[(data[:, 0] == alpha) & (data[:, 1] == modulus)]
            mobility, paper, model = 10 ** curve[:, 2], curve[:, 3], curve[:, 4]
            shown = np.union1d(np.arange(0, len(paper), 3), paper.argmax())
            ax.loglog(mobility, model, line, color=color)
            ax.loglog(mobility[shown], paper[shown], **points, zorder=4)
            excess.append(100 * (model.max() / paper.max() - 1))
        peaks.plot(
            ticks + shift,
            excess,
            symbol,
            color=grey,
            label=rf"Peak, $\alpha$ = {alpha}",
        )
        for side in (-1, 1):
            limits = np.array(known[alpha]) + side
            label = "Test range" if (alpha, side) == (0.99, 1) else None
            peaks.plot(ticks + shift, limits, "_", ms=14, color=text, label=label)
        ax.plot([], [], line, color=grey, label=rf"Obliqua, $\alpha$ = {alpha}")
    for modulus, color in colors.items():
        ax.plot([], [], color=color, label=rf"$K_l$ = {modulus} GPa")
    ax.plot([], [], **points, label="Hay et al. (2025)")
    ax.set(xlabel="Mobility (m$^2$/(Pa s))", ylabel="Darcy heat (W)")
    peaks.set(xlabel="Melt bulk modulus $K_l$ (GPa)", ylabel="Peak difference (%)")
    peaks.set(xlim=(-0.5, 2.5), ylim=(-2, 14), xticks=ticks, xticklabels=list(colors))
    peaks.minorticks_off()
    leg = fig.legend(loc="upper center", ncol=3, frameon=False, fontsize=10)
    check_legend(fig, leg)
    return fig


def render(folder):
    """Render the light and dark plots from the output of the Julia tests."""
    love_data = np.loadtxt(folder / "love.csv", delimiter=",", ndmin=2)
    perm = np.loadtxt(folder / "permeability.csv", delimiter=",", ndmin=2)
    heat = np.loadtxt(folder / "darcy_heat.csv", delimiter=",", ndmin=2)
    assert love_data.shape == (72, 11) and perm.shape[1] == 3
    assert np.isfinite(love_data).all() and np.all(perm > 0)
    assert heat.shape == (206, 5) and np.all(heat[:, 3:] > 0)
    paths = save(
        lambda: love(love_data),
        "porous",
        OUT,
        test_id="Tidal Love number of a buried porous layer",
        command=COMMAND,
    )
    paths += save(
        lambda: darcy(perm),
        "permeability",
        OUT,
        test_id="Darcy permeability for grains of radius a",
        command=COMMAND,
    )
    paths += save(
        lambda: darcy_heat(heat),
        "darcy_heat",
        OUT,
        test_id="Darcy heat against the mobility of the melt",
        command=COMMAND,
    )
    for path in paths:
        path.write_text(path.read_text().replace(" \n", "\n"))


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as work:
        subprocess.run(
            ["julia", "--project=.", "test/test_two_phase.jl"],
            cwd=ROOT,
            env=dict(os.environ, OBLIQUA_PLOT_DIR=work),
            check=True,
        )
        render(Path(work))
