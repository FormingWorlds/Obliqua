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
    """Plot peak relative errors for each mobility and melt density.

    The columns of `data` are the melt density (kg/m³), the log10 mobility and the relative errors of the
    real and imaginary parts. The limits (%) are the tolerances in `test_two_phase.jl`.
    """
    plt.rcParams["svg.fonttype"] = "none"
    fig, axes = plt.subplots(1, 2, figsize=(7.6, 4.1))
    fig.subplots_adjust(left=0.105, right=0.97, top=0.73, bottom=0.21, wspace=0.29)
    powers = np.arange(-5, -1)
    for j, ax in enumerate(axes):
        for density, symbol in zip([3300, 2970, 2640], "os^", strict=True):
            worst = []
            for exponent in powers:
                group = data[(data[:, 0] == density) & (data[:, 1] == exponent)]
                assert group.shape == (6, 4)
                worst.append(100 * group[:, 2 + j].max())
            ax.plot(10.0**powers, worst, marker=symbol, label=f"{density} kg/m$^3$")
        limits = [1, 1, 1, 3] if j else [0.5] * 4
        ax.plot(
            10.0**powers, limits, linestyle="none", marker="_", ms=14, label="Limit"
        )
        ax.set(
            xscale="log",
            title=["Real part", "Imaginary part"][j],
            ylim=(0, max(limits) * 1.12),
        )
        ax.minorticks_off()
        ax.set_xticks(10.0**powers)
    axes[0].set_ylabel("Maximum relative error (%)")
    fig.supxlabel("Mobility (m$^2$/(Pa s))", y=0.023, fontsize=11)
    handles, labels = axes[0].get_legend_handles_labels()
    leg = fig.legend(
        handles, labels, loc="upper center", ncol=4, frameon=False, fontsize=10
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

    The dots are every third published value and the largest value of each curve.
    """
    plt.rcParams["svg.fonttype"] = "none"
    fig, (ax, peaks) = plt.subplots(1, 2, figsize=(7.6, 4.6), width_ratios=[1.7, 1])
    fig.subplots_adjust(left=0.1, right=0.97, top=0.77, bottom=0.14, wspace=0.33)
    colors = {1: "C1", 10: "C2", 200: "C4"}
    ticks = np.arange(len(colors))
    text = plt.rcParams["text.color"]
    grey = str(np.mean(to_rgb(plt.rcParams["xtick.color"])))
    points = {"marker": ".", "ms": 4, "linestyle": "none", "color": text}
    for alpha, line, symbol, shift in ((0.01, "--", "s", -0.1), (0.99, "-", "o", 0.1)):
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
        ax.plot([], [], line, color=grey, label=rf"Obliqua, $\alpha$ = {alpha}")
    for modulus, color in colors.items():
        ax.plot([], [], color=color, label=rf"$K_l$ = {modulus} GPa")
    ax.plot([], [], **points, label="Hay et al. (2025)")
    for limit, label in ((20, "Limit"), (-20, None)):
        peaks.plot(ticks, [limit] * 3, "_", ms=22, color=text, label=label)
    ax.set(xlabel="Mobility (m$^2$/(Pa s))", ylabel="Darcy heat (W)")
    peaks.set(xlabel="Melt bulk modulus $K_l$ (GPa)", ylabel="Peak difference (%)")
    peaks.set(xlim=(-0.5, 2.5), ylim=(-22, 22), xticks=ticks, xticklabels=list(colors))
    peaks.minorticks_off()
    leg = fig.legend(loc="upper center", ncol=3, frameon=False, fontsize=10)
    check_legend(fig, leg)
    return fig


def render(folder):
    """Render the light and dark plots from the output of the Julia tests."""
    errors = np.loadtxt(folder / "errors.csv", delimiter=",", ndmin=2)
    perm = np.loadtxt(folder / "permeability.csv", delimiter=",", ndmin=2)
    heat = np.loadtxt(folder / "darcy_heat.csv", delimiter=",", ndmin=2)
    assert errors.shape == (72, 4) and perm.shape[1] == 3
    assert np.isfinite(errors).all() and np.all(perm > 0)
    assert heat.shape == (206, 5) and np.all(heat[:, 3:] > 0)
    paths = save(
        lambda: love(errors),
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
