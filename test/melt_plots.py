"""Draw the validation figures of a melt above a solid from the numerical tests.

Run from the root with `python test/melt_plots.py`. The script calls Julia with the local project. Install
proteus-mpl in the Python environment.
"""

import os
import subprocess
import tempfile
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from porous_plots import OUT, ROOT, check_legend
from proteus_mpl.validation import save

COMMAND = "python test/melt_plots.py"


def depth(data):
    """Plot Re k and the heat of the melt and of the solid against the depth of a uniform melt.

    The columns of `data` are 0 for a run of `run_tides` or 1 for the closed form, the friction rate in 1/s, the density
    of the melt over that of the solid, a/R, Re k, and the heat of the solid and of the melt in units of -Im k.
    """
    plt.rcParams["svg.fonttype"] = "none"
    # superscripts and subscripts come from the fallback font
    plt.rcParams["font.family"] = list(dict.fromkeys([*plt.rcParams["font.family"], "DejaVu Sans"]))
    fig, axes = plt.subplots(1, 3, figsize=(8.6, 4.2))
    fig.subplots_adjust(left=0.08, right=0.985, top=0.79, bottom=0.14, wspace=0.42)
    rates = {0.0: "C0", 1e-5: "C1", 1e-4: "C2", 1e-3: "C3"}
    names = {0.0: "No friction", 1e-5: "10⁻⁵ s⁻¹", 1e-4: "10⁻⁴ s⁻¹", 1e-3: "10⁻³ s⁻¹"}
    for rate, colour in rates.items():
        for source, style in ((1, "-"), (0, "o")):
            part = data[(data[:, 0] == source) & (data[:, 1] == rate) & (data[:, 2] == 0.9)]
            part = part[np.argsort(part[:, 3])]
            for ax, column in zip(axes, (4, 6, 5), strict=True):
                if column == 6 and rate == 0:
                    continue
                ax.plot(1 - part[:, 3], part[:, column], style, color=colour, ms=5, mfc="none", lw=1.4)
    for ax, label in zip(axes, ("Re k₂", "−Im k₂ of the melt", "−Im k₂ of the solid"), strict=True):
        ax.set(xscale="log", yscale="linear" if ax is axes[0] else "log", ylabel=label, xlim=(6e-5, 0.6))
        ax.set_xticks([1e-4, 1e-3, 1e-2, 1e-1], ["0.0001", "", "0.01", "0.1"])
        ax.minorticks_off()
    axes[1].set_yticks([1e-4, 1e-3, 1e-2, 1e-1], ["10⁻⁴", "10⁻³", "10⁻²", "10⁻¹"])
    axes[2].set_yticks([1e-5, 1e-4, 1e-3], ["10⁻⁵", "10⁻⁴", "10⁻³"])
    axes[1].set_xlabel("Depth of the melt / radius of the planet")
    text = plt.rcParams["text.color"]
    handles = [Line2D([], [], color=c, label=names[r]) for r, c in rates.items()]
    handles += [
        Line2D([], [], color=text, label="Closed form"),
        Line2D([], [], color=text, marker="o", mfc="none", ls="none", label="Obliqua"),
    ]
    leg = fig.legend(handles=handles, loc="upper center", ncol=3, frameon=False, fontsize=10)
    check_legend(fig, leg)
    return fig


def beuthe(data):
    """Plot the relief of the floor and the surface against the rigidity of the mantle (Beuthe 2015).

    The columns of `data` are the rigidity in Pa, h2 of the surface and the relief of the floor from Obliqua, and both
    from Equations 118 to 121 of the paper.
    """
    plt.rcParams["svg.fonttype"] = "none"
    fig, axes = plt.subplots(1, 2, figsize=(7.6, 4.2))
    fig.subplots_adjust(left=0.1, right=0.98, top=0.79, bottom=0.14, wspace=0.3)
    rigid = 5 / (5 - 3 * 0.33)      # h2 above a rigid mantle, density ratio 0.33
    printed = {4e10: (2.6, 0.05, 1.2, 0.05), 4e9: (21, 0.5, 10, 0.5)}  # section 4.5, with half of the last digit
    text = plt.rcParams["text.color"]
    for ax, value in zip(axes, (lambda h, m: 100 * m / h, lambda h, m: 100 * (h / rigid - 1)), strict=True):
        ax.loglog(data[:, 0] / 1e9, value(data[:, 3], data[:, 4]), color="C0", label="Beuthe (2015), Eqs 118 to 121")
        ax.loglog(data[::5, 0] / 1e9, value(data[::5, 1], data[::5, 2]), "o", mfc="none", color="C1", label="Obliqua")
        ax.set_xlabel("Rigidity of the mantle (GPa)")
    for rigidity, (relief, d_relief, excess, d_excess) in printed.items():
        for ax, y, dy in ((axes[0], relief, d_relief), (axes[1], excess, d_excess)):
            label = "Printed in the paper" if rigidity == 4e10 else None
            ax.errorbar(rigidity / 1e9, y, dy, fmt="s", ms=4, color=text, capsize=3, label=label, zorder=4)
    axes[0].set_ylabel("Floor / surface relief (%)")
    axes[1].set_ylabel("$h_2$ above a rigid mantle (%)")
    leg = fig.legend(*axes[0].get_legend_handles_labels(), loc="upper center", ncol=2, frameon=False, fontsize=10)
    check_legend(fig, leg)
    return fig


def columns(pair, column):
    """Plot the difference of the pair from the whole column in %: the median and the range at each radius of the floor.

    `pair` holds Re k2 and the heat of the solid, the mush and the melt. `column` holds the rows of
    `test/data/melt_columns.csv` without the first column: 63 uniform melts, 63 with a density slope and 30 with a mush.
    """
    plt.rcParams["svg.fonttype"] = "none"
    fig, axes = plt.subplots(1, 3, figsize=(8.6, 4.2))
    fig.subplots_adjust(left=0.08, right=0.985, top=0.79, bottom=0.14, wspace=0.42)
    kind = np.repeat([0, 1, 2], [63, 63, 30])
    names = ("Uniform melt", "Melt with a density slope", "With a mush")
    solid, melt = (lambda x: x[:, 1] + x[:, 2]), (lambda x: x[:, 3])
    text = plt.rcParams["text.color"]
    values = ((lambda x: x[:, 0], "Re $k_2$", 0.3), (melt, "heat of the melt", 3), (solid, "heat of the solid", 3))
    for ax, (value, label, limit) in zip(axes, values, strict=True):
        error = 100 * (value(pair) / value(column[:, 5:]) - 1)
        assert np.all(np.abs(error) < limit), (label, np.abs(error).max())
        for i, (name, symbol) in enumerate(zip(names, "os^", strict=True)):
            floor = np.unique(column[kind == i, 1])
            low, middle, high = np.transpose([
                np.percentile(error[(kind == i) & (column[:, 1] == radius)], (0, 50, 100)) for radius in floor
            ])
            # a small shift keeps the three groups apart at one radius
            ax.errorbar(
                floor + 0.008 * (i - 1), middle, (middle - low, high - middle), fmt=symbol, ms=4, mfc="none", color=f"C{i}",
                label=name,
            )
        for side in (-1, 1):
            ax.axhline(side * limit, color=text, ls="--", lw=1, label="Test limit" if side == 1 else None)
        ax.set(ylim=(-1.25 * limit, 1.25 * limit), ylabel=f"$\\Delta$ {label} (%)")
    axes[1].set_xlabel("Radius of the floor of the melt / radius of the planet")
    leg = fig.legend(*axes[0].get_legend_handles_labels(), loc="upper center", ncol=2, frameon=False, fontsize=10)
    check_legend(fig, leg)
    return fig


def render(folder):
    """Render the light and dark plots from the output of the Julia tests."""
    read = lambda name: np.loadtxt(folder / name, delimiter=",", ndmin=2)  # noqa: E731
    column = np.loadtxt(ROOT / "test/data/melt_columns.csv", delimiter=",", skiprows=1, usecols=range(1, 10))
    tables = {name: read(name) for name in ("depth.csv", "beuthe.csv", "columns.csv")}
    shapes = {"depth.csv": (396, 7), "beuthe.csv": (61, 5), "columns.csv": (156, 4)}
    assert {name: table.shape for name, table in tables.items()} == shapes and column.shape == (156, 9)
    figures = (
        (lambda: depth(tables["depth.csv"]), "melt_depth", "Uniform melt from a thin layer to a deep ocean"),
        (lambda: beuthe(tables["beuthe.csv"]), "melt_beuthe", "Static tide of a body with a surface ocean (Beuthe 2015)"),
        (lambda: columns(tables["columns.csv"], column), "melt_columns", "Layered planet with a melt"),
    )
    for draw, name, test in figures:
        for path in save(draw, name, OUT, test_id=test, command=COMMAND):
            path.write_text(path.read_text().replace(" \n", "\n"))


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as work:
        for test in ("melt_above", "melt_column"):
            subprocess.run(
                ["julia", "--project=.", f"test/test_{test}.jl"],
                cwd=ROOT,
                env=dict(os.environ, OBLIQUA_PLOT_DIR=work),
                check=True,
            )
        render(Path(work))
