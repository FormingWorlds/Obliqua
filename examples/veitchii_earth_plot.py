"""Figures of the tutorial "Whole-planet test case: a rotating Earth" from the results of examples/veitchii_earth.jl.

Run from the repository root after the Julia script:

    python examples/veitchii_earth_plot.py

Reads res/interior_data/veitchii_earth.json and out/veitchii_earth/*.json, writes a light and a dark SVG of every
figure to docs/src/tutorials/panels/.
"""

import json
import os

import matplotlib
import matplotlib.ticker

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from proteus_mpl.validation import save  # noqa: E402

RES = os.path.join("out", "veitchii_earth")
FIG = os.path.join("docs", "src", "tutorials", "panels")
COLUMN = os.path.join("res", "interior_data", "veitchii_earth.json")
CMD = "python examples/veitchii_earth_plot.py"

# Wong (2011) colour-blind palette
WONG = {"black": "#000000", "orange": "#E69F00", "sky": "#56B4E9", "green": "#009E73",
        "yellow": "#F0E442", "blue": "#0072B2", "red": "#D55E00", "purple": "#CC79A7"}
GREY = "0.5"
CHAIN = {"n2": ("no rotation", GREY, "-"), "m0": ("m = 0", WONG["green"], (0, (4, 2))),
         "m2": ("m = 2", WONG["blue"], "-")}
REGION = {"inner_core": ("inner core", WONG["orange"]), "outer_core": ("outer core", WONG["yellow"]),
          "mantle": ("mantle", None), "mush": ("mush", WONG["red"]), "lid": ("lid", WONG["sky"])}
SIGMA_LO, SIGMA_HI = 1e-16, 1e-2   # forcing frequencies of the spectrum [rad/s]
SIGMA_R = 1e-5                     # drag rate of the outer core [s^-1]
ARROW = {"arrowstyle": "->", "lw": 0.7, "color": GREY}


def setup():
    plt.rcParams["svg.fonttype"] = "none"
    plt.rcParams["font.family"] = list(dict.fromkeys([*plt.rcParams["font.family"], "DejaVu Sans"]))
    plt.rcParams["font.size"] = 9
    for k in ("axes.labelsize", "xtick.labelsize", "ytick.labelsize", "legend.fontsize", "axes.titlesize"):
        plt.rcParams[k] = 9
    for k in ("figure.facecolor", "axes.facecolor", "savefig.facecolor"):
        plt.rcParams[k] = "none"
    plt.rcParams["savefig.transparent"] = True
    plt.rcParams["legend.frameon"] = False
    plt.rcParams["lines.linewidth"] = 1.2
    plt.rcParams["path.simplify_threshold"] = 0.5   # merge segments that deviate by less than half a pixel


def load(tag):
    with open(os.path.join(RES, tag + ".json")) as f:
        return json.load(f)


def column():
    with open(COLUMN) as f:
        return json.load(f)


def merged(tag):
    """Frequencies and Love numbers of every call of a spectrum (sweep and refinements), sorted."""
    d = load(tag)
    s = np.concatenate([c["sigma"] for c in d["calls"]])
    k = np.concatenate([np.array(c["re_k"]) + 1j * np.array(c["im_k"]) for c in d["calls"]])
    o = np.argsort(s)
    return s[o], k[o]


def sweep(tag):
    """Frequencies and Love numbers of the sweep of a spectrum (the same frequencies in every spectrum)."""
    c = load(tag)["calls"][0]
    return np.array(c["sigma"]), np.array(c["re_k"]) + 1j * np.array(c["im_k"])


def peak(s, k, lo, hi):
    m = (s > lo) & (s < hi)
    i = np.argmax(-k[m].imag)
    return s[m][i], -k[m][i].imag


def runs(reg):
    """(region, first layer, last layer) of each run of equal labels."""
    out, j = [], 0
    while j < len(reg):
        l = j
        while l + 1 < len(reg) and reg[l + 1] == reg[j]:
            l += 1
        out.append((reg[j], j, l))
        j = l + 1
    return out


def shade(ax, d, vertical=True):
    r = np.array(d["radius"]) / 1e3
    for g, j, l in runs(d["region"]):
        col = REGION[g][1]
        if col is None:
            continue
        span = ax.axvspan if vertical else ax.axhspan
        span(r[j], r[l + 1], color=col, alpha=0.18, lw=0, zorder=0)


def fig_column():
    """Density, shear modulus and viscosity of the column against radius, shaded by region."""
    d = column()
    r = np.array(d["radius"]) / 1e3
    reg = d["region"]
    mu = np.where(np.array(reg) == "outer_core", 0.0, np.array(d["shear"])) / 1e9
    fig, ax = plt.subplots(1, 3, figsize=(7.2, 3.4), sharey=True, constrained_layout=True)
    for a, y, lab in ((ax[0], np.array(d["density"]), "density [kg m⁻³]"), (ax[1], mu, "shear modulus [GPa]"),
                      (ax[2], np.array(d["visc"]), "viscosity [Pa s]")):
        shade(a, d, vertical=False)
        a.stairs(y, r, orientation="horizontal", color=WONG["blue"], baseline=None)
        a.set_xlabel(lab)
    ax[2].set_xscale("log")
    ax[0].set_ylabel("radius [km]")
    ax[0].set_ylim(0, r[-1])
    ax[0].set_xlim(0, 14000)
    ax[0].set_xticks([0, 5000, 10000])
    ax[1].set_xlim(0, 310)
    ax[2].set_xlim(1e-3, 1e27)
    for g, j, l in runs(reg):
        if g in ("inner_core", "outer_core", "mantle"):
            ax[0].text(400, 0.5 * (r[j] + r[l + 1]), REGION[g][0], va="center")
    jm = reg.index("mush")
    ax[1].annotate(f"mush, melt fraction {d['phi'][jm]:.2f}", xy=(mu[jm], 0.5 * (r[jm] + r[jm + 1])),
                   xytext=(20, 4700), arrowprops=ARROW)
    ax[1].annotate("lid", xy=(mu[-3], r[-1] - 30), xytext=(170, 5600), arrowprops=ARROW)
    ax[1].annotate("liquid", xy=(0, 2400), xytext=(60, 2400), va="center", arrowprops=ARROW)
    return fig


def fig_spectrum():
    """-Im k2 and Re k2 of the three chains over the whole band, with the features marked."""
    d = load("spectrum_n2_base")
    Om, n = d["spin"], d["omega"]
    fig, ax = plt.subplots(2, 1, figsize=(7.2, 5.6), sharex=True, constrained_layout=True)
    for ch in ("n2", "m0", "m2"):
        s, k = merged(f"spectrum_{ch}_base")
        lab, col, ls = CHAIN[ch]
        ax[0].loglog(s, -k.imag, color=col, ls=ls, label=lab)
        ax[1].plot(s, k.real, color=col, ls=ls)
    ax[1].set_xscale("log")
    ax[1].set_yscale("symlog", linthresh=1.0, linscale=2.0)
    for axis in (ax[0].yaxis, ax[1].yaxis, ax[1].xaxis):   # minor ticks over 14 decades exceed the size cap
        axis.set_minor_locator(matplotlib.ticker.NullLocator())
    for a in ax:
        a.axvline(2 * Om, color=GREY, lw=0.6, ls=":")
    ax[1].set_xlim(SIGMA_LO, SIGMA_HI)
    ax[0].set_ylim(3e-6, 5e2)
    ax[1].set_ylim(-60, 80)
    ax[0].set_ylabel("−Im k₂")
    ax[1].set_ylabel("Re k₂")
    ax[1].set_xlabel("forcing frequency σ [rad s⁻¹]")
    ax[0].legend(loc="lower left", ncol=3)

    s, k = merged("spectrum_n2_base")
    fr, yr = peak(s, k, 1e-13, 1e-10)
    f0, y0 = peak(s, k, 1.8e-3, 2.2e-3)
    f1, y1 = peak(s, k, 4.0e-3, 4.6e-3)
    f2, y2 = peak(s, k, 6.0e-3, 8.0e-3)
    ax[0].annotate("mantle relaxation", xy=(fr, yr), xytext=(3e-15, 2.0), arrowprops=ARROW)
    i = np.argmin(np.abs(np.log(s / 5e-15)))
    ax[0].annotate("lid relaxation", xy=(s[i], -k[i].imag), xytext=(2e-16, 5e-2), arrowprops=ARROW)
    ax[0].annotate("₀S₂", xy=(f0, y0), xytext=(4e-5, 150), ha="right", arrowprops=ARROW)
    ax[0].annotate("₁S₂", xy=(f1, y1), xytext=(4e-5, 25), ha="right", arrowprops=ARROW)
    ax[0].annotate("weak peak", xy=(f2, y2), xytext=(4e-5, 3e-2), ha="right", arrowprops=ARROW)
    i = np.argmin(np.abs(np.log(s / 1e-7)))
    ax[0].annotate("Andrade creep: −Im k₂ ∝ σ⁻⁰·³", xy=(s[i], -k[i].imag), xytext=(1e-9, 1.2e-4),
                   arrowprops=ARROW)
    ax[0].text(2 * Om * 0.8, 2e-5, "2Ω", ha="right")
    keq = load("profiles").get("equilibrium_k")
    if keq is not None:
        ax[1].axhline(keq, color=GREY, lw=0.6, ls="--")
        ax[1].annotate(f"equilibrium tide, k₂ = {keq:.4f}", xy=(3e-16, keq), xytext=(3e-16, 8),
                       arrowprops=ARROW)
    s2, k2 = merged("spectrum_m2_base")
    fm = 2 * (Om - n)
    km = np.interp(np.log(fm), np.log(s2), k2.real)
    ax[1].plot([fm], [km], "o", color=WONG["red"], ms=4, zorder=5)
    ax[1].annotate("semidiurnal tide M₂", xy=(fm, km), xytext=(3e-8, -4), arrowprops=ARROW)
    return fig


def fig_peaks():
    """The two fundamental resonances of degree 2 for each chain, on a linear frequency axis."""
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.8), sharey=True, constrained_layout=True)
    for a, (lo, hi) in zip(ax, ((1.92e-3, 2.03e-3), (4.24e-3, 4.36e-3))):
        for ch in ("n2", "m0", "m2"):
            s, k = merged(f"spectrum_{ch}_base")
            m = (s > lo) & (s < hi)
            lab, col, ls = CHAIN[ch]
            a.semilogy(s[m] * 1e3, -k[m].imag, color=col, ls=ls, label=lab)
        a.set_xlim(lo * 1e3, hi * 1e3)
        a.set_xlabel("σ [10⁻³ rad s⁻¹]")
    ax[0].set_ylim(0.3, 300)
    ax[0].set_ylabel("−Im k₂")
    ax[0].text(0.03, 0.95, "₀S₂", transform=ax[0].transAxes, va="top")
    ax[1].text(0.03, 0.95, "₁S₂", transform=ax[1].transAxes, va="top")
    fig.legend(*ax[0].get_legend_handles_labels(), loc="outside upper center", ncol=3)
    return fig


def fig_switches():
    """Change of -Im k2 by rotation (with and without the Coriolis force in the outer core) and by the inner core
    and the mush (against the column with that layer stiffened or replaced)."""
    Om = load("spectrum_n2_base")["spin"]
    s, k0 = sweep("spectrum_n2_base")
    fig, ax = plt.subplots(2, 1, figsize=(7.2, 5.0), sharex=True, constrained_layout=True)
    for ch in ("m0", "m2"):
        lab, col, _ = CHAIN[ch]
        for var, ls, suf in (("base", "-", ""), ("core_no_coriolis", (0, (4, 2)), ", no Coriolis force in the core")):
            s1, k1 = sweep(f"spectrum_{ch}_{var}")
            assert np.allclose(s1, s)
            ax[0].semilogx(s, 100 * (k1.imag / k0.imag - 1), color=col, ls=ls, label=lab + suf)
    for var, col, lab in (("stiff_inner_core", WONG["red"], "inner core, against a stiff inner core"),
                          ("solid_mush", WONG["orange"], "mush, against mantle in its place")):
        s1, k1 = sweep(f"spectrum_n2_{var}")
        assert np.allclose(s1, s)
        ax[1].semilogx(s, 100 * (k0.imag / k1.imag - 1), color=col, label=lab)
    for a in ax:
        a.axvline(2 * Om, color=GREY, lw=0.6, ls=":")
        a.axhline(0, color=GREY, lw=0.5)
    ax[1].set_xlim(SIGMA_LO, 1e-3)
    ax[1].set_yscale("symlog", linthresh=1.0, linscale=1.5)
    ax[0].set_ylim(-12, 8)
    ax[1].set_ylim(-40, 20)
    ax[0].set_ylabel("rotation: change of −Im k₂ [%]")
    ax[1].set_ylabel("layer: change of −Im k₂ [%]")
    ax[1].set_xlabel("forcing frequency σ [rad s⁻¹]")
    ax[0].legend(loc="lower center", fontsize=8)
    ax[1].legend(loc="upper left", fontsize=8)
    s1, k1 = sweep("spectrum_m0_base")
    r = 100 * (k1.imag / k0.imag - 1)
    w = s > 1e-8
    i = np.argmax(r[w])
    ax[0].annotate("drag on the flow of the rotating outer core", xy=(s[w][i], r[w][i]), xytext=(1e-13, 5),
                   arrowprops=ARROW)
    ax[0].annotate("drag rate σ_R", xy=(SIGMA_R, 0), xytext=(4e-8, 2.5), arrowprops=ARROW)
    s1, k1 = sweep("spectrum_n2_stiff_inner_core")
    r = 100 * (k0.imag / k1.imag - 1)
    m = (s > 1e-9) & (s < 1e-4)
    i = np.argmax(r[m])
    ax[1].annotate("inner-core relaxation", xy=(s[m][i], r[m][i]), xytext=(3e-9, 5), arrowprops=ARROW)
    s1, k1 = sweep("spectrum_n2_solid_mush")
    r = 100 * (k0.imag / k1.imag - 1)
    m = s < 1e-13
    i = np.argmin(r[m])
    ax[1].annotate("the mush changes the relaxation of the lid", xy=(s[m][i], r[m][i]), xytext=(1e-12, -15),
                   arrowprops=ARROW)
    s1, k1 = sweep("spectrum_m0_base")
    r = 100 * (k1.imag / k0.imag - 1)
    ax[0].annotate("inner-core creep, m = 0", xy=(s[0], r[0]), xytext=(3e-16, -7), arrowprops=ARROW)
    return fig


def fig_heating():
    """Heating per unit radius over the total heating at the frequencies of the profiles."""
    d = load("profiles")
    r = np.array(d["radius"]) / 1e3
    dr = np.diff(r)
    fig, ax = plt.subplots(figsize=(7.2, 3.6), constrained_layout=True)
    shade(ax, d)
    style = {"relax": (WONG["purple"], "-", "mantle relaxation peak, no rotation"),
             "low": (GREY, "-", "10⁻⁹ rad s⁻¹, no rotation"),
             "core_drag": (WONG["green"], (0, (4, 2)), "1.3 × 10⁻⁵ rad s⁻¹ (near σ_R), m = 0"),
             "M2": (WONG["blue"], "-", "M₂, m = 2"),
             "0S2": (WONG["red"], "-", "₀S₂, no rotation")}
    for row in d["rows"]:
        if row["name"] not in style:
            continue
        h = np.array(row["heating"])
        q = np.where(h > 0, h / h.sum() / dr, 1e-12)
        col, ls, lab = style[row["name"]]
        ax.stairs(q, r, color=col, ls=ls, label=lab, baseline=None)
    ax.set_yscale("log")
    ax.set_xlim(0, r[-1])
    ax.set_ylim(1e-7, 1e-1)
    ax.set_xlabel("radius [km]")
    ax.set_ylabel("heating per radius / total [km⁻¹]")
    ax.legend(loc="upper left", ncol=2, fontsize=8)
    for g, j, l in runs(d["region"]):
        if g in ("inner_core", "outer_core", "mantle"):
            ax.text(0.5 * (r[j] + r[l + 1]), 1.6e-7, REGION[g][0], ha="center")
    reg = d["region"]
    jm = reg.index("mush")
    ax.annotate("mush", xy=(0.5 * (r[jm] + r[jm + 1]), 6e-5), xytext=(5000, 3e-6), arrowprops=ARROW)
    ax.annotate("lid", xy=(r[-1] - 40, 6e-6), xytext=(5600, 5e-7), arrowprops=ARROW)
    return fig


FIGS = {"veitchii_earth_column": fig_column, "veitchii_earth_spectrum": fig_spectrum,
        "veitchii_earth_peaks": fig_peaks, "veitchii_earth_switches": fig_switches,
        "veitchii_earth_heating": fig_heating}


def main():
    setup()
    for name, f in FIGS.items():
        paths = save(lambda f=f: (setup(), f())[1], name, FIG, command=CMD)
        print(name, [f"{p.name} {p.stat().st_size // 1024} kB" for p in paths])


if __name__ == "__main__":
    main()
