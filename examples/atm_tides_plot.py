"""Figures of the tutorial "Atmospheric tides of an Earth-size planet" from the results of examples/atm_tides.jl.

Run from the repository root after the Julia script:

    python examples/atm_tides_plot.py [results folder, default out/atm_tides]

Reads profile.csv, sweep.csv and rotation.csv, writes docs/src/tutorials/panels/atm_tides_*.svg.
"""

import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import proteus_mpl  # noqa: E402

RES = sys.argv[1] if len(sys.argv) > 1 else os.path.join("out", "atm_tides")
FIG = os.path.join("docs", "src", "tutorials", "panels")

# Wong (2011) colour-blind palette
WONG = {"black": "#000000", "orange": "#E69F00", "sky": "#56B4E9", "green": "#009E73",
        "blue": "#0072B2", "red": "#D55E00", "purple": "#CC79A7"}

proteus_mpl.use("white")
plt.rcParams.update({
    "font.size": 9, "axes.labelsize": 9, "legend.fontsize": 8, "xtick.labelsize": 8, "ytick.labelsize": 8,
    "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
    "xtick.minor.visible": False, "ytick.minor.visible": False, "axes.grid": False, "lines.linewidth": 1.3,
    "font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans"], "svg.fonttype": "none", "figure.dpi": 150,
    "savefig.dpi": 150,
})
ARROW = {"arrowstyle": "->", "lw": 0.7, "color": "#333333"}


def table(name):
    return np.genfromtxt(os.path.join(RES, name), delimiter=",", names=True)


def save(fig, name):
    for ax in fig.axes:
        ax.minorticks_off()  # the minor ticks of a log axis would take the SVG above 60 kB
    os.makedirs(FIG, exist_ok=True)
    path = os.path.join(FIG, name + ".svg")
    fig.savefig(path, transparent=True, bbox_inches="tight")
    if os.environ.get("ATM_TIDES_PNG"):  # a raster copy for a quick look, into that folder
        fig.savefig(os.path.join(os.environ["ATM_TIDES_PNG"], name + ".png"), bbox_inches="tight")
    plt.close(fig)
    print(f"{path}: {os.path.getsize(path) / 1e3:.1f} kB")


def profile():
    p = table("profile.csv")
    fig, (a, b) = plt.subplots(1, 2, figsize=(6.4, 3.4), sharey=True, gridspec_kw={"wspace": 0.08})
    a.plot(p["T_K"], p["z_km"], color=WONG["black"])
    a.set_xlabel("temperature T [K]")
    a.set_ylabel("height above the ground [km]")
    b.plot(1e3 * p["J_W_per_kg"], p["z_km"], color=WONG["red"])
    b.set_xlabel("heating amplitude J [mW kg⁻¹]")
    i = np.argmax(p["J_W_per_kg"])
    b.annotate("ozone-like layer", xy=(1e3 * p["J_W_per_kg"][i], p["z_km"][i]), xytext=(6, 70), arrowprops=ARROW)
    j = np.searchsorted(p["z_km"], 3.0)
    b.annotate("water-vapour-like tail", xy=(1e3 * p["J_W_per_kg"][j], p["z_km"][j]), xytext=(5, 14),
               arrowprops=ARROW)
    for ax in (a, b):
        ax.set_ylim(0, p["z_km"][-1])
    save(fig, "atm_tides_profile")


def gravitational(s):
    sig = s["sigma"]
    fig, (a, b) = plt.subplots(2, 1, figsize=(6.4, 4.6), sharex=True, gridspec_kw={"hspace": 0.08})
    a.plot(sig, 1e3 * (s["Re_k"] - s["Re_k_int"]), color=WONG["blue"])
    a.set_ylabel("Re k − Re k (no gas)  [10⁻³]")
    b.loglog(sig, -s["Im_k"], color=WONG["blue"])
    b.set_ylabel("−Im k")
    b.set_xlabel("forcing frequency σ [rad s⁻¹]")
    b.set_ylim(0.3 * min(-s["Im_k"]), 3 * max(-s["Im_k"]))
    i = np.argmax(-s["Im_k"])
    b.annotate("Lamb wave of degree 2", xy=(sig[i], -s["Im_k"][i]), xytext=(4e-7, 3e-5), arrowprops=ARROW)
    b.annotate("−Im k ∝ σ", xy=(sig[6], -s["Im_k"][6]), xytext=(2e-8, 3e-7), arrowprops=ARROW)
    a.set_xlim(sig[0], sig[-1])
    save(fig, "atm_tides_gravitational")


def thermal(s, rot):
    sig = s["sigma"]
    fig, (a, b) = plt.subplots(2, 1, figsize=(6.4, 4.6), sharex=True, gridspec_kw={"hspace": 0.08})
    a.loglog(sig, np.hypot(s["Re_dpJ"], s["Im_dpJ"]), color=WONG["red"], label="no rotation")
    if rot is not None:
        a.loglog([rot["sigma"]], [np.hypot(rot["Re_dpJ_rot"], rot["Im_dpJ_rot"])], "o", color=WONG["purple"],
                 ms=5, label="with rotation (m = 2 chain)")
        a.legend(loc="lower left", frameon=False)
    a.set_ylabel("|δp| at the ground [Pa]")
    b.semilogx(sig, 1e4 * s["Re_kJ"], color=WONG["red"], label="Re")
    b.semilogx(sig, 1e4 * s["Im_kJ"], color=WONG["orange"], ls="--", label="Im")
    b.axhline(0, color="#999999", lw=0.6)
    b.set_ylabel("potential at R [10⁻⁴ m² s⁻²]")
    b.set_xlabel("forcing frequency σ [rad s⁻¹]")
    b.legend(loc="upper left", frameon=False)
    i = np.searchsorted(sig, 3e-8)
    b.annotate("Im ∝ σ", xy=(sig[i], 1e4 * s["Im_kJ"][i]), xytext=(4e-8, 12), arrowprops=ARROW)
    b.set_xlim(sig[0], sig[-1])
    save(fig, "atm_tides_thermal")


if __name__ == "__main__":
    s = table("sweep.csv")
    rp = os.path.join(RES, "rotation.csv")
    rot = table("rotation.csv") if os.path.exists(rp) else None
    profile()
    gravitational(s)
    thermal(s, rot)
