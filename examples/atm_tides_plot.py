"""Figures of the tutorial "Atmospheric tides of an Earth-size planet" from the results of examples/atm_tides.jl.

Run from the repository root after the Julia script:

    python examples/atm_tides_plot.py [results folder, default out/atm_tides]

Reads profile.csv, sweep.csv and rotation.csv, writes a light and a dark SVG of every figure to
docs/src/tutorials/panels/.
"""

import os
import sys

import matplotlib.pyplot as plt
import numpy as np
from proteus_mpl.validation import save
from veitchii_earth_plot import ARROW, FIG, GREY, WONG, setup

RES = sys.argv[1] if len(sys.argv) > 1 else os.path.join("out", "atm_tides")
CMD = "python examples/atm_tides_plot.py"


def table(name):
    return np.genfromtxt(os.path.join(RES, name), delimiter=",", names=True)


def fig_profile():
    """Temperature and heating amplitude of the atmosphere against height."""
    p = table("profile.csv")
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 3.4), sharey=True, constrained_layout=True)
    a.plot(p["T_K"], p["z_km"], color=WONG["blue"])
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
    return fig


def fig_gravitational():
    """What the air adds to Re k, and -Im k of the column, against forcing frequency."""
    s = table("sweep.csv")
    sig = s["sigma"]
    fig, (a, b) = plt.subplots(2, 1, figsize=(7.2, 4.8), sharex=True, constrained_layout=True)
    a.semilogx(sig, 1e3 * (s["Re_k"] - s["Re_k_int"]), color=WONG["blue"])
    a.set_ylabel("Re k − Re k (no air) [10⁻³]")
    b.loglog(sig, -s["Im_k"], color=WONG["blue"])
    b.set_ylabel("−Im k")
    b.set_xlabel("forcing frequency σ [rad s⁻¹]")
    b.set_ylim(0.3 * min(-s["Im_k"]), 3 * max(-s["Im_k"]))
    i = np.argmax(-s["Im_k"])
    b.annotate("Lamb wave of degree 2", xy=(sig[i], -s["Im_k"][i]), xytext=(4e-7, 3e-5), arrowprops=ARROW)
    b.annotate("−Im k ∝ σ", xy=(sig[6], -s["Im_k"][6]), xytext=(2e-8, 3e-7), arrowprops=ARROW)
    b.set_xlim(sig[0], sig[-1])
    for ax in (a, b):
        ax.minorticks_off()   # the minor ticks of a log axis take the SVG above 60 kB
    return fig


def fig_thermal():
    """Ground pressure and external potential of the thermal tide against forcing frequency."""
    s = table("sweep.csv")
    sig = s["sigma"]
    fig, (a, b) = plt.subplots(2, 1, figsize=(7.2, 4.8), sharex=True, constrained_layout=True)
    a.loglog(sig, np.hypot(s["Re_dpJ"], s["Im_dpJ"]), color=WONG["red"], label="no rotation")
    if os.path.exists(os.path.join(RES, "rotation.csv")):
        rot = table("rotation.csv")
        a.loglog([rot["sigma"]], [np.hypot(rot["Re_dpJ_rot"], rot["Im_dpJ_rot"])], "o", color=WONG["purple"],
                 ms=5, label="with rotation (m = 2 chain)")
        a.legend(loc="lower left")
    a.set_ylabel("|δp| at the ground [Pa]")
    b.semilogx(sig, 1e4 * s["Re_kJ"], color=WONG["red"], label="Re")
    b.semilogx(sig, 1e4 * s["Im_kJ"], color=WONG["orange"], ls=(0, (4, 2)), label="Im")
    b.axhline(0, color=GREY, lw=0.6)
    b.set_ylabel("potential at R [10⁻⁴ m² s⁻²]")
    b.set_xlabel("forcing frequency σ [rad s⁻¹]")
    b.legend(loc="upper left")
    i = np.searchsorted(sig, 3e-8)
    b.annotate("Im ∝ σ", xy=(sig[i], 1e4 * s["Im_kJ"][i]), xytext=(4e-8, 12), arrowprops=ARROW)
    b.set_xlim(sig[0], sig[-1])
    for ax in (a, b):
        ax.minorticks_off()
    return fig


FIGS = {"atm_tides_profile": fig_profile, "atm_tides_gravitational": fig_gravitational,
        "atm_tides_thermal": fig_thermal}


def main():
    setup()
    for name, f in FIGS.items():
        paths = save(lambda f=f: (setup(), f())[1], name, FIG, command=CMD)
        print(name, [f"{p.name} {p.stat().st_size // 1024} kB" for p in paths])


if __name__ == "__main__":
    main()
