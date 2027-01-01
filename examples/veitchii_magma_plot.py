"""Figures of the tutorial "Inertial waves in a magma ocean" from the results of examples/veitchii_magma.jl.

Run from the repository root after the Julia script:

    python examples/veitchii_magma_plot.py

Reads out/veitchii_magma/*.json, writes a light and a dark SVG of every figure to docs/src/tutorials/panels/.
"""

import json
import os

import matplotlib.pyplot as plt
import numpy as np
from proteus_mpl.validation import save
from veitchii_earth_plot import ARROW, FIG, GREY, WONG, setup

RES = os.path.join("out", "veitchii_magma")
CMD = "python examples/veitchii_magma_plot.py"
RUN = {"no_rotation": ("no rotation, σ_R = 10⁻⁶ s⁻¹", GREY, ":"), "drag_1e-5": ("σ_R = 10⁻⁵ s⁻¹", WONG["sky"], "-"),
       "drag_1e-6": ("σ_R = 10⁻⁶ s⁻¹", WONG["blue"], "-")}


def load(tag):
    with open(os.path.join(RES, tag + ".json")) as f:
        return json.load(f)


def band(tag):
    d = load(tag)
    return np.array(d["sigma"]) / (2 * d["spin"]), np.array(d["re_k"]) + 1j * np.array(d["im_k"]), d


def fig_spectrum():
    """-Im k2 and Re k2 over the inertial band without rotation and at two drag rates."""
    fig, ax = plt.subplots(2, 1, figsize=(7.2, 5.2), sharex=True, constrained_layout=True,
                           gridspec_kw={"height_ratios": (2, 1)})
    for tag, (lab, col, ls) in RUN.items():
        x, k, _ = band(tag)
        ax[0].semilogy(x, -k.imag, color=col, ls=ls, label=lab)
        ax[1].plot(x, k.real, color=col, ls=ls)
    ax[0].set_ylabel("−Im k₂")
    ax[1].set_ylabel("Re k₂")
    ax[1].set_xlabel("forcing frequency σ / 2Ω (m = 2)")
    ax[1].set_xlim(x[0], 1)
    fig.legend(*ax[0].get_legend_handles_labels(), loc="outside upper center", ncol=3)
    ax[0].set_ylim(2e-5, 1.5e-3)
    x, k, _ = band("drag_1e-6")
    i = np.argmax(-k.imag)
    ax[0].annotate("inertial-wave peaks", xy=(x[i], -k[i].imag), xytext=(0.6, 1.1e-3), ha="right", arrowprops=ARROW)
    return fig


def fig_chain():
    """-Im k2 at drag 1e-6 for chain lengths 40, 60, 80 and 100, and their difference from n_max = 100."""
    x, k, _ = band("drag_1e-6")
    x, k = x[::2], k[::2]                      # the 161 frequencies of the checks
    fig, ax = plt.subplots(2, 1, figsize=(7.2, 4.8), sharex=True, constrained_layout=True,
                           gridspec_kw={"height_ratios": (2, 1)})
    for tag, col, ls in (("check_n40", WONG["orange"], "-"), ("check_n60", WONG["green"], "-"),
                         ("check_n80", WONG["purple"], "-")):
        xc, kc, d = band(tag)
        assert np.allclose(xc, x, rtol=1e-9)
        lab = f"n_max = {d['settings']['n_max']}"
        ax[0].semilogy(xc, -kc.imag, color=col, ls=ls, lw=0.9, label=lab)
        ax[1].semilogy(xc, np.abs(kc.imag / k.imag - 1), color=col, ls=ls, lw=0.9)
    ax[0].semilogy(x, -k.imag, color=WONG["blue"], ls=(0, (4, 2)), label="n_max = 100")
    ax[0].set_ylabel("−Im k₂")
    ax[1].set_ylabel("change from n_max = 100")
    ax[1].set_xlabel("forcing frequency σ / 2Ω (m = 2)")
    ax[1].set_xlim(x[0], 1)
    ax[1].set_ylim(1e-5, 3)
    fig.legend(*ax[0].get_legend_handles_labels(), loc="outside upper center", ncol=4)
    return fig


FIGS = {"veitchii_magma_spectrum": fig_spectrum, "veitchii_magma_chain": fig_chain}


def main():
    setup()
    for name, f in FIGS.items():
        paths = save(lambda f=f: (setup(), f())[1], name, FIG, command=CMD)
        print(name, [f"{p.name} {p.stat().st_size // 1024} kB" for p in paths])


if __name__ == "__main__":
    main()
