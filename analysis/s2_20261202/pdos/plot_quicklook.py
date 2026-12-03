#!/usr/bin/env python3
"""plot_quicklook.py -- quick-look PNG for the lead (not a paper figure): fragment-resolved PBE PDOS of the eight systems
from out/curves/<ID>_fragment_pdos.dat, against E - VBM (DOS-set VBM), with the 0.5 eV route-B windows shaded and the
route-B cation share of each window (from out/pdos_fragments.json) in the panel title. Every number shown is a candidate
row of candidate_rows.csv (PDOS_cation_anion_pct_*_0.5eV_PBE_projwfc).

usage (piserver): ~/.venvs/sulfa/bin/python -I plot_quicklook.py --out OUTDIR   (reads OUTDIR/curves, OUTDIR/pdos_fragments.json)
"""
import argparse
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

SYS = ["KDP_a_Fdd2", "KDP_b_ice", "KDP_c_midH", "SA_NO3", "SA_H2PO4", "SA_ClO4", "SA_Cl", "SA_SO4"]
LAB = {"KDP_a_Fdd2": ("K$^+$", "H$_2$PO$_4^-$"), "KDP_b_ice": ("K$^+$", "H$_2$PO$_4^-$"),
       "KDP_c_midH": ("K$^+$", "PO$_4$H$_2$ (by element)"), "SA_NO3": ("cation", "NO$_3^-$"),
       "SA_H2PO4": ("cation", "H$_2$PO$_4^-$"), "SA_ClO4": ("cation", "ClO$_4^-$"), "SA_Cl": ("cation", "Cl$^-$"),
       "SA_SO4": ("cation", "SO$_4^{2-}$")}
C_CAT, C_AN, C_TOT = "#257de0", "#f47230", "#9c9c9c"   # dataviz reference slots 1, 2; neutral grey
TXT, TXT2 = "#191919", "#666666"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    A = ap.parse_args()
    M = json.load(open(os.path.join(A.out, "pdos_fragments.json")))
    plt.rcParams.update({"font.size": 8, "axes.edgecolor": TXT2, "axes.labelcolor": TXT, "xtick.color": TXT2,
                         "ytick.color": TXT2, "axes.spines.top": False, "axes.spines.right": False})
    fig, axs = plt.subplots(2, 4, figsize=(13, 6), dpi=150)
    for ax, sid in zip(axs.flat, SYS):
        r = M["systems"][sid]
        d = np.loadtxt(os.path.join(A.out, "curves", f"{sid}_fragment_pdos.dat"))
        hdr = [l for l in open(os.path.join(A.out, "curves", f"{sid}_fragment_pdos.dat"))
               if l.startswith("# E_minus_VBM_eV")][0].split()[1:]
        x = d[:, 0]
        gap = r["edges"]["gap_dos_set_eV"]
        m = (x >= -4.0) & (x <= gap + 4.0)
        ncat = r["fragments"]["n_cation"]
        y = {k: d[m, hdr.index(k)] / ncat for k in ("pdos_projected_sum", "cation", "anion")}
        ymax = 1.08 * max(y["pdos_projected_sum"].max(), 1e-9)
        ax.axvspan(-0.5, 0.0, color="#ececec", lw=0, zorder=0)
        ax.axvspan(gap, gap + 0.5, color="#ececec", lw=0, zorder=0)
        ax.plot(x[m], y["pdos_projected_sum"], color=C_TOT, lw=1.0, label="projected total", zorder=1)
        ax.plot(x[m], y["cation"], color=C_CAT, lw=1.6, label="cation", zorder=3)
        ax.plot(x[m], y["anion"], color=C_AN, lw=1.6, label="anion", zorder=2)
        ax.set_xlim(-4.0, gap + 4.0)
        ax.set_ylim(0, ymax)
        ax.grid(axis="y", color="#e6e6e6", lw=0.5)
        b = r["routeB"]["windows"]["0.5"]
        ax.set_title(f"{sid}: cation share VB {100 * b['VB']['fraction']['cation']:.1f} % | "
                     f"CB {100 * b['CB']['fraction']['cation']:.1f} %", fontsize=8, color=TXT)
        # direct labels (relief rule): at the VB peak of each fragment curve inside the plotted range
        for key, col, name, off in (("cation", C_CAT, LAB[sid][0], (-6, 4)), ("anion", C_AN, LAB[sid][1], (4, -10))):
            vb = (x[m] < 0)
            i = int(np.argmax(np.where(vb, y[key], -1)))
            ax.annotate(name, (x[m][i], y[key][i]), xytext=off, textcoords="offset points", fontsize=7,
                        color=TXT, ha="right" if key == "cation" else "left")
        ax.set_xlabel("E - VBM (eV)")
    for ax in axs[:, 0]:
        ax.set_ylabel("PDOS (states/eV per cation)")
    h, l_ = axs[0, 0].get_legend_handles_labels()
    fig.legend(h, l_, loc="upper center", bbox_to_anchor=(0.5, 0.965), ncol=3, frameon=False, fontsize=8)
    fig.suptitle("QUICK LOOK (not a paper figure): PBE fragment PDOS (projwfc.x Loewdin, Gaussian 0.068 eV); grey bands"
                 " = 0.5 eV windows below the VBM and above the CBM (route B); character is PBE's",
                 fontsize=8, color=TXT2, y=0.995)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    fig.savefig(os.path.join(A.out, "pdos_quicklook.png"))


if __name__ == "__main__":
    main()
