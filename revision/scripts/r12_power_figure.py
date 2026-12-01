"""Revision round 1 (PCI Neuro), batch 2, part 12: power figure from r11 outputs."""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

REV = Path(__file__).resolve().parents[1]
RES, FIG = REV / "results", REV / "figures"


def main() -> None:
    a = pd.read_csv(RES / "power_geneset.csv")
    b = pd.read_csv(RES / "power_continuous.csv")
    c = pd.read_csv(RES / "power_magma.csv")
    info = json.loads((RES / "r11_power_simulation.json").read_text())
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))

    x = ax[0]
    for col, lab, st in [("power_p_geneset", "random-gene-set null", "-o"),
                         ("power_p_spin_z", "spin-standardised vs random sets", "-s"),
                         ("power_p_spin", "spin test only", "--^")]:
        x.plot(a["mean_excess_dg"], a[col], st, ms=4, label=lab)
    x.axvline(info["A"]["info"]["observed_alphaCz_excess_dg"], color="C3", lw=1.2, ls=":",
              label="observed alphaCz top-100")
    x.axhline(0.05, color="0.6", lw=0.6)
    x.axhline(0.8, color="0.6", lw=0.6, ls="--")
    x.set_xlabel("set mean Δg above the location baseline")
    x.set_ylabel("share of simulations with p < 0.05")
    x.set_title("A  Top-100 gene-set analysis (planted sets)", loc="left", fontsize=10)
    for _, r in a.iterrows():
        x.annotate(f"{int(r['n_planted'])}", (r["mean_excess_dg"], 1.02), ha="center", fontsize=6, color="0.4",
                   annotation_clip=False)
    x.text(0.99, 0.1, "numbers on top: planted genes (of 84)\nfrom the top decile of Δg",
           transform=x.transAxes, ha="right", fontsize=7, color="0.4")
    x.set_ylim(0, 1.08)
    x.legend(fontsize=7, frameon=False, loc="center right")

    y = ax[1]
    for col, lab, st in [("power_geneprop_ols", "gene-property (OLS, covariates), gene null", "-o"),
                         ("power_cont_gene", "continuous score, gene null", "-s"),
                         ("power_cont_spin", "continuous score, spin null", "--^")]:
        y.plot(b["rho"], b[col], st, ms=4, label=lab)
    y.plot(c["rho"], c["power"], "D", color="k", ms=5, label="MAGMA gene-property (GLS), 40 runs")
    y.axvline(info["B_observed_rho_alphaCz"], color="C3", lw=1.2, ls=":", label="observed alphaCz (unconditioned)")
    y.axhline(0.05, color="0.6", lw=0.6)
    y.axhline(0.8, color="0.6", lw=0.6, ls="--")
    y.set_xlabel("simulated correlation between gene z and Δg (ρ)")
    y.set_title("B  Gene-level association (synthetic z)", loc="left", fontsize=10)
    y.set_ylim(0, 1.08)
    y.legend(fontsize=7, frameon=False, loc="lower right")
    fig.tight_layout()
    FIG.mkdir(exist_ok=True)
    fig.savefig(FIG / "rev_fig_power.png", dpi=200)
    print(FIG / "rev_fig_power.png")


if __name__ == "__main__":
    main()
