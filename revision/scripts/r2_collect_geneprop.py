"""Revision round 1 (PCI Neuro), part 2: MAGMA gene-property results.

Collects the MAGMA --gene-covar runs made by ../magma/run_geneprop.sh and
answers reviewer 2, comments #4 and #5:

  #4  Gene z-statistic regressed on Delta-g (per-gene target-minus-rest
      expression difference), GLS with the gene-gene LD correlation, conditioned
      on gene size, gene density, sample size, inverse MAC (MAGMA internal) and
      on mean cortical expression (model A), plus PC1-3 gene loadings (model B).
      Spatial null: the same regression for 1000 spin-rotated target sets; the
      p-value is the share of rotated t-statistics at least as large as observed.
  #5  Band specificity as a direct contrast: t(alpha) - t(control), with a
      paired null built from the same 1000 rotations.

Also draws the Delta-g figure requested in #1a.
"""
from __future__ import annotations

import json
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd

REV = Path(__file__).resolve().parents[1]
MAG = REV / "magma"
RES = REV / "results"
FIG = REV / "figures"
PHENOS = ["alphaCz", "alphaOcc", "peakOcc", "thetaCz", "betaCz", "deltaCz"]
ALPHA = ["alphaCz", "alphaOcc", "peakOcc"]
CONTROLS = ["thetaCz", "betaCz", "deltaCz"]


def read_gsa(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep=r"\s+", comment="#")
    df["T"] = df["BETA"] / df["SE"]
    return df.set_index("VARIABLE")


def main() -> None:
    rows, spin_t = [], {}
    for model, ph in product("AB", PHENOS):
        obs = read_gsa(MAG / f"obs{model}_{ph}.gsa.out.txt").loc["dg"]
        sp = read_gsa(MAG / f"spin{model}_{ph}.gsa.out.txt")
        t_rot = sp.loc[sp.index.str.startswith("dg_s"), "T"].to_numpy()
        spin_t[(model, ph)] = t_rot
        rows.append({
            "model": model, "phenotype": ph, "n_genes": int(obs["NGENES"]),
            "beta": obs["BETA"], "se": obs["SE"], "t": obs["T"], "p_param_one_sided": obs["P"],
            "n_rotations": len(t_rot),
            "p_spin": (1 + (t_rot >= obs["T"]).sum()) / (len(t_rot) + 1),
            "z_vs_spin": (obs["T"] - t_rot.mean()) / t_rot.std(),
        })
    tab = pd.DataFrame(rows)
    tab.to_csv(RES / "geneprop_magma.csv", index=False)

    contrasts = []
    for model, a, c in product("AB", ALPHA, CONTROLS):
        ta = tab.query("model == @model and phenotype == @a")["t"].item()
        tc = tab.query("model == @model and phenotype == @c")["t"].item()
        d_rot = spin_t[(model, a)] - spin_t[(model, c)]
        d = ta - tc
        contrasts.append({"model": model, "alpha": a, "control": c, "t_diff": d,
                          "p_paired_spin_one_sided": (1 + (d_rot >= d).sum()) / (len(d_rot) + 1)})
    con = pd.DataFrame(contrasts)
    con.to_csv(RES / "geneprop_band_contrasts.csv", index=False)

    print(tab.round(4).to_string(index=False))
    print()
    print(con.round(4).to_string(index=False))
    (RES / "r2_geneprop.json").write_text(json.dumps(
        {"per_phenotype": tab.to_dict("records"), "band_contrasts": con.to_dict("records")},
        indent=2, default=float))
    figure(tab, spin_t)


def figure(tab: pd.DataFrame, spin_t: dict) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    dg = pd.read_csv(RES / "delta_g_glasser.csv")
    diag = json.loads((RES / "r1_location_diagnostics.json").read_text())
    fig, ax = plt.subplots(1, 3, figsize=(14, 4.2))

    a = ax[0]
    a.hist(dg["delta_g"], bins=80, color="0.75", edgecolor="none", label="all genes (n = 15,563)")
    for v in dg.loc[dg["alpha_top100"], "delta_g"]:
        a.axvline(v, ymin=0, ymax=0.06, color="C3", lw=0.8)
    a.axvline(dg["delta_g"].mean(), color="k", ls="--", lw=1, label=f"mean, all genes = {dg['delta_g'].mean():.3f}")
    a.axvline(dg.loc[dg["alpha_top100"], "delta_g"].mean(), color="C3", lw=1.5,
              label=f"mean, alpha top-100 = {dg.loc[dg['alpha_top100'], 'delta_g'].mean():.3f}")
    a.set_xlabel("Δg: target − rest expression (z across regions)")
    a.set_ylabel("genes")
    a.set_xticks([-1, -0.5, 0, 0.5, 1])
    a.set_title("A  Δg across genes (alpha top-100 in red)", loc="left", fontsize=10)
    a.legend(fontsize=7, frameon=False)

    b = ax[1]
    r2 = diag["part2"]["R2_dg_on_PC1to3_loadings"]
    t = spin_t[("A", "alphaCz")]
    obs = tab.query("model == 'A' and phenotype == 'alphaCz'")
    b.hist(t, bins=40, color="0.75", edgecolor="none")
    b.axvline(obs["t"].item(), color="C3", lw=2, label=f"observed, p_spin = {obs['p_spin'].item():.2f}")
    b.set_xlabel("gene-property t (Δg), rotated target sets")
    b.set_title("B  alphaCz: MAGMA gene-property vs spin null", loc="left", fontsize=10)
    b.legend(fontsize=7, frameon=False)

    c = ax[2]
    sub = tab.query("model == 'A'").set_index("phenotype").loc[PHENOS]
    colors = ["C3" if p in ALPHA else "0.55" for p in PHENOS]
    c.bar(PHENOS, sub["z_vs_spin"], color=colors)
    for i, p in enumerate(sub["p_spin"]):
        c.text(i, sub["z_vs_spin"].iloc[i] + 0.05 * np.sign(sub["z_vs_spin"].iloc[i] or 1), f"{p:.2f}",
               ha="center", va="bottom" if sub["z_vs_spin"].iloc[i] >= 0 else "top", fontsize=7)
    c.axhline(0, color="k", lw=0.6)
    lo, hi = sub["z_vs_spin"].min(), sub["z_vs_spin"].max()
    pad = 0.25 * (hi - min(lo, 0))
    c.set_ylim(min(lo, 0) - pad, hi + pad)          # room for the p labels
    c.set_ylabel("z vs spin null")
    c.set_title(f"C  Gene-property across phenotypes (p_spin)\nΔg explained by PC1–3 loadings: R² = {r2:.2f}",
                loc="left", fontsize=10)
    c.tick_params(axis="x", rotation=40)
    fig.tight_layout()
    FIG.mkdir(exist_ok=True)
    fig.savefig(FIG / "rev_fig_location_geneprop.png", dpi=200)
    print(f"[write] {FIG / 'rev_fig_location_geneprop.png'}")


if __name__ == "__main__":
    main()
