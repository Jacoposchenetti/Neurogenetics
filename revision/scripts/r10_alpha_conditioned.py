"""Revision round 1 (PCI Neuro), batch 2, part 10: alpha conditioned on the
other bands (reviewer 2, comment #5).

The ENIGMA-EEG band phenotypes share samples and genetics, so alpha gene
statistics partly carry broadband signal. Two versions of "alpha beyond the
other bands":

  (a) MAGMA gene-property: alpha gene z regressed on Delta-g, conditioned on
      the theta, beta and delta gene z-statistics (plus MAGMA internal
      covariates and mean expression). Spin null from the same 1000 rotated
      Delta-g columns as r1/r2.
  (b) Residualised alpha z (OLS on theta, beta, delta z across genes): an
      alpha-specific top-100 set and continuous score, tested with the
      published spin null and the random-gene-set null.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REV = HERE.parent
CLONE = REV.parent                      # repository root
ORIG = CLONE                            # MAGMA inputs come from the Tier-2 pipeline
MAGMA = Path(os.environ.get("MAGMA_BIN", ORIG / "data/reference/magma.exe"))
sys.path.insert(0, str(CLONE / "scripts"))
sys.path.insert(0, str(HERE))
import enrichment_lib as EL  # noqa: E402
from r7_decompose_continuous import read_raw_meta  # noqa: E402

RES, MAG = REV / "results", REV / "magma"
SEED = 20260721
N_GENESET = 10000
ALPHA = ["alphaCz", "alphaOcc", "peakOcc"]
CONTROLS = ["thetaCz", "betaCz", "deltaCz"]


def main() -> None:
    raw = {ph: read_raw_meta(ORIG / f"results/tables/magma/{ph}.genes.raw")["Z"] for ph in ALPHA + CONTROLS}
    Zg = pd.DataFrame(raw).dropna()
    out = {"n_genes_all_bands": int(len(Zg)), "gene_z_correlations": Zg.corr().round(4).to_dict()}

    # (a) MAGMA with control-band z as hidden conditioning covariates
    spin_cov = pd.read_csv(MAG / "covar_spin.txt", sep=" ")
    ctrl = Zg[CONTROLS].rename(columns=lambda c: f"z_{c}")
    cov = spin_cov.drop(columns=["pc1", "pc2", "pc3"]).merge(ctrl, left_on="GENE", right_index=True)
    obs = pd.read_csv(MAG / "covar_obs.txt", sep=" ")[["GENE", "dg"]]
    cov = obs.merge(cov, on="GENE")
    cov.to_csv(MAG / "covar_cond.txt", sep=" ", index=False, float_format="%.6g")
    hide = "condition-hide=avg_expr," + ",".join(f"z_{c}" for c in CONTROLS)
    rows_a = []
    for ph in ALPHA:
        o = MAG / f"cond_{ph}"
        subprocess.run([str(MAGMA), "--gene-results", str(ORIG / f"results/tables/magma/{ph}.genes.raw"),
                        "--gene-covar", str(MAG / "covar_cond.txt"), "--model", hide, "direction=pos",
                        "--out", str(o)], check=True, capture_output=True)
        g = pd.read_csv(f"{o}.gsa.out.txt", sep=r"\s+", comment="#").set_index("VARIABLE")
        t = g["BETA"] / g["SE"]
        t_obs, t_rot = float(t["dg"]), t[t.index.str.startswith("dg_s")].to_numpy()
        rows_a.append({"phenotype": ph, "n_genes": int(g.loc["dg", "NGENES"]), "t": t_obs,
                       "p_param": float(g.loc["dg", "P"]),
                       "p_spin": float((1 + (t_rot >= t_obs).sum()) / (len(t_rot) + 1))})
        print(ph, "magma done", flush=True)
    out["magma_conditioned"] = rows_a

    # (b) residualised alpha z: alpha-specific top-100 and continuous score
    spins, ids = EL.load_or_make_spins(10000, SEED)
    mask = EL.masks_for(ids)["full"]
    expr = pd.read_csv(CLONE / "data/derived/ahba_expression_glasser.csv", index_col=0).loc[ids]
    genes = expr.columns.to_numpy()
    Z = (expr - expr.mean(0)) / expr.std(0, ddof=0)
    dg = Z[mask].mean(0) - Z[~mask].mean(0)
    ranked = pd.read_csv(CLONE / "results/tables/alphaCz_genes_ranked.csv")
    ent2sym = ranked.drop_duplicates("GENE").set_index("GENE")["symbol"]
    A = np.column_stack([np.ones(len(Zg)), Zg[CONTROLS].to_numpy()])
    rng = np.random.default_rng(SEED)
    rows_b = []
    for ph in ALPHA:
        y = Zg[ph].to_numpy()
        beta = np.linalg.lstsq(A, y, rcond=None)[0]
        res = pd.Series(y - A @ beta, index=Zg.index)
        res.index = ent2sym.reindex(res.index).to_numpy()
        res = res[res.index.notna()]
        res = res[~res.index.duplicated(keep=False)]
        res_in = res[res.index.isin(genes)]
        top = res_in.sort_values(ascending=False).index[:100].tolist()
        orig_top = [g for g in (CLONE / f"data/derived/{ph}_genes_top100.txt").read_text().split() if g in genes]
        idx = np.isin(genes, top)
        obs = float(dg[idx].mean())
        null = np.array([dg.to_numpy()[rng.choice(len(genes), idx.sum(), replace=False)].mean() for _ in range(N_GENESET)])
        topmap = Z.loc[:, idx].mean(1).to_numpy()
        gz = pd.DataFrame({"symbol": res.index, "ZSTAT": res.to_numpy(), "P": np.nan})
        cont = np.asarray(EL.continuous_score(expr, gz, "spearman"))
        ts = EL.spin_pvalue(topmap, mask, spins, "greater")
        cs = EL.spin_pvalue(cont, mask, spins, "greater")
        rows_b.append({"phenotype": ph, "r2_on_controls": float(1 - res.var() / y.var()),
                       "overlap_with_published_top100": len(set(top) & set(orig_top)),
                       "top100_diff": obs, "top100_p_spin": ts["p_spin"],
                       "top100_p_geneset": float((1 + (null >= obs).sum()) / (N_GENESET + 1)),
                       "continuous_diff": cs["diff"], "continuous_p_spin": cs["p_spin"]})
    out["residualised"] = rows_b
    (RES / "r10_alpha_conditioned.json").write_text(json.dumps(out, indent=2))
    pd.DataFrame(rows_a).to_csv(RES / "alpha_conditioned_magma.csv", index=False)
    pd.DataFrame(rows_b).to_csv(RES / "alpha_conditioned_residualised.csv", index=False)
    pd.set_option("display.width", 220)
    print(json.dumps(out["gene_z_correlations"], indent=1))
    print(pd.DataFrame(rows_a).round(4).to_string(index=False))
    print(pd.DataFrame(rows_b).round(4).to_string(index=False))


if __name__ == "__main__":
    main()
