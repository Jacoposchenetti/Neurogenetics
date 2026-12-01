"""Revision round 1 (PCI Neuro), part 4b: donor and sampling robustness.

Reviewer 2, comments #1c and #8. Using the per-donor matrices from
r4_abagen_per_donor.py, every primary statistic is recomputed for:

  full              mean of the five donors (must match the published matrix)
  lodo_<donor>      leave-one-donor-out: mean of the other four
  directly_sampled  only parcels holding at least one AHBA sample in any donor
                    (excluded parcels are NaN; the spin null skips them)

Statistics follow enrichment_lib.spin_pvalue (target mean of the map vs the
same quantity over spin-rotated maps). The top-100 random-gene-set null is
drawn from Delta-g, since the top-100 enrichment is the set's mean Delta-g.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata

REV = Path(__file__).resolve().parents[1]
CLONE = REV.parent                      # repository root
sys.path.insert(0, str(CLONE / "scripts"))
import enrichment_lib as EL  # noqa: E402

SEED = 20260721
N_GENESET = 10000


def spin_p(score: np.ndarray, mask: np.ndarray, spins: np.ndarray) -> dict:
    obs = np.nanmean(score[mask])
    null = np.nanmean(score[spins][mask], axis=0)
    return {"target_mean": float(obs), "z_vs_null": float((obs - null.mean()) / null.std()),
            "p_spin": float((1 + (null >= obs).sum()) / (len(null) + 1))}


def evaluate(X: np.ndarray, incl: np.ndarray, mask: np.ndarray, spins: np.ndarray,
             genes: np.ndarray, alpha_idx: np.ndarray, gz: pd.Series, rng) -> dict:
    Z = np.full_like(X, np.nan, dtype=float)
    Xi = X[incl]
    Z[incl] = (Xi - Xi.mean(0)) / Xi.std(0, ddof=0)
    t, r = mask & incl, ~mask & incl
    dg = Z[t].mean(0) - Z[r].mean(0)
    res = {"n_regions": int(incl.sum()), "n_target": int(t.sum())}
    res["baseline"] = {"mean_dg_all_genes": float(dg.mean()), **spin_p(np.nanmean(Z, 1), mask, spins)}
    obs = float(dg[alpha_idx].mean())
    null = np.array([dg[rng.choice(len(genes), len(alpha_idx), replace=False)].mean() for _ in range(N_GENESET)])
    res["top100"] = {"obs_diff": obs, **spin_p(Z[:, alpha_idx].mean(1), mask, spins),
                     "p_geneset": float((1 + (null >= obs).sum()) / (N_GENESET + 1))}
    shared = np.flatnonzero(np.isin(genes, gz.index))
    zz = rankdata(gz.loc[genes[shared]].to_numpy())
    zc = zz - zz.mean()
    cont = np.full(len(X), np.nan)
    R = np.apply_along_axis(rankdata, 1, X[incl][:, shared])
    Rc = R - R.mean(1, keepdims=True)
    cont[incl] = (Rc @ zc) / np.sqrt((Rc ** 2).sum(1) * (zc ** 2).sum())
    res["continuous"] = {"obs_diff": float(np.nanmean(cont[t]) - np.nanmean(cont[r])), **spin_p(cont, mask, spins)}
    return res


def main() -> None:
    spins, ids = EL.load_or_make_spins(10000, SEED)
    mask = EL.masks_for(ids)["full"]
    d = np.load(REV / "results" / "ahba_glasser_per_donor.npz", allow_pickle=True)
    regions = list(d["regions"])
    order = [regions.index(i) for i in ids]
    stack = d["expr"][:, order, :].astype(float)
    genes, donors = d["genes"], [str(x) for x in d["donors"]]
    counts = pd.read_csv(REV / "results" / "ahba_glasser_sample_counts.csv", index_col=0).loc[ids]
    gz = pd.read_csv(CLONE / "data/derived/alphaCz_geneZ.csv").dropna(subset=["ZSTAT"]).drop_duplicates("symbol").set_index("symbol")["ZSTAT"]
    alpha = (CLONE / "data/derived/alphaCz_genes_top100.txt").read_text().split()
    alpha_idx = np.flatnonzero(np.isin(genes, alpha))
    allreg = np.ones(len(ids), bool)
    sampled = (counts.to_numpy() > 0).any(1)
    info = pd.read_csv(CLONE / "data/reference/glasser_360_info.csv").set_index("id")
    left = (info.loc[ids, "hemisphere"] == "L").to_numpy()

    out = {"sampling": {
        "parcels_directly_sampled": int(sampled.sum()),
        "targets_directly_sampled": int((sampled & mask).sum()),
        "left_sampled_of_180": int((sampled & left).sum()),
        "right_sampled_of_180": int((sampled & ~left).sum())}}
    rng = np.random.default_rng(SEED)
    out["full"] = evaluate(np.nanmean(stack, 0), allreg, mask, spins, genes, alpha_idx, gz, rng)
    for k, dn in enumerate(donors):
        keep = [j for j in range(len(donors)) if j != k]
        out[f"lodo_{dn}"] = evaluate(np.nanmean(stack[keep], 0), allreg, mask, spins, genes, alpha_idx, gz, rng)
    out["directly_sampled"] = evaluate(np.nanmean(stack, 0), sampled, mask, spins, genes, alpha_idx, gz, rng)

    rows = [{"variant": v, "n_target": r["n_target"],
             "baseline_dg": r["baseline"]["mean_dg_all_genes"], "baseline_p_spin": r["baseline"]["p_spin"],
             "top100_diff": r["top100"]["obs_diff"], "top100_p_spin": r["top100"]["p_spin"],
             "top100_p_geneset": r["top100"]["p_geneset"],
             "continuous_diff": r["continuous"]["obs_diff"], "continuous_p_spin": r["continuous"]["p_spin"]}
            for v, r in out.items() if v != "sampling"]
    tab = pd.DataFrame(rows)
    tab.to_csv(REV / "results" / "donor_robustness.csv", index=False)
    (REV / "results" / "r5_donor_robustness.json").write_text(json.dumps(out, indent=2))
    print(json.dumps(out["sampling"], indent=2))
    print(tab.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
