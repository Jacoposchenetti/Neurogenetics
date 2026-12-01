"""Revision round 1 (PCI Neuro), batch 2, part 8: matched and
co-expression-preserving gene-set nulls, with per-set spin standardisation
(reviewer 2, comment #3).

For each phenotype's top-100 set (genes present in the expression matrix):

  random       random genes, equal size (the published gene-set null)
  matched      one gene drawn from each set gene's 100 nearest neighbours in
               (log gene length, log SNP density, mean cortical expression),
               rank-standardised; set genes excluded from the pools
  matched_coexpr  matched sets whose mean pairwise co-expression across
               regions lies within +/- 0.25 SD (of the matched distribution)
               of the observed set's

Two statistics per set:
  raw          target-minus-rest difference of the set's top-n map (= mean
               Delta-g of the set), as published
  spin_z       the same, standardised by the set's own spin null (1000
               rotations): (obs - mean_rot) / sd_rot. Comparing spin_z across
               sets asks whether the observed set is more target-specific
               than other sets once each set's spatial autocorrelation is
               accounted for.
p = share of null sets at least as large as observed (one-sided), 10,000 sets.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata

HERE = Path(__file__).resolve().parent
REV = HERE.parent
CLONE = REV.parent                      # repository root
sys.path.insert(0, str(CLONE / "scripts"))
sys.path.insert(0, str(HERE))
import enrichment_lib as EL  # noqa: E402
from r1_location_diagnostics import rotation_weights  # noqa: E402

RES = REV / "results"
SEED = 20260721
N_SETS = 10000
N_ROT = 1000
K_NN = 100
PHENOS = ["alphaCz", "alphaOcc", "peakOcc", "thetaCz", "betaCz", "deltaCz"]


def mean_pair_corr(Zs: np.ndarray, idx: np.ndarray) -> float:
    """Mean pairwise Pearson correlation across regions of columns idx.

    Zs columns are z-scored (ddof=0) so corr = col_i . col_j / n.
    """
    n, k = Zs.shape[0], len(idx)
    s = Zs[:, idx].sum(1)
    return float((s @ s - k * n) / (k * (k - 1) * n))


def main() -> None:
    spins, ids = EL.load_or_make_spins(10000, SEED)
    mask = EL.masks_for(ids)["full"]
    expr = pd.read_csv(CLONE / "data/derived/ahba_expression_glasser.csv", index_col=0).loc[ids]
    genes = expr.columns.to_numpy()
    X = expr.to_numpy()
    Z = (X - X.mean(0)) / X.std(0, ddof=0)
    w = np.where(mask, 1.0 / mask.sum(), -1.0 / (~mask).sum())
    dg = w @ Z
    W = rotation_weights(spins, mask, N_ROT)
    DGrot = (W @ Z).astype(np.float32)                       # rotations x genes

    ranked = pd.read_csv(CLONE / "results/tables/alphaCz_genes_ranked.csv").drop_duplicates("symbol").set_index("symbol")
    has = np.isin(genes, ranked.index)
    length = np.full(len(genes), np.nan)
    nsnp = np.full(len(genes), np.nan)
    length[has] = (ranked.loc[genes[has], "STOP"] - ranked.loc[genes[has], "START"]).to_numpy(float)
    nsnp[has] = ranked.loc[genes[has], "NSNPS"].to_numpy(float)
    avg = X.mean(0)
    pool_ok = has & (length > 0) & (nsnp > 0)
    feats = np.column_stack([np.log(length), np.log(nsnp / length), avg])
    F = np.full_like(feats, np.nan)
    for j in range(3):
        F[pool_ok, j] = (rankdata(feats[pool_ok, j]) - 0.5) / pool_ok.sum()
    F = (F - np.nanmean(F, 0)) / np.nanstd(F, 0)

    rng = np.random.default_rng(SEED)
    out, rows = {}, []
    for ph in PHENOS:
        top = [g for g in (CLONE / f"data/derived/{ph}_genes_top100.txt").read_text().split() if g in expr.columns]
        s_idx = np.flatnonzero(np.isin(genes, top))
        k = len(s_idx)
        cand = np.flatnonzero(pool_ok & ~np.isin(genes, top))
        nn = []
        for g in s_idx:
            if not pool_ok[g]:
                nn.append(rng.choice(cand, K_NN, replace=False))   # no covariates: unmatched draw
                continue
            d = ((F[cand] - F[g]) ** 2).sum(1)
            nn.append(cand[np.argpartition(d, K_NN)[:K_NN]])
        nn = np.array(nn)

        def stats(idx: np.ndarray) -> tuple[float, float, float]:
            raw = float(dg[idx].mean())
            rot = DGrot[:, idx].mean(1)
            return raw, float((raw - rot.mean()) / rot.std()), mean_pair_corr(Z, idx)

        obs_raw, obs_z, obs_c = stats(s_idx)

        def draw_matched() -> np.ndarray:
            pick = np.empty(k, dtype=int)
            used: set[int] = set()
            for i in rng.permutation(k):
                opts = [c for c in rng.permutation(nn[i])[:10] if c not in used] or [c for c in nn[i] if c not in used]
                pick[i] = opts[0]
                used.add(pick[i])
            return pick

        nulls = {"random": [], "matched": []}
        for _ in range(N_SETS):
            nulls["random"].append(stats(rng.choice(len(genes), k, replace=False)))
        for _ in range(N_SETS):
            nulls["matched"].append(stats(draw_matched()))
        nulls = {kk: np.array(v) for kk, v in nulls.items()}
        mc = nulls["matched"][:, 2]
        tol = 0.25 * mc.std()
        extra = [r for r in nulls["matched"] if abs(r[2] - obs_c) <= tol]
        tries = 0
        while len(extra) < N_SETS and tries < 20 * N_SETS:
            r = stats(draw_matched())
            tries += 1
            if abs(r[2] - obs_c) <= tol:
                extra.append(r)
        nulls["matched_coexpr"] = np.array(extra[:N_SETS])

        bal = {"set": {"log_length": float(np.nanmean(feats[s_idx, 0])), "log_snp_density": float(np.nanmean(feats[s_idx, 1])),
                       "avg_expr": float(feats[s_idx, 2].mean())}}
        mpick = np.array([draw_matched() for _ in range(200)])
        bal["matched_sets"] = {"log_length": float(np.nanmean(feats[mpick, 0])), "log_snp_density": float(np.nanmean(feats[mpick, 1])),
                               "avg_expr": float(feats[mpick, 2].mean())}
        bal["all_genes"] = {"log_length": float(np.nanmean(feats[pool_ok, 0])), "log_snp_density": float(np.nanmean(feats[pool_ok, 1])),
                            "avg_expr": float(avg.mean())}
        res = {"n_genes": k, "obs_raw": obs_raw, "obs_spin_z": obs_z, "obs_mean_coexpr": obs_c, "balance": bal}
        for name, nl in nulls.items():
            res[name] = {"n_sets": int(len(nl)),
                         "null_raw_mean": float(nl[:, 0].mean()),
                         "p_raw": float((1 + (nl[:, 0] >= obs_raw).sum()) / (len(nl) + 1)),
                         "null_spin_z_mean": float(nl[:, 1].mean()),
                         "p_spin_z": float((1 + (nl[:, 1] >= obs_z).sum()) / (len(nl) + 1)),
                         "null_coexpr_mean": float(nl[:, 2].mean()),
                         "corr_coexpr_raw": float(np.corrcoef(nl[:, 2], nl[:, 0])[0, 1])}
            rows.append({"phenotype": ph, "null": name, "n_sets": len(nl), "obs_raw": obs_raw,
                         "null_raw_mean": res[name]["null_raw_mean"], "p_raw": res[name]["p_raw"],
                         "obs_spin_z": obs_z, "null_spin_z_mean": res[name]["null_spin_z_mean"],
                         "p_spin_z": res[name]["p_spin_z"], "obs_coexpr": obs_c,
                         "null_coexpr_mean": res[name]["null_coexpr_mean"]})
        out[ph] = res
        print(ph, "done", flush=True)

    tab = pd.DataFrame(rows)
    tab.to_csv(RES / "matched_geneset_null.csv", index=False)
    (RES / "r8_matched_geneset_null.json").write_text(json.dumps(out, indent=2))
    pd.set_option("display.width", 220)
    print(tab.round(4).to_string(index=False))
    print(json.dumps(out["alphaCz"]["balance"], indent=2))


if __name__ == "__main__":
    main()
