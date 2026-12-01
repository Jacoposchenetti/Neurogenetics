"""Revision round 1 (PCI Neuro), part 1: location confound diagnostics.

Answers reviewer 2, comments #1a, #1b, #7 and prepares the covariate files
for the MAGMA gene-property analysis (#4, run separately).

All inputs are read from the repository (derived data of the main pipeline),
never written there. Outputs go to ../results and ../magma.

  Part 1  Delta-g: per-gene target-minus-rest difference of the expression
          z-scored across regions. Its mean over genes is the location
          baseline the random-gene-set null centres on (0.043).
  Part 2  Gradients: target vs rest on expression PC1-3 (spin p), and how much
          of Delta-g the PC1-3 gene loadings explain.
  Part 3  Gene-level null for the continuous (primary) score: circular shifts
          of the gene z-statistics along genomic position within chromosome,
          which keeps the LD-induced correlation between neighbouring genes.
  Part 4  Covariate files for MAGMA --gene-covar: observed Delta-g plus
          Delta-g for N spin-rotated target sets, with mean expression and
          PC1-3 loadings as conditioning covariates.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr

HERE = Path(__file__).resolve().parent
REV = HERE.parent
CLONE = REV.parent                      # repository root
sys.path.insert(0, str(CLONE / "scripts"))
import enrichment_lib as EL  # noqa: E402

RES = REV / "results"
MAG = REV / "magma"
SEED = 20260721
N_SPIN_COVAR = 1000      # rotated target sets passed to MAGMA
N_GENE_NULL = 10000      # gene-level permutations for the continuous score
PHENOS = ["alphaCz", "alphaOcc", "peakOcc", "thetaCz", "betaCz", "deltaCz"]


def load():
    spins, ids = EL.load_or_make_spins(10000, SEED)
    mask = EL.masks_for(ids)["full"]
    expr = pd.read_csv(CLONE / "data/derived/ahba_expression_glasser.csv", index_col=0).loc[ids]
    return spins, ids, mask, expr


def zscore_cols(a: np.ndarray) -> np.ndarray:
    return (a - a.mean(0)) / a.std(0, ddof=0)


def delta_g(Z: np.ndarray, mask: np.ndarray) -> np.ndarray:
    return Z[mask].mean(0) - Z[~mask].mean(0)


def rotation_weights(spins: np.ndarray, mask: np.ndarray, n: int) -> np.ndarray:
    """W (n x regions) such that W @ Z == Delta-g of the rotated map, rotation s.

    Matches enrichment_lib.spin_pvalue: the map is permuted by spins[:, s]
    and the fixed target mask is applied.
    """
    nt, nr = mask.sum(), (~mask).sum()
    W = np.zeros((n, spins.shape[0]))
    for s in range(n):
        src = spins[:, s]
        np.add.at(W[s], src[mask], 1.0 / nt)
        np.add.at(W[s], src[~mask], -1.0 / nr)
    return W


def main() -> None:
    RES.mkdir(exist_ok=True)
    MAG.mkdir(exist_ok=True)
    spins, ids, mask, expr = load()
    genes = expr.columns.to_numpy()
    X = expr.to_numpy()
    Z = zscore_cols(X)
    out: dict = {"n_regions": int(len(ids)), "n_target": int(mask.sum()), "n_genes": int(len(genes))}

    # ---------------- Part 1: Delta-g and the location baseline ----------------
    dg = delta_g(Z, mask)
    alpha = [g for g in (CLONE / "data/derived/alphaCz_genes_top100.txt").read_text().split() if g in expr.columns]
    a_idx = np.isin(genes, alpha)
    pct = np.array([(dg < v).mean() for v in dg[a_idx]]) * 100
    region_mean_z = Z.mean(1)                    # its target-rest difference == mean(dg)
    base_spin = EL.spin_pvalue(region_mean_z, mask, spins, "greater")
    top = np.sort(dg)[::-1]
    out["part1"] = {
        "baseline_mean_dg_all_genes": float(dg.mean()),
        "alpha_top100_n_in_expr": int(a_idx.sum()),
        "alpha_mean_dg": float(dg[a_idx].mean()),
        "frac_genes_dg_pos": float((dg > 0).mean()),
        "median_dg": float(np.median(dg)),
        "dg_quantiles_5_25_50_75_95": [float(q) for q in np.quantile(dg, [.05, .25, .5, .75, .95])],
        "share_of_positive_mass_top10pct_genes": float(top[: len(top) // 10].clip(0).sum() / dg.clip(0).sum()),
        "alpha_dg_percentile_median": float(np.median(pct)),
        "alpha_dg_percentile_iqr": [float(np.percentile(pct, 25)), float(np.percentile(pct, 75))],
        "baseline_spin": base_spin,
    }
    pd.DataFrame({"symbol": genes, "delta_g": dg, "alpha_top100": a_idx}).to_csv(RES / "delta_g_glasser.csv", index=False)

    # ---------------- Part 2: gradients ----------------
    U, S, Vt = np.linalg.svd(Z - Z.mean(0), full_matrices=False)
    ve = S ** 2 / (S ** 2).sum()
    pcs = {}
    for k in range(3):
        scores = U[:, k] * S[k]
        r = EL.spin_pvalue(scores, mask, spins, "two-sided")
        pcs[f"PC{k+1}"] = {"var_explained": float(ve[k]),
                           "target_minus_rest_z_vs_spin": r["z_vs_null"],
                           "p_spin_two_sided": r["p_spin"],
                           "corr_dg_with_loading": float(np.corrcoef(dg, Vt[k])[0, 1])}
    L = np.column_stack([np.ones(len(genes)), Vt[0], Vt[1], Vt[2]])
    beta, *_ = np.linalg.lstsq(L, dg, rcond=None)
    resid = dg - L @ beta
    pcs["R2_dg_on_PC1to3_loadings"] = float(1 - resid.var() / dg.var())
    out["part2"] = pcs

    # ---------------- Part 3: gene-level null for the continuous score ----------------
    ranked = pd.read_csv(CLONE / "results/tables/alphaCz_genes_ranked.csv")
    ranked = ranked.drop_duplicates("symbol").set_index("symbol")
    out["part3"] = {}
    rng = np.random.default_rng(SEED)
    for ph in PHENOS:
        gz = pd.read_csv(CLONE / f"data/derived/{ph}_geneZ.csv").dropna(subset=["ZSTAT"]).drop_duplicates("symbol").set_index("symbol")["ZSTAT"]
        shared = [g for g in expr.columns if g in gz.index and g in ranked.index]
        E = expr[shared].to_numpy()
        R = np.apply_along_axis(rankdata, 1, E)
        Rc = R - R.mean(1, keepdims=True)
        Rn = Rc / np.sqrt((Rc ** 2).sum(1, keepdims=True))
        zr = rankdata(gz.loc[shared].to_numpy())
        zc = zr - zr.mean()
        nz = np.sqrt((zc ** 2).sum())
        w = np.where(mask, 1.0 / mask.sum(), -1.0 / (~mask).sum())
        u = w @ Rn                                   # per-gene contribution to target-rest diff
        obs = float(u @ zc / nz)
        # genomic order within chromosome for circular shifts (keeps local LD structure)
        loc = ranked.loc[shared, ["CHR", "START"]].astype({"CHR": str})
        blocks = [np.flatnonzero(loc["CHR"].to_numpy() == c) for c in loc["CHR"].unique()]
        blocks = [b[np.argsort(loc["START"].to_numpy()[b])] for b in blocks]
        null_shift = np.empty(N_GENE_NULL)
        null_perm = np.empty(N_GENE_NULL)
        for i in range(N_GENE_NULL):
            perm = np.empty(len(shared), dtype=int)
            for b in blocks:
                perm[b] = np.roll(b, rng.integers(len(b)))
            null_shift[i] = u @ zc[perm] / nz
            null_perm[i] = u @ zc[rng.permutation(len(shared))] / nz
        out["part3"][ph] = {
            "n_genes": len(shared), "obs_diff": obs,
            "p_gene_circular_shift": float((1 + (null_shift >= obs).sum()) / (N_GENE_NULL + 1)),
            "z_gene_circular_shift": float((obs - null_shift.mean()) / null_shift.std()),
            "p_gene_label_perm": float((1 + (null_perm >= obs).sum()) / (N_GENE_NULL + 1)),
            "null_shift_mean": float(null_shift.mean()), "null_shift_sd": float(null_shift.std()),
        }

    # ---------------- Part 4: MAGMA covariate files ----------------
    sym2entrez = ranked["GENE"]
    keep = np.array([g in sym2entrez.index for g in genes])
    ent = sym2entrez.loc[genes[keep]].astype(int).to_numpy()
    uniq = ~pd.Series(ent).duplicated(keep=False).to_numpy()
    sel = np.flatnonzero(keep)[uniq]
    ent = ent[uniq]
    base = pd.DataFrame({"GENE": ent, "avg_expr": X[:, sel].mean(0),
                         "pc1": Vt[0, sel], "pc2": Vt[1, sel], "pc3": Vt[2, sel]})
    obs_cov = base.assign(dg=dg[sel])
    obs_cov.to_csv(MAG / "covar_obs.txt", sep=" ", index=False, float_format="%.6g")
    W = rotation_weights(spins, mask, N_SPIN_COVAR)
    DG = (W @ Z[:, sel]).T                       # genes x rotations
    rot = pd.DataFrame(DG, columns=[f"dg_s{s+1}" for s in range(N_SPIN_COVAR)])
    pd.concat([base, rot], axis=1).to_csv(MAG / "covar_spin.txt", sep=" ", index=False, float_format="%.6g")
    out["part4"] = {"n_genes_covar": int(len(sel)), "n_rotations": N_SPIN_COVAR}

    (RES / "r1_location_diagnostics.json").write_text(json.dumps(out, indent=2))
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
