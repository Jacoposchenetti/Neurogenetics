"""Revision round 1 (PCI Neuro), part 3: left-hemisphere-only analysis.

Reviewer 2, comments #1c and #8: targets are bilateral, but AHBA right-hemisphere
sampling is sparse (two of six donors), so right-hemisphere parcels lean more on
interpolation. Here every statistic is recomputed on the 180 left-hemisphere
parcels only (41 targets), with expression re-z-scored within the left
hemisphere and spins restricted to it (the left-hemisphere rotations already
map left parcels onto left parcels).

The top-100 enrichment is linear in Delta-g (it equals the mean Delta-g of the
set), so the random-gene-set null is drawn directly from Delta-g.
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


def main() -> None:
    spins, ids = EL.load_or_make_spins(10000, SEED)
    mask = EL.masks_for(ids)["full"]
    info = pd.read_csv(CLONE / "data/reference/glasser_360_info.csv").set_index("id")
    left = (info.loc[ids, "hemisphere"] == "L").to_numpy()
    expr = pd.read_csv(CLONE / "data/derived/ahba_expression_glasser.csv", index_col=0).loc[ids]

    L = np.flatnonzero(left)
    local = -np.ones(len(ids), dtype=int)
    local[L] = np.arange(len(L))
    spins_L = local[spins[L]]
    assert (spins_L >= 0).all(), "left rotations must stay in the left hemisphere"
    mask_L = mask[L]
    X = expr.to_numpy()[L]
    Z = (X - X.mean(0)) / X.std(0, ddof=0)
    dg = Z[mask_L].mean(0) - Z[~mask_L].mean(0)
    genes = expr.columns.to_numpy()
    out = {"n_regions": int(len(L)), "n_target": int(mask_L.sum())}

    # location baseline: generic elevation of all genes in the target territory
    out["baseline"] = {"mean_dg_all_genes": float(dg.mean()),
                       "spin": EL.spin_pvalue(Z.mean(1), mask_L, spins_L, "greater")}

    # top-100 score: spin null and random-gene-set null
    alpha = [g for g in (CLONE / "data/derived/alphaCz_genes_top100.txt").read_text().split() if g in expr.columns]
    a_idx = np.flatnonzero(np.isin(genes, alpha))
    top_map = Z[:, a_idx].mean(1)
    obs = float(dg[a_idx].mean())
    rng = np.random.default_rng(SEED)
    null = np.array([dg[rng.choice(len(genes), len(a_idx), replace=False)].mean() for _ in range(N_GENESET)])
    out["top100"] = {"obs_diff": obs,
                     "spin": EL.spin_pvalue(top_map, mask_L, spins_L, "greater"),
                     "geneset_null_mean": float(null.mean()),
                     "p_geneset": float((1 + (null >= obs).sum()) / (N_GENESET + 1))}

    # continuous score: spin null
    gz = pd.read_csv(CLONE / "data/derived/alphaCz_geneZ.csv").dropna(subset=["ZSTAT"]).drop_duplicates("symbol").set_index("symbol")["ZSTAT"]
    shared = [g for g in expr.columns if g in gz.index]
    E = np.apply_along_axis(rankdata, 1, expr[shared].to_numpy()[L])
    zz = rankdata(gz.loc[shared].to_numpy())
    Ec, zc = E - E.mean(1, keepdims=True), zz - zz.mean()
    cont = (Ec @ zc) / np.sqrt((Ec ** 2).sum(1) * (zc ** 2).sum())
    out["continuous"] = {"spin": EL.spin_pvalue(cont, mask_L, spins_L, "greater")}

    (REV / "results" / "r3_left_hemisphere.json").write_text(json.dumps(out, indent=2))
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
