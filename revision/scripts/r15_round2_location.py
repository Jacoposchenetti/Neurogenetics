"""Revision round 2 (PCI Neuro), points 1 and 2 of the anonymous reviewer.

Point 1. PC1-3 explain 78% of the variance of Delta-g across genes, but does the
OFFSET (mean Delta-g over genes, 0.0435) come from the gradients? Expression is
reconstructed from its first k principal components (rank-k approximation of
the region x gene matrix z-scored across regions), Delta-g recomputed from the
reconstruction, and its mean over genes compared with the observed 0.0435.
Because the mean over genes of Delta-g is the target-minus-rest difference of
the region-mean map, the per-component contributions add up exactly.

Point 2. The location baseline per AHBA donor, left hemisphere only (the
hemisphere sampled in all five donors): 180 parcels, 41 targets, expression
z-scored within the hemisphere for each donor separately, left-hemisphere
rotations. Genes are z-scored over the parcels where that donor has a value,
so no parcel is dropped.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REV = HERE.parent
CLONE = REV.parent                      # repository root
sys.path.insert(0, str(CLONE / "scripts"))
import enrichment_lib as EL  # noqa: E402

RES = REV / "results"
SEED = 20260721


def spin_p(score, mask, spins):
    obs = np.nanmean(score[mask])
    null = np.nanmean(score[spins][mask], axis=0)
    return float(obs - np.nanmean(score[~mask])), float((1 + (null >= obs).sum()) / (len(null) + 1))


def main() -> None:
    spins, ids = EL.load_or_make_spins(10000, SEED)
    mask = EL.masks_for(ids)["full"]
    expr = pd.read_csv(CLONE / "data/derived/ahba_expression_glasser.csv", index_col=0).loc[ids]
    X = expr.to_numpy()
    Z = (X - X.mean(0)) / X.std(0, ddof=0)
    w = np.where(mask, 1.0 / mask.sum(), -1.0 / (~mask).sum())
    dg = w @ Z
    out = {"observed_mean_dg": float(dg.mean())}

    # ---- point 1: offset carried by the leading components ----
    U, S, Vt = np.linalg.svd(Z, full_matrices=False)     # columns of Z already centred
    comp = (w @ U) * S                                     # target-rest difference of each PC's scores
    contrib = comp * Vt.mean(1)                            # contribution of each PC to mean Delta-g
    rows = []
    for k in (1, 2, 3, 5, 10, 20, 50):
        recon = float(contrib[:k].sum())
        rows.append({"components": k, "mean_dg_reconstructed": recon,
                     "share_of_observed": recon / dg.mean(),
                     "variance_explained_expression": float((S[:k] ** 2).sum() / (S ** 2).sum())})
    out["reconstruction"] = rows
    out["per_pc_contribution_1to5"] = [float(c) for c in contrib[:5]]
    out["check_sum_all_components"] = float(contrib.sum())
    # same via the gene-loading regression used in round 1 (intercept removed)
    L = Vt[:3].T
    beta = np.linalg.lstsq(np.column_stack([np.ones(len(dg)), L]), dg, rcond=None)[0]
    out["regression_on_loadings"] = {"intercept": float(beta[0]),
                                     "mean_of_fitted_without_intercept": float((L @ beta[1:]).mean())}

    # ---- point 2: per-donor baseline, left hemisphere ----
    info = pd.read_csv(CLONE / "data/reference/glasser_360_info.csv").set_index("id")
    left = (info.loc[ids, "hemisphere"] == "L").to_numpy()
    Lidx = np.flatnonzero(left)
    local = -np.ones(len(ids), dtype=int)
    local[Lidx] = np.arange(len(Lidx))
    spins_L = local[spins[Lidx]]
    assert (spins_L >= 0).all()
    mL = mask[Lidx]
    d = np.load(RES / "ahba_glasser_per_donor.npz", allow_pickle=True)
    regions = list(d["regions"])
    order = [regions.index(i) for i in ids]
    stack = d["expr"][:, order, :].astype(float)[:, Lidx, :]
    counts = pd.read_csv(RES / "ahba_glasser_sample_counts.csv", index_col=0).loc[ids].iloc[Lidx]
    donors = [str(x) for x in d["donors"]]

    def baseline(Xd):
        ok = np.isfinite(Xd)
        mu = np.nanmean(Xd, 0)
        sd = np.nanstd(Xd, 0)
        keep = (ok.sum(0) >= 10) & (sd > 0)
        Zd = (Xd[:, keep] - mu[keep]) / sd[keep]
        t = np.nanmean(Zd[mL], 0)
        r = np.nanmean(Zd[~mL], 0)
        g = np.isfinite(t) & np.isfinite(r)
        diff, p = spin_p(np.nanmean(Zd, 1), mL, spins_L)
        return {"genes_used": int(keep.sum()), "mean_dg": float((t - r)[g].mean()),
                "region_map_diff": diff, "p_spin": p,
                "parcels_with_values": int(np.isfinite(Xd).any(1).sum())}

    per = []
    for k, dn in enumerate(donors):
        r = baseline(stack[k])
        r.update({"donor": dn, "samples_left": int(counts[dn].sum()),
                  "samples_left_targets": int(counts[dn].to_numpy()[mL].sum())})
        per.append(r)
    allL = baseline(np.nanmean(stack, 0))
    allL.update({"donor": "all five (mean)", "samples_left": int(counts.to_numpy().sum()),
                 "samples_left_targets": int(counts.to_numpy()[mL].sum())})
    per.append(allL)
    out["left_hemisphere_per_donor"] = per

    tab1 = pd.DataFrame(rows)
    tab2 = pd.DataFrame(per)[["donor", "samples_left", "samples_left_targets", "parcels_with_values",
                              "genes_used", "mean_dg", "p_spin"]]
    tab1.to_csv(RES / "round2_dg_reconstruction.csv", index=False)
    tab2.to_csv(RES / "round2_left_baseline_per_donor.csv", index=False)
    (RES / "r15_round2_location.json").write_text(json.dumps(out, indent=2))
    pd.set_option("display.width", 200)
    print(json.dumps({k: v for k, v in out.items() if k not in ("reconstruction", "left_hemisphere_per_donor")}, indent=2))
    print(tab1.round(4).to_string(index=False))
    print(tab2.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
