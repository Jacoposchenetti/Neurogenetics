"""Revision round 1 (PCI Neuro), part 4a: per-donor AHBA expression.

Re-runs abagen with exactly the parameters of the published pipeline
(Neurogenetics/config.yaml), additionally returning the per-donor regional
matrices and the per-parcel sample counts. Used for reviewer 2, comments #1c
(directly sampled parcels) and #8 (leave-one-donor-out).

Sanity check: the mean over donors must reproduce ahba_expression_glasser.csv.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REV = Path(__file__).resolve().parents[1]
CLONE = REV.parent                      # repository root
sys.path.insert(0, str(CLONE / "scripts"))
from utils import load_config  # noqa: E402


def main() -> None:
    import abagen
    cfg = load_config(CLONE / "config.yaml")["abagen"]
    ref = CLONE / "data" / "reference"
    atlas = (str(ref / "glasser_fsaverage5_lh.label.gii"), str(ref / "glasser_fsaverage5_rh.label.gii"))
    info = pd.read_csv(ref / "glasser_360_info.csv")
    expr, counts = abagen.get_expression_data(
        atlas, atlas_info=info, ibf_threshold=cfg["ibf_threshold"],
        probe_selection=cfg["probe_selection"], lr_mirror=cfg["lr_mirror"],
        missing=cfg["missing"], norm_matched=cfg["norm_matched"], donors=cfg["donors"],
        return_donors=True, return_counts=True)
    donors = list(expr.keys()) if isinstance(expr, dict) else [str(d) for d in cfg["donors"]]
    mats = list(expr.values()) if isinstance(expr, dict) else list(expr)
    genes = mats[0].columns
    regions = mats[0].index
    stack = np.stack([m.loc[regions, genes].to_numpy(dtype=np.float32) for m in mats])
    out = REV / "results"
    np.savez_compressed(out / "ahba_glasser_per_donor.npz", expr=stack,
                        donors=np.array(donors), genes=np.array(genes), regions=np.array(regions))
    counts.to_csv(out / "ahba_glasser_sample_counts.csv")

    # Left-hemisphere-only donors are NaN on the right; abagen aggregates with
    # nanmean, so that is the aggregate to compare against.
    ref_expr = pd.read_csv(CLONE / "data/derived/ahba_expression_glasser.csv", index_col=0)
    mean = pd.DataFrame(np.nanmean(stack, 0), index=regions, columns=genes)
    common = ref_expr.columns.intersection(genes)
    diff = np.abs(mean.loc[ref_expr.index, common].to_numpy() - ref_expr[common].to_numpy())
    report = {"donors": donors, "shape_per_donor": list(stack.shape[1:]),
              "n_genes_common_with_published": int(len(common)),
              "nan_cells_in_aggregate": int(np.isnan(diff).sum()),
              "max_abs_diff_vs_published": float(diff.max()),
              "regions_all_nan_per_donor": {d: int(np.isnan(stack[k]).all(1).sum()) for k, d in enumerate(donors)},
              "counts_columns": [str(c) for c in counts.columns]}
    (out / "r4_abagen_per_donor.json").write_text(json.dumps(report, indent=2))
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
