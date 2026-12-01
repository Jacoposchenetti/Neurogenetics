"""Revision round 1, part 4c: each AHBA donor alone (follow-up to r5 LODO).

Regions with any missing gene value for that donor are excluded, so the
left-only donors 12876 and 14380 are evaluated on a subset of parcels.
"""
import sys, numpy as np, pandas as pd
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
import r5_donor_robustness as R
EL = R.EL
spins, ids = EL.load_or_make_spins(10000, R.SEED)
mask = EL.masks_for(ids)["full"]
d = np.load(R.REV/"results"/"ahba_glasser_per_donor.npz", allow_pickle=True)
regions = list(d["regions"]); order = [regions.index(i) for i in ids]
stack = d["expr"][:, order, :].astype(float); genes = d["genes"]; donors = [str(x) for x in d["donors"]]
gz = pd.read_csv(R.CLONE/"data/derived/alphaCz_geneZ.csv").dropna(subset=["ZSTAT"]).drop_duplicates("symbol").set_index("symbol")["ZSTAT"]
alpha = (R.CLONE/"data/derived/alphaCz_genes_top100.txt").read_text().split()
aidx = np.flatnonzero(np.isin(genes, alpha))
info = pd.read_csv(R.CLONE/"data/reference/glasser_360_info.csv").set_index("id")
left = (info.loc[ids,"hemisphere"]=="L").to_numpy()
counts = pd.read_csv(R.REV/"results"/"ahba_glasser_sample_counts.csv", index_col=0).loc[ids]
rng = np.random.default_rng(R.SEED)
rows=[]
for k,dn in enumerate(donors):
    X = stack[k]; incl = ~np.isnan(X).any(1)
    r = R.evaluate(X, incl, mask, spins, genes, aidx, gz, rng)
    rows.append(dict(donor=dn, hemis="L+R" if incl[~left].any() else "L", n_reg=r["n_regions"], n_tgt=r["n_target"],
        baseline=r["baseline"]["mean_dg_all_genes"], base_p=r["baseline"]["p_spin"],
        top100=r["top100"]["obs_diff"], top_pspin=r["top100"]["p_spin"], top_pgs=r["top100"]["p_geneset"],
        cont_p=r["continuous"]["p_spin"]))
tab = pd.DataFrame(rows); tab.to_csv(R.REV/"results"/"single_donor.csv", index=False); print(tab.round(3).to_string(index=False))
# samples per donor in target vs rest
print(counts.sum().to_string())
print("target samples:", counts[mask].sum().to_dict())
