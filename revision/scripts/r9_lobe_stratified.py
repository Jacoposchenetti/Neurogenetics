"""Revision round 1 (PCI Neuro), batch 2, part 9: lobe-stratified contrast
(reviewer 2, comment #1d).

Targets are compared with non-targets of the same lobe only, so that the
anterior-posterior and lobar gradients cannot drive the contrast.

Lobes: each Glasser parcel is assigned the Desikan-Killiany region holding
most of its fsaverage5 vertices (abagen's DK surface atlas), and DK regions are
grouped into frontal, parietal, temporal, occipital, cingulate and insula.
Stratified statistic = sum over lobes holding targets of
n_targets(lobe) * [mean(target in lobe) - mean(non-target in lobe)],
divided by the total number of targets. It is linear in the map, so for gene
expression it equals the mean over genes of a per-gene stratified Delta-g.

Spin null: the map is rotated and the fixed stratified weights are applied
(same convention as enrichment_lib.spin_pvalue). Gene-set null: random sets
(10,000) on the stratified Delta-g. MAGMA gene-property (model A) with the
stratified Delta-g and 1000 rotated versions.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import nibabel as nib
import numpy as np
import pandas as pd
from scipy.stats import rankdata

HERE = Path(__file__).resolve().parent
REV = HERE.parent
CLONE = REV.parent                      # repository root
ORIG = CLONE                            # MAGMA inputs come from the Tier-2 pipeline
MAGMA = Path(os.environ.get("MAGMA_BIN", ORIG / "data/reference/magma.exe"))
sys.path.insert(0, str(CLONE / "scripts"))
import enrichment_lib as EL  # noqa: E402

RES, MAG = REV / "results", REV / "magma"
SEED = 20260721
N_GENESET = 10000
N_ROT_MAGMA = 1000
PHENOS = ["alphaCz", "alphaOcc", "peakOcc", "thetaCz", "betaCz", "deltaCz"]
LOBE = {
    "frontal": ["superiorfrontal", "rostralmiddlefrontal", "caudalmiddlefrontal", "parsopercularis",
                "parstriangularis", "parsorbitalis", "lateralorbitofrontal", "medialorbitofrontal",
                "precentral", "paracentral", "frontalpole"],
    "parietal": ["superiorparietal", "inferiorparietal", "supramarginal", "postcentral", "precuneus"],
    "temporal": ["superiortemporal", "middletemporal", "inferiortemporal", "bankssts", "fusiform",
                 "transversetemporal", "entorhinal", "temporalpole", "parahippocampal"],
    "occipital": ["lateraloccipital", "lingual", "cuneus", "pericalcarine"],
    "cingulate": ["rostralanteriorcingulate", "caudalanteriorcingulate", "posteriorcingulate", "isthmuscingulate"],
    "insula": ["insula"],
}


def glasser_lobes(ids: np.ndarray) -> pd.Series:
    import abagen
    dk = abagen.fetch_desikan_killiany(surface=True)
    dk_info = pd.read_csv(dk["info"]).set_index("id")["label"]
    dk2lobe = {r: lobe for lobe, regs in LOBE.items() for r in regs}
    ref = CLONE / "data/reference"
    out = {}
    for h, gfile, dfile in [("lh", ref / "glasser_fsaverage5_lh.label.gii", dk["image"][0]),
                            ("rh", ref / "glasser_fsaverage5_rh.label.gii", dk["image"][1])]:
        g = np.asarray(nib.load(gfile).agg_data()).astype(int)
        d = np.asarray(nib.load(dfile).agg_data()).astype(int)
        for pid in np.unique(g[g != 0]):
            labs = d[(g == pid) & (d != 0)]
            if len(labs) == 0:
                out[int(pid)] = "unassigned"
                continue
            top = np.bincount(labs).argmax()
            out[int(pid)] = dk2lobe.get(dk_info.loc[top], "other")
    return pd.Series(out).loc[ids]


def strat_weights(mask: np.ndarray, lobe: np.ndarray) -> tuple[np.ndarray, dict]:
    w = np.zeros(len(mask))
    n_tot = 0
    info = {}
    for l in np.unique(lobe):
        t, r = mask & (lobe == l), ~mask & (lobe == l)
        info[l] = {"targets": int(t.sum()), "non_targets": int(r.sum())}
        if t.sum() == 0 or r.sum() == 0:
            continue
        w[t] += 1.0 / t.sum() * t.sum()
        w[r] -= 1.0 / r.sum() * t.sum()
        n_tot += t.sum()
    return w / n_tot, info


def rot_matrix(spins: np.ndarray, w: np.ndarray, n: int) -> np.ndarray:
    W = np.zeros((n, spins.shape[0]))
    for s in range(n):
        np.add.at(W[s], spins[:, s], w)
    return W


def spin_p(score, w, Wrot):
    obs = float(w @ score)
    null = Wrot @ score
    return {"stat": obs, "z_vs_spin": float((obs - null.mean()) / null.std()),
            "p_spin": float((1 + (null >= obs).sum()) / (len(null) + 1))}


def main() -> None:
    spins, ids = EL.load_or_make_spins(10000, SEED)
    mask = EL.masks_for(ids)["full"]
    lobe = glasser_lobes(ids)
    lobe_arr = lobe.to_numpy()
    w, info = strat_weights(mask, lobe_arr)
    Wrot = rot_matrix(spins, w, spins.shape[1])

    expr = pd.read_csv(CLONE / "data/derived/ahba_expression_glasser.csv", index_col=0).loc[ids]
    genes = expr.columns.to_numpy()
    X = expr.to_numpy()
    Z = (X - X.mean(0)) / X.std(0, ddof=0)
    dgs = w @ Z
    out = {"lobe_counts": info, "n_target_used": int((mask & (w != 0)).sum())}
    out["baseline"] = {"mean_strat_dg_all_genes": float(dgs.mean()), **spin_p(Z.mean(1), w, Wrot)}

    rng = np.random.default_rng(SEED)
    rows = []
    for ph in PHENOS:
        top = [g for g in (CLONE / f"data/derived/{ph}_genes_top100.txt").read_text().split() if g in expr.columns]
        idx = np.flatnonzero(np.isin(genes, top))
        obs = float(dgs[idx].mean())
        null = np.array([dgs[rng.choice(len(genes), len(idx), replace=False)].mean() for _ in range(N_GENESET)])
        topmap = Z[:, idx].mean(1)
        cont = np.asarray(EL.continuous_score(expr, pd.read_csv(CLONE / f"data/derived/{ph}_geneZ.csv"), "spearman"))
        ts, cs = spin_p(topmap, w, Wrot), spin_p(cont, w, Wrot)
        rows.append({"phenotype": ph, "top100_strat_diff": obs, "top100_p_spin": ts["p_spin"],
                     "top100_p_geneset": float((1 + (null >= obs).sum()) / (N_GENESET + 1)),
                     "geneset_null_mean": float(null.mean()),
                     "continuous_strat_diff": cs["stat"], "continuous_p_spin": cs["p_spin"]})
    # per-lobe raw contrasts for the alphaCz maps (descriptive)
    top = [g for g in (CLONE / "data/derived/alphaCz_genes_top100.txt").read_text().split() if g in expr.columns]
    tm = Z[:, np.isin(genes, top)].mean(1)
    out["per_lobe_alphaCz_top100_diff"] = {
        l: float(tm[mask & (lobe_arr == l)].mean() - tm[~mask & (lobe_arr == l)].mean())
        for l in np.unique(lobe_arr) if info[l]["targets"] and info[l]["non_targets"]}
    out["per_lobe_baseline_diff"] = {
        l: float(Z.mean(1)[mask & (lobe_arr == l)].mean() - Z.mean(1)[~mask & (lobe_arr == l)].mean())
        for l in np.unique(lobe_arr) if info[l]["targets"] and info[l]["non_targets"]}

    # MAGMA gene-property with the stratified Delta-g (model A), obs + 1000 rotations
    ranked = pd.read_csv(CLONE / "results/tables/alphaCz_genes_ranked.csv").drop_duplicates("symbol").set_index("symbol")
    keep = np.isin(genes, ranked.index)
    ent = ranked.loc[genes[keep], "GENE"].astype(int).to_numpy()
    uniq = ~pd.Series(ent).duplicated(keep=False).to_numpy()
    sel, ent = np.flatnonzero(keep)[uniq], ent[uniq]
    rot = (Wrot[:N_ROT_MAGMA] @ Z[:, sel]).T
    cov = pd.concat([pd.DataFrame({"GENE": ent, "avg_expr": X[:, sel].mean(0), "dgs": dgs[sel]}),
                     pd.DataFrame(rot, columns=[f"dgs_s{s+1}" for s in range(N_ROT_MAGMA)])], axis=1)
    cov.to_csv(MAG / "covar_strat.txt", sep=" ", index=False, float_format="%.6g")
    for r in rows:
        ph = r["phenotype"]
        raw = ORIG / f"results/tables/magma/{ph}.genes.raw"
        o = MAG / f"strat_{ph}"
        subprocess.run([str(MAGMA), "--gene-results", str(raw), "--gene-covar", str(MAG / "covar_strat.txt"),
                        "--model", "condition-hide=avg_expr", "direction=pos", "--out", str(o)],
                       check=True, capture_output=True)
        g = pd.read_csv(f"{o}.gsa.out.txt", sep=r"\s+", comment="#").set_index("VARIABLE")
        t = g["BETA"] / g["SE"]
        t_obs, t_rot = float(t["dgs"]), t[t.index.str.startswith("dgs_s")].to_numpy()
        r.update({"magma_t": t_obs, "magma_p_param": float(g.loc["dgs", "P"]),
                  "magma_p_spin": float((1 + (t_rot >= t_obs).sum()) / (len(t_rot) + 1))})
        print(ph, "magma done", flush=True)

    tab = pd.DataFrame(rows)
    tab.to_csv(RES / "lobe_stratified.csv", index=False)
    out["per_phenotype"] = rows
    out["lobe_of_parcel"] = {int(i): l for i, l in lobe.items()}
    (RES / "r9_lobe_stratified.json").write_text(json.dumps(out, indent=2))
    print(json.dumps({k: v for k, v in out.items() if k not in ("per_phenotype", "lobe_of_parcel")}, indent=2))
    pd.set_option("display.width", 220)
    print(tab.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
