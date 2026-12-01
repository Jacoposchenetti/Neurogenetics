"""Revision round 1 (PCI Neuro), batch 2, part 11: minimum detectable effect
and simulated positive controls (reviewer 2, comment #6).

A  Top-100 gene-set analysis. Planted sets of the same size as the alphaCz
   top-100 (84 genes in the matrix) in which a fraction f of genes is drawn
   from the genes most enriched in the target territory (top decile of
   Delta-g) and the rest at random. Power at alpha = 0.05 (one-sided) of:
     p_spin      the published spin test on the set's map (1000 rotations)
     p_geneset   the published random-gene-set null (10,000 sets)
     p_spin_z    spin-standardised set statistic vs random sets (r8)
   Effect size reported as the set's mean Delta-g in excess of the location
   baseline (mean Delta-g over all genes), the quantity the gene-set null tests.

B  Continuous score / gene-property analysis. Synthetic gene z: the real alphaCz
   z-statistics circularly shifted within chromosome (keeps their distribution
   and local LD structure, removes any real association) plus b * standardised
   Delta-g, with b set so that corr(z_sim, Delta-g) = rho. Power of:
     cont_spin   published continuous score (Spearman), spin null (10,000)
     cont_gene   continuous score, gene-level circular-shift null (1000)
     geneprop    OLS of z on Delta-g conditioned on MAGMA internal covariates
                 and mean expression, circular-shift null (1000)
   Observed rho for alphaCz is reported for comparison.

C  The real MAGMA gene-property test (model A, GLS with LD) on the synthetic z
   for a subset of rho values (parametric p), to calibrate B against MAGMA.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata

HERE = Path(__file__).resolve().parent
REV = HERE.parent
CLONE = REV.parent                      # repository root
ORIG = CLONE                            # MAGMA inputs come from the Tier-2 pipeline
MAGMA = Path(os.environ.get("MAGMA_BIN", ORIG / "data/reference/magma.exe"))
sys.path.insert(0, str(CLONE / "scripts"))
sys.path.insert(0, str(HERE))
import enrichment_lib as EL  # noqa: E402
from r1_location_diagnostics import rotation_weights  # noqa: E402
from r7_decompose_continuous import read_raw_meta, circ_blocks, resid  # noqa: E402

RES, MAG = REV / "results", REV / "magma"
SEED = 20260721
FRACS = [0.0, 0.05, 0.1, 0.15, 0.2, 0.3, 0.5]
RHOS = [0.0, 0.01, 0.02, 0.03, 0.04, 0.05, 0.075, 0.1]
RHOS_MAGMA = [0.0, 0.02, 0.04, 0.06]
N_REP_A, N_REP_B, N_REP_C = 500, 300, 40
N_ROT_A, N_NULL_GENE = 1000, 1000


def shift_perms(blocks, n, rng, size):
    P = np.empty((n, size), dtype=np.int32)
    for i in range(n):
        for b in blocks:
            P[i, b] = np.roll(b, rng.integers(len(b)))
    return P


def part_a(Z, dg, mask, spins, rng) -> pd.DataFrame:
    k = 84
    W = rotation_weights(spins, mask, N_ROT_A)
    DGrot = (W @ Z).astype(np.float32)
    base = dg.mean()
    hi = np.flatnonzero(dg >= np.quantile(dg, 0.9))
    def stats(idx):
        raw = dg[idx].mean()
        rot = DGrot[:, idx].mean(1)
        return raw, (raw - rot.mean()) / rot.std(), (1 + (rot >= raw).sum()) / (len(rot) + 1)
    rnd = np.array([stats(rng.choice(len(dg), k, replace=False))[:2] for _ in range(10000)])
    rows = []
    for f in FRACS:
        m = int(round(f * k))
        res = []
        for _ in range(N_REP_A):
            a = rng.choice(hi, m, replace=False)
            rest = rng.choice(np.setdiff1d(np.arange(len(dg)), a), k - m, replace=False)
            raw, zs, ps = stats(np.concatenate([a, rest]))
            res.append((raw - base, ps, (1 + (rnd[:, 0] >= raw).sum()) / (len(rnd) + 1),
                        (1 + (rnd[:, 1] >= zs).sum()) / (len(rnd) + 1)))
        res = np.array(res)
        rows.append({"frac_target_enriched": f, "n_planted": m, "mean_excess_dg": res[:, 0].mean(),
                     "power_p_spin": (res[:, 1] < .05).mean(), "power_p_geneset": (res[:, 2] < .05).mean(),
                     "power_p_spin_z": (res[:, 3] < .05).mean()})
        print("A", f, flush=True)
    return pd.DataFrame(rows), {"location_baseline": float(base), "top_decile_dg_threshold": float(np.quantile(dg, 0.9)),
                                "top_decile_mean_dg": float(dg[hi].mean()),
                                "random_set_sd_raw": float(rnd[:, 0].std())}


def main() -> None:
    spins, ids = EL.load_or_make_spins(10000, SEED)
    mask = EL.masks_for(ids)["full"]
    expr = pd.read_csv(CLONE / "data/derived/ahba_expression_glasser.csv", index_col=0).loc[ids]
    rng = np.random.default_rng(SEED)
    Xall = expr.to_numpy()
    Zall = (Xall - Xall.mean(0)) / Xall.std(0, ddof=0)
    dg_all = Zall[mask].mean(0) - Zall[~mask].mean(0)
    out = {}
    tab_a, info_a = part_a(Zall, dg_all, mask, spins, rng)
    obs_top = [g for g in (CLONE / "data/derived/alphaCz_genes_top100.txt").read_text().split() if g in expr.columns]
    info_a["observed_alphaCz_excess_dg"] = float(dg_all[np.isin(expr.columns, obs_top)].mean() - dg_all.mean())
    out["A"] = {"info": info_a, "table": tab_a.to_dict("records")}

    # ---- B: genes with z, Entrez in genes.raw (as r7) ----
    ranked = pd.read_csv(CLONE / "results/tables/alphaCz_genes_ranked.csv").drop_duplicates("symbol").set_index("symbol")
    raw = read_raw_meta(ORIG / "results/tables/magma/alphaCz.genes.raw")
    sym = [g for g in expr.columns if g in ranked.index]
    ent = ranked.loc[sym, "GENE"].astype(int)
    ok = ~ent.duplicated(keep=False) & ent.isin(raw.index)
    sym, ent = list(ent[ok].index), ent[ok].to_numpy()
    meta = raw.loc[ent]
    X = expr[sym].to_numpy()
    R = np.apply_along_axis(rankdata, 1, X)
    Rc = R - R.mean(1, keepdims=True)
    Rn = Rc / np.sqrt((Rc ** 2).sum(1, keepdims=True))
    w = np.where(mask, 1.0 / mask.sum(), -1.0 / (~mask).sum())
    u = w @ Rn
    Zx = (X - X.mean(0)) / X.std(0, ddof=0)
    dg = w @ Zx
    s = (dg - dg.mean()) / dg.std()
    z = meta["Z"].to_numpy()
    nsnp, npar = meta["NSNPS"].to_numpy(float), meta["NPARAM"].to_numpy(float)
    C = np.column_stack([nsnp, np.log(nsnp), npar / nsnp, np.log(npar / nsnp), meta["N"], np.log(meta["N"]),
                         1 / meta["MAC"], np.log(1 / meta["MAC"]), X.mean(0)])
    dg_r = resid(dg, C)
    dg_r = (dg_r - dg_r.mean()) / dg_r.std()
    blocks = circ_blocks(meta["CHR"].to_numpy(), meta["START"].to_numpy())
    P = shift_perms(blocks, N_NULL_GENE, rng, len(z))
    tmask = mask

    def tests(zs):
        zr = rankdata(zs)
        zc = zr - zr.mean()
        zc /= np.sqrt((zc ** 2).sum())
        cont = Rn @ zc
        obs = cont[tmask].mean() - cont[~tmask].mean()
        null_spin = cont[spins][tmask].mean(0)
        p_spin = (1 + (null_spin >= cont[tmask].mean()).sum()) / (spins.shape[1] + 1)
        p_gene = (1 + ((zc[P] @ u) >= obs).sum()) / (N_NULL_GENE + 1)
        y = resid(zs, C)
        y = (y - y.mean()) / y.std()
        r = dg_r @ y / len(y)
        p_gp = (1 + ((y[P] @ dg_r / len(y)) >= r).sum()) / (N_NULL_GENE + 1)
        return p_spin, p_gene, p_gp

    out["B_observed_rho_alphaCz"] = float(np.corrcoef(z, dg)[0, 1])
    rows_b = []
    for rho in RHOS:
        res = []
        for _ in range(N_REP_B):
            zb = z[shift_perms(blocks, 1, rng, len(z))[0]]
            zb_s = (zb - zb.mean()) / zb.std()
            # z_sim = zb + b*s with corr(z_sim, s) = rho (approx; zb ~ independent of s)
            b = rho / np.sqrt(max(1 - rho ** 2, 1e-9))
            zs = zb.mean() + zb.std() * (zb_s + b * s)
            res.append(tests(zs))
        res = np.array(res)
        rows_b.append({"rho": rho, "power_cont_spin": (res[:, 0] < .05).mean(),
                       "power_cont_gene": (res[:, 1] < .05).mean(), "power_geneprop_ols": (res[:, 2] < .05).mean()})
        print("B", rho, flush=True)
    tab_b = pd.DataFrame(rows_b)
    out["B"] = tab_b.to_dict("records")

    # ---- C: real MAGMA on synthetic z ----
    lines = [l for l in open(ORIG / "results/tables/magma/alphaCz.genes.raw") if not l.startswith("#")]
    header = [l for l in open(ORIG / "results/tables/magma/alphaCz.genes.raw") if l.startswith("#")]
    raw_ent = np.array([int(l.split()[0]) for l in lines])
    pos = pd.Series(np.arange(len(raw_ent)), index=raw_ent)
    raw_meta = read_raw_meta(ORIG / "results/tables/magma/alphaCz.genes.raw")
    blocks_all = circ_blocks(raw_meta["CHR"].to_numpy(), raw_meta["START"].to_numpy())
    z_all = raw_meta["Z"].to_numpy()
    cov = MAG / "covar_A.txt"
    s_map = pd.Series(s, index=ent)
    rows_c = []
    with tempfile.TemporaryDirectory() as td:
        jobs = []
        for rho in RHOS_MAGMA:
            b = rho / np.sqrt(1 - rho ** 2)
            for rep in range(N_REP_C):
                zb = z_all[shift_perms(blocks_all, 1, rng, len(z_all))[0]]
                zsd = zb[pos.loc[ent].to_numpy()].std()
                zs = zb.copy()
                zs[pos.loc[ent].to_numpy()] += b * zsd * s_map.loc[ent].to_numpy()
                fn = Path(td) / f"sim_{rho}_{rep}.genes.raw"
                with open(fn, "w") as fh:
                    fh.writelines(header)
                    for l, zv in zip(lines, zs):
                        f = l.split()
                        f[8] = f"{zv:.6g}"
                        fh.write(" ".join(f) + "\n")
                jobs.append((rho, rep, fn))
        for i in range(0, len(jobs), 6):
            procs = [(rho, rep, fn, subprocess.Popen(
                [str(MAGMA), "--gene-results", str(fn), "--gene-covar", str(cov), "--model",
                 "condition-hide=avg_expr", "direction=pos", "--out", str(fn.with_suffix(""))],
                stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)) for rho, rep, fn in jobs[i:i + 6]]
            for rho, rep, fn, p in procs:
                p.wait()
                g = pd.read_csv(f"{fn.with_suffix('')}.gsa.out.txt", sep=r"\s+", comment="#").set_index("VARIABLE")
                rows_c.append({"rho": rho, "rep": rep, "p": float(g.loc["dg", "P"])})
            print("C", i, flush=True)
    c = pd.DataFrame(rows_c)
    tab_c = c.groupby("rho")["p"].agg(power=lambda p: (p < .05).mean(), n="size").reset_index()
    out["C"] = tab_c.to_dict("records")

    tab_a.to_csv(RES / "power_geneset.csv", index=False)
    tab_b.to_csv(RES / "power_continuous.csv", index=False)
    tab_c.to_csv(RES / "power_magma.csv", index=False)
    (RES / "r11_power_simulation.json").write_text(json.dumps(out, indent=2, default=float))
    print(json.dumps(info_a, indent=2))
    print(tab_a.round(3).to_string(index=False))
    print("observed rho", out["B_observed_rho_alphaCz"])
    print(tab_b.round(3).to_string(index=False))
    print(tab_c.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
