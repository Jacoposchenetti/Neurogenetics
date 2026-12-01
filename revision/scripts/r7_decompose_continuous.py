"""Revision round 1 (PCI Neuro), batch 2, part 7: why the continuous score is
nominal under the simple gene-level null (p 0.034, r1 part 3) but null under
the MAGMA gene-property test (p 0.22, r2).

The two tests differ in four ways. Each is switched on one at a time:

  measure     u (per-gene contribution to the published Spearman continuous
              score: region-wise gene ranks) versus Delta-g (expression
              z-scored across regions)
  z scale     rank(z) (published) versus raw z
  covariates  none / MAGMA internal (gene size, density, sample size, inverse
              MAC, logs) / internal + mean expression
  null        circular genomic shift (OLS) versus MAGMA GLS with gene-gene LD

Python part: circular-shift null (10,000) for each measure x z-scale x
covariate combination, OLS-residualising z on the covariates.
MAGMA part: the same measures as gene covariates, correct=none / internal /
internal + avg_expr. alphaCz only (the one nominal phenotype).
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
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
import enrichment_lib as EL  # noqa: E402

RES, MAG = REV / "results", REV / "magma"
SEED = 20260721
N_NULL = 10000
PH = "alphaCz"


def read_raw_meta(path: Path) -> pd.DataFrame:
    rows = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split()
            rows.append((int(f[0]), f[1], int(f[2]), int(f[3]), int(f[4]), int(f[5]),
                         float(f[6]), float(f[7]), float(f[8])))
    return pd.DataFrame(rows, columns=["GENE", "CHR", "START", "STOP", "NSNPS", "NPARAM", "N", "MAC", "Z"]).set_index("GENE")


def circ_blocks(chr_: np.ndarray, start: np.ndarray) -> list[np.ndarray]:
    out = []
    for c in pd.unique(chr_):
        b = np.flatnonzero(chr_ == c)
        out.append(b[np.argsort(start[b])])
    return out


def shift_null(x: np.ndarray, y: np.ndarray, blocks, rng) -> tuple[float, float]:
    """Correlation of x and y; null by circular shifts of y within chromosome."""
    x = (x - x.mean()) / x.std()
    y = (y - y.mean()) / y.std()
    obs = float(x @ y / len(x))
    null = np.empty(N_NULL)
    perm = np.empty(len(y), dtype=int)
    for i in range(N_NULL):
        for b in blocks:
            perm[b] = np.roll(b, rng.integers(len(b)))
        null[i] = x @ y[perm] / len(x)
    return obs, float((1 + (null >= obs).sum()) / (N_NULL + 1))


def resid(y: np.ndarray, C: np.ndarray | None) -> np.ndarray:
    if C is None:
        return y
    A = np.column_stack([np.ones(len(y)), C])
    return y - A @ np.linalg.lstsq(A, y, rcond=None)[0]


def main() -> None:
    spins, ids = EL.load_or_make_spins(10000, SEED)
    mask = EL.masks_for(ids)["full"]
    expr = pd.read_csv(CLONE / "data/derived/ahba_expression_glasser.csv", index_col=0).loc[ids]
    ranked = pd.read_csv(CLONE / "results/tables/alphaCz_genes_ranked.csv").drop_duplicates("symbol").set_index("symbol")
    raw = read_raw_meta(ORIG / f"results/tables/magma/{PH}.genes.raw")

    # genes: in expression, with gene z, unique Entrez id present in genes.raw
    sym = [g for g in expr.columns if g in ranked.index]
    ent = ranked.loc[sym, "GENE"].astype(int)
    ok = ~ent.duplicated(keep=False) & ent.isin(raw.index)
    sym = list(ent[ok].index)
    ent = ent[ok].to_numpy()
    meta = raw.loc[ent]

    X = expr[sym].to_numpy()
    w = np.where(mask, 1.0 / mask.sum(), -1.0 / (~mask).sum())
    R = np.apply_along_axis(rankdata, 1, X)
    Rc = R - R.mean(1, keepdims=True)
    u = w @ (Rc / np.sqrt((Rc ** 2).sum(1, keepdims=True)))
    Zx = (X - X.mean(0)) / X.std(0, ddof=0)
    dg = w @ Zx
    avg = X.mean(0)
    z = meta["Z"].to_numpy()
    nsnp, npar = meta["NSNPS"].to_numpy(float), meta["NPARAM"].to_numpy(float)
    dens = npar / nsnp
    internal = np.column_stack([nsnp, np.log(nsnp), dens, np.log(dens), meta["N"], np.log(meta["N"]),
                                1 / meta["MAC"], np.log(1 / meta["MAC"])])
    blocks = circ_blocks(meta["CHR"].to_numpy(), meta["START"].to_numpy())

    rng = np.random.default_rng(SEED)
    rows = []
    for mname, m in [("u (published measure)", u), ("delta_g", dg)]:
        for zname, zz in [("rank(z)", rankdata(z)), ("z", z)]:
            for cname, C in [("none", None), ("internal", internal),
                             ("internal + avg_expr", np.column_stack([internal, avg]))]:
                r, p = shift_null(resid(m, C), resid(zz, C), blocks, rng)
                rows.append({"engine": "OLS + circular shift", "measure": mname, "z": zname,
                             "covariates": cname, "n_genes": len(z), "stat_r": r, "p": p})

    # MAGMA GLS with the same measures
    cov = pd.DataFrame({"GENE": ent, "avg_expr": avg, "u": u, "dg": dg})
    cov.to_csv(MAG / "covar_decomp.txt", sep=" ", index=False, float_format="%.6g")
    rawf = ORIG / f"results/tables/magma/{PH}.genes.raw"
    # MAGMA fits one single-variable model per covariate column, so u and dg are
    # each tested marginally; avg_expr is only ever used as a hidden condition.
    cov[["GENE", "u", "dg"]].to_csv(MAG / "covar_decomp_noavg.txt", sep=" ", index=False, float_format="%.6g")
    for cname, cfile, model in [("none", "covar_decomp_noavg.txt", ["correct=none"]),
                                ("internal", "covar_decomp_noavg.txt", []),
                                ("internal + avg_expr", "covar_decomp.txt", ["condition-hide=avg_expr"])]:
        out = MAG / f"decomp_{cname.replace(' + ', '_').replace(' ', '')}"
        args = [str(MAGMA), "--gene-results", str(rawf), "--gene-covar", str(MAG / cfile),
                "--model", *model, "direction=pos", "--out", str(out)]
        subprocess.run(args, check=True, capture_output=True)
        g = pd.read_csv(f"{out}.gsa.out.txt", sep=r"\s+", comment="#").set_index("VARIABLE")
        for var in ("u", "dg"):
            rows.append({"engine": "MAGMA GLS", "measure": "u (published measure)" if var == "u" else "delta_g",
                         "z": "z (probit, truncated)", "covariates": cname, "n_genes": int(g.loc[var, "NGENES"]),
                         "stat_r": float(g.loc[var, "BETA_STD"]), "p": float(g.loc[var, "P"])})

    tab = pd.DataFrame(rows)
    tab.to_csv(RES / "decompose_continuous.csv", index=False)
    extra = {"corr_u_dg": float(np.corrcoef(u, dg)[0, 1]),
             "corr_u_avg_expr": float(np.corrcoef(u, avg)[0, 1]),
             "corr_dg_avg_expr": float(np.corrcoef(dg, avg)[0, 1]),
             "corr_z_avg_expr": float(np.corrcoef(z, avg)[0, 1])}
    (RES / "r7_decompose_continuous.json").write_text(json.dumps({"rows": rows, **extra}, indent=2, default=float))
    pd.set_option("display.width", 200)
    print(tab.drop(columns=[c for c in ["magma_model"] if c in tab]).round(4).to_string(index=False))
    print(json.dumps(extra, indent=2))


if __name__ == "__main__":
    main()
