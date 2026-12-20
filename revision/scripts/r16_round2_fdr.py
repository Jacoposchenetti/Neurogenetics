"""Revision round 2 (PCI Neuro), point 3 of the anonymous reviewer: how many
tests were run, and FDR across the full revised grid.

Every p-value computed on the real data and reported in the manuscript or its
supplementary tables is collected from the result files, with its family and a
description. Power simulations are excluded (they test the method on synthetic
data, not a hypothesis about the data); the PC1 implementation check is
excluded for the same reason. Benjamini-Hochberg FDR is applied across all
tests together and, for comparison, within each family; Benjamini-Yekutieli
(valid under any dependence) is also given, since many tests share data.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

HERE = Path(__file__).resolve().parent
REV = HERE.parent
CLONE = REV.parent                      # repository root
RES = REV / "results"
T = CLONE / "results" / "tables"


def main() -> None:
    rows = []

    def add(family, test, p, origin):
        rows.append({"family": family, "test": test, "p": float(p), "source": origin})

    e = pd.read_csv(T / "enrichment_all_phenotypes.csv")
    for _, r in e.iterrows():
        add("spin test, Glasser (published grid)", f"{r.phenotype} {r.score} {r.roi_set}", r.p_spin, "Table 1, S1")
    par = pd.read_csv(T / "enrichment_parcellations.csv")
    pcol = "p_spin" if "p_spin" in par else [c for c in par.columns if "p_spin" in c][0]
    for _, r in par.iterrows():
        if "glasser" in str(r.get("parcellation", "")).lower():
            continue
        add("spin test, other parcellations", f"alphaCz {r.get('score', '')} {r.get('parcellation', '')}", r[pcol], "Table 2")
    sv = pd.read_csv(T / "validation_spin_validation.csv").iloc[0]
    add("spin test, other parcellations", "alphaCz continuous brainsmash surrogates", sv["p_brainsmash"], "Fig. 4C")

    r1 = json.loads((RES / "r1_location_diagnostics.json").read_text())
    add("location baseline", "baseline map spin, bilateral", r1["part1"]["baseline_spin"]["p_spin"], "S9")
    for k in ("PC1", "PC2", "PC3"):
        add("location baseline", f"targets vs rest on {k} (two-sided)", r1["part2"][k]["p_spin_two_sided"], "S9")
    for ph, v in r1["part3"].items():
        add("gene-level null, continuous score", f"{ph} circular shift", v["p_gene_circular_shift"], "S6")
        add("gene-level null, continuous score", f"{ph} label permutation", v["p_gene_label_perm"], "S6")
    d = pd.read_csv(RES / "decompose_continuous.csv")
    for _, r in d.iterrows():
        add("decomposition (alphaCz continuous)", f"{r.engine}; {r.measure}; {r.z}; {r.covariates}", r.p, "S6")

    g = pd.read_csv(RES / "geneprop_magma.csv")
    for _, r in g.iterrows():
        add("gene-property regression", f"{r.phenotype} model {r.model} spin", r.p_spin, "S2")
        add("gene-property regression", f"{r.phenotype} model {r.model} parametric", r.p_param_one_sided, "S2")
    c = pd.read_csv(RES / "geneprop_band_contrasts.csv")
    for _, r in c.iterrows():
        add("alpha-control contrasts", f"{r.alpha} - {r.control} model {r.model}", r.p_paired_spin_one_sided, "S3")
    cm = pd.read_csv(RES / "alpha_conditioned_magma.csv")
    for _, r in cm.iterrows():
        add("conditioning on other bands", f"{r.phenotype} gene-property spin", r.p_spin, "S4")
        add("conditioning on other bands", f"{r.phenotype} gene-property parametric", r.p_param, "S4")
    cr = pd.read_csv(RES / "alpha_conditioned_residualised.csv")
    for _, r in cr.iterrows():
        add("conditioning on other bands", f"{r.phenotype} residualised top-100 spin", r.top100_p_spin, "S4")
        add("conditioning on other bands", f"{r.phenotype} residualised top-100 gene-set", r.top100_p_geneset, "S4")
        add("conditioning on other bands", f"{r.phenotype} residualised continuous spin", r.continuous_p_spin, "S4")

    m = pd.read_csv(RES / "matched_geneset_null.csv")
    for _, r in m.iterrows():
        add("gene-set nulls", f"{r.phenotype} {r['null']} raw", r.p_raw, "S5")
        add("gene-set nulls", f"{r.phenotype} {r['null']} spin-standardised", r.p_spin_z, "S5")

    lj = json.loads((RES / "r9_lobe_stratified.json").read_text())
    add("lobe-stratified", "baseline map spin", lj["baseline"]["p_spin"], "S7")
    for r in lj["per_phenotype"]:
        ph = r["phenotype"]
        add("lobe-stratified", f"{ph} top-100 spin", r["top100_p_spin"], "S7")
        add("lobe-stratified", f"{ph} top-100 gene-set", r["top100_p_geneset"], "S7")
        add("lobe-stratified", f"{ph} continuous spin", r["continuous_p_spin"], "S7")
        add("lobe-stratified", f"{ph} gene-property spin", r["magma_p_spin"], "S7")
        add("lobe-stratified", f"{ph} gene-property parametric", r["magma_p_param"], "S7")

    lh = json.loads((RES / "r3_left_hemisphere.json").read_text())
    add("hemisphere, sampling, donors", "left hemisphere baseline spin", lh["baseline"]["spin"]["p_spin"], "S8")
    add("hemisphere, sampling, donors", "left hemisphere top-100 spin", lh["top100"]["spin"]["p_spin"], "S8")
    add("hemisphere, sampling, donors", "left hemisphere top-100 gene-set", lh["top100"]["p_geneset"], "S8")
    add("hemisphere, sampling, donors", "left hemisphere continuous spin", lh["continuous"]["spin"]["p_spin"], "S8")
    dr = pd.read_csv(RES / "donor_robustness.csv")
    for _, r in dr[dr.variant != "full"].iterrows():
        for col, lab in [("baseline_p_spin", "baseline spin"), ("top100_p_spin", "top-100 spin"),
                         ("top100_p_geneset", "top-100 gene-set"), ("continuous_p_spin", "continuous spin")]:
            add("hemisphere, sampling, donors", f"{r.variant} {lab}", r[col], "S8")
    sd = pd.read_csv(RES / "single_donor.csv")
    for _, r in sd[sd.n_reg >= 180].iterrows():
        for col, lab in [("base_p", "baseline spin"), ("top_pspin", "top-100 spin"),
                         ("top_pgs", "top-100 gene-set"), ("cont_p", "continuous spin")]:
            add("hemisphere, sampling, donors", f"donor {r.donor} alone {lab}", r[col], "S8")
    lp = pd.read_csv(RES / "round2_left_baseline_per_donor.csv")
    for _, r in lp[lp.donor != "all five (mean)"].iterrows():
        add("hemisphere, sampling, donors", f"donor {r.donor} left hemisphere baseline spin", r.p_spin, "S12")

    tab = pd.DataFrame(rows)

    def kind(r):
        """What the test compares: genes with other genes, or a map with rotated maps."""
        s, f = r.test.lower(), r.family
        if f.startswith("decomposition"):
            return "decomposition of one test"
        if f in ("gene-property regression", "gene-set nulls", "alpha-control contrasts") \
                or "gene-property" in s or "gene-set" in s or "circular" in s or "label perm" in s:
            return "gene-level (competitive)"
        if "baseline" in s or f == "location baseline":
            return "location baseline (all genes)"
        return "spatial null on a score map"

    tab["kind"] = tab.apply(kind, axis=1)
    tab["q_bh_all"] = multipletests(tab.p, method="fdr_bh")[1]
    tab["q_by_all"] = multipletests(tab.p, method="fdr_by")[1]
    tab["q_bh_family"] = tab.groupby("family")["p"].transform(lambda s: multipletests(s, method="fdr_bh")[1])
    tab = tab.sort_values("p").reset_index(drop=True)
    tab.to_csv(RES / "round2_all_tests_fdr.csv", index=False)
    fam = tab.groupby("family").agg(n_tests=("p", "size"), n_p_below_05=("p", lambda s: int((s < .05).sum())),
                                    min_p=("p", "min"), min_q_family=("q_bh_family", "min")).reset_index()
    fam.to_csv(RES / "round2_fdr_by_family.csv", index=False)
    knd = tab.groupby("kind").agg(n_tests=("p", "size"), n_p_below_05=("p", lambda s: int((s < .05).sum())),
                                  min_p=("p", "min")).reset_index()
    knd["expected_below_05_if_all_null"] = 0.05 * knd.n_tests
    knd.to_csv(RES / "round2_fdr_by_kind.csv", index=False)
    print(knd.round(4).to_string(index=False))
    summ = {"n_tests": int(len(tab)), "n_p_below_05": int((tab.p < .05).sum()),
            "expected_below_05_if_all_null": float(0.05 * len(tab)),
            "min_q_bh_all": float(tab.q_bh_all.min()), "n_q_bh_all_below_05": int((tab.q_bh_all < .05).sum()),
            "min_q_by_all": float(tab.q_by_all.min())}
    (RES / "r16_round2_fdr.json").write_text(json.dumps(summ, indent=2))
    pd.set_option("display.width", 220)
    print(json.dumps(summ, indent=2))
    print(fam.round(4).to_string(index=False))
    print(tab.head(25).round(4).to_string(index=False))


if __name__ == "__main__":
    main()
