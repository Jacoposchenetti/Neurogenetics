# PCI Neuro revision: results (round 1: 29–30 Nov 2026; round 2: 20 Dec 2026)

Analyses answering the anonymous reviewer (comments #1, #4, #5, #7, #8; "R2" below)
and Dr Aydin. All numbers below are copied from the output files in `results/`;
nothing is from the manuscript.

Inputs are the derived data of the main pipeline in this repository: the 360 × 15,563
Glasser expression matrix, the gene-level statistics and the 10,000 cached spins
(seed 20260721), plus MAGMA v1.10 and the six `.genes.raw` files of the Tier-2
pipeline (see `README.md`).

Sanity checks passed: mean Δg over all genes (0.0435) equals the random-gene-set null
mean; alpha top-100 mean Δg (0.0602) and the continuous-score difference (0.0059)
equal the published values; the per-donor `nanmean` reproduces the published
expression matrix (max abs diff 1.3e-7, 0 NaN cells); the `full` donor variant
reproduces the published p-values (top-100 p_spin 0.0301, p_geneset 0.3270;
continuous p_spin 0.0218).

## 1. Location confound (R2 #1)

Δg = per-gene target-minus-rest difference of expression z-scored across regions.
The top-100 enrichment is exactly the set's mean Δg.

| Quantity | Value |
|---|---|
| Mean Δg, all 15,563 genes (location baseline) | 0.0435 |
| Median Δg; share of genes with Δg > 0 | 0.055; 55.6% |
| Δg 5th–95th percentile | −0.54 to 0.59 |
| Alpha top-100 (84 in matrix): mean Δg | 0.0602 |
| Alpha genes: median percentile of Δg (IQR) | 52.8 (24.6–77.3) |
| Δg variance explained by PC1–3 gene loadings | R² = 0.78 |
| Targets vs rest on PC1 / PC2 / PC3 (z vs spin; p two-sided) | −1.66 (0.098) / −1.80 (0.066) / +1.54 (0.131) |
| Baseline map, spin p (bilateral / left-only / directly sampled) | 0.062 / 0.061 / 0.041 |

The baseline is a small shift of a wide distribution, not a subset of strongly
target-enriched genes, and the alpha genes sit in its middle. The target-vs-rest
contrast is dominated by the main expression gradients.

## 2. MAGMA gene-property analysis (R2 #4)

Gene z regressed on Δg by MAGMA `--gene-covar` (GLS with the gene-gene LD
correlation), conditioned on gene size, gene density, sample size, inverse MAC and
their logs (internal), and on mean cortical expression. Model B also conditions on
PC1–3 gene loadings. 13,418 genes. Spatial null: the same regression for 1,000
spin-rotated target sets (`p_spin` = share of rotated t ≥ observed t, one-sided).

| Phenotype | A: t | A: p param | A: p_spin | B: t | B: p_spin |
|---|---|---|---|---|---|
| alphaCz | 0.78 | 0.219 | 0.214 | 0.60 | 0.275 |
| alphaOcc | 0.34 | 0.368 | 0.375 | −0.32 | 0.573 |
| peakOcc | 0.62 | 0.269 | 0.303 | 0.53 | 0.251 |
| thetaCz | 0.32 | 0.374 | 0.352 | 1.60 | 0.061 |
| betaCz | −0.25 | 0.597 | 0.600 | 0.66 | 0.282 |
| deltaCz | 1.66 | 0.049 | 0.033 | 1.72 | 0.024 |

No alpha phenotype shows an association. The only nominal result is the deltaCz
control band (not surviving correction over six phenotypes).

## 3. Band specificity as a direct contrast (R2 #5)

t(alpha) − t(control), paired null from the same 1,000 rotations, one-sided.
Model A: all nine alpha−control contrasts p ≥ 0.24. Model B: every t difference is
≤ 0, p ≥ 0.51. No evidence that alpha exceeds the control bands. (Conditioning alpha
gene statistics on the other bands: not yet done.)

## 4. Gene-level null for the continuous (primary) score (R2 #7)

Gene z-statistics permuted across genes, keeping the target set fixed. Circular
shifts along genomic position within chromosome keep the LD correlation between
neighbouring genes; plain label permutation shown for comparison. 10,000 draws.

| Phenotype | obs diff | p (circular shift) | p (label perm) |
|---|---|---|---|
| alphaCz | 0.0059 | 0.034 | 0.017 |
| alphaOcc | 0.0017 | 0.277 | 0.263 |
| peakOcc | 0.0026 | 0.215 | 0.169 |
| thetaCz | 0.0029 | 0.200 | 0.147 |
| betaCz | 0.0032 | 0.164 | 0.125 |
| deltaCz | 0.0034 | 0.124 | 0.113 |

alphaCz is nominal under this simple gene-level null (one of six phenotypes,
uncorrected). It does not survive the covariate-conditioned, LD-aware gene-property
test of section 2 (p 0.22, p_spin 0.21). Which covariate accounts for the difference
has not been decomposed.

## 5. Left hemisphere only (R2 #1c, #8)

180 left parcels, 41 targets, expression re-z-scored within the hemisphere,
left-hemisphere rotations only.

| Statistic | Bilateral (published) | Left only |
|---|---|---|
| Baseline Δg (p_spin) | 0.0435 (0.062) | 0.0510 (0.061) |
| Top-100 diff (p_spin; p_geneset) | 0.0602 (0.030; 0.327) | 0.0325 (0.213; 0.663) |
| Continuous diff (p_spin) | 0.0059 (0.022) | 0.0054 (0.051) |

In the left hemisphere the alpha top-100 falls below the location baseline.

## 6. Donors and sampling (R2 #1c, #8)

Three of the five donors (12876, 14380, 15697) are left-hemisphere only; the right
hemisphere rests on two donors (9861, 10021). 301 of 360 parcels hold at least one
AHBA sample (168 left, 133 right), including 69 of the 82 targets.

| Variant | Baseline Δg (p_spin) | Top-100 p_spin | Top-100 p_geneset | Continuous p_spin |
|---|---|---|---|---|
| full | 0.0435 (0.062) | 0.030 | 0.327 | 0.022 |
| drop 9861 | 0.0722 (0.011) | 0.029 | 0.393 | 0.011 |
| drop 10021 | −0.0070 (0.660) | 0.410 | 0.395 | 0.221 |
| drop 12876 | 0.0514 (0.052) | 0.025 | 0.361 | 0.033 |
| drop 14380 | 0.0506 (0.041) | 0.019 | 0.282 | 0.009 |
| drop 15697 | 0.0230 (0.214) | 0.105 | 0.356 | 0.019 |
| directly sampled (69 targets) | 0.0483 (0.041) | 0.026 | 0.264 | 0.038 |

The random-gene-set result is stable in every variant (p_geneset 0.26–0.40). The
spin-level significance is not: dropping donor 10021 removes the location baseline
and both nominal spin results. Interpolation is not the driver (directly sampled
parcels behave like the full set).

### 6b. Each donor alone (addendum, 29 Nov 2026)

`scripts/r6_single_donor.py` → `results/single_donor.csv`. Regions with any missing
gene value for that donor are excluded (12876 and 14380 keep only 84 and 65 left
parcels, so their rows are not interpretable).

| Donor | Hemispheres | Baseline Δg (p_spin) | Top-100 p_spin | Top-100 p_geneset | Continuous p_spin |
|---|---|---|---|---|---|
| 9861 | L+R | −0.013 (0.697) | 0.275 | 0.216 | 0.294 |
| 10021 | L+R | 0.063 (0.044) | 0.084 | 0.449 | 0.004 |
| 15697 | L | 0.127 (0.031) | 0.052 | 0.529 | 0.127 |

The two bilateral donors disagree: the location shift and the continuous-score
signal come from 10021 (and, on the left, 15697); 9861 shows neither. With the
right hemisphere resting on 9861 and 10021 only, dropping 10021 leaves the right
hemisphere to a donor with no shift. No single donor gives a gene-set-null result.

## Reading for the revision

- The substantive conclusion (no alpha-specific enrichment) is strengthened: null
  under the competitive LD-aware gene-property test with a spatial null, no alpha
  advantage over controls in direct contrasts, gene-set null stable across donors.
- The methodological message should change as reviewer 2 argues: the spin-significant
  result reflects a generic, gradient-driven elevation of expression in the target
  territory that every gene set shares, and it depends on one donor. The spin test
  cannot separate this from a phenotype-specific signal; a competitive gene-level
  test can. "Co-expression" is not what the analyses show.

# Batch 2 (30 Nov 2026)

Reviewer 2 comments #1d, #3, #5, #6, and the open point of section 4. Same inputs,
seed and conventions as batch 1; numbers copied from `results/`.

## 7. Why the continuous score is nominal under the simple gene null (section 4)

`scripts/r7_decompose_continuous.py` → `results/decompose_continuous.csv`. alphaCz,
13,418 genes. Each difference between the simple gene-level test (p 0.034) and the
MAGMA gene-property test (p 0.22) switched on one at a time.

| Engine | Covariates | u (published measure), rank z: p | Δg, raw z: p |
|---|---|---|---|
| OLS + circular shift | none | 0.032 | 0.036 |
| OLS + circular shift | MAGMA internal | 0.044 | 0.054 |
| OLS + circular shift | internal + mean expression | 0.090 | 0.120 |
| MAGMA GLS (LD) | none | 0.094 | 0.077 |
| MAGMA GLS (LD) | internal | 0.114 | 0.099 |
| MAGMA GLS (LD) | internal + mean expression | 0.239 | 0.219 |

MAGMA rows use MAGMA's own z in both columns.

The measure (u vs Δg, r = 0.99) and the z scale (rank vs raw) do not matter. Two
things do, about equally: conditioning on mean cortical expression (Δg correlates
0.22 with it, the alphaCz gene z 0.02) and modelling the gene-gene LD correlation (GLS), which
the circular shift preserves only partly. The nominal p 0.034 is accounted for by
expression level and by clusters of correlated neighbouring genes.

## 8. Matched and co-expression-preserving gene-set nulls (R2 #3)

`scripts/r8_matched_geneset_null.py` → `results/matched_geneset_null.csv`. 10,000 sets
per null. Matched: one gene from each set gene's 100 nearest neighbours in log gene
length, log SNP density and mean expression (balance for alphaCz: mean expression
0.508 set vs 0.507 matched; log length 11.39 vs 11.36). Matched + co-expression:
matched sets whose mean pairwise co-expression is within ±0.25 SD of the observed set.
spin_z: each set's statistic standardised by its own spin null (1000 rotations).

| Phenotype | random: p raw / p spin_z | matched | matched + co-expression |
|---|---|---|---|
| alphaCz | 0.327 / 0.349 | 0.608 / 0.541 | 0.575 / 0.584 |
| alphaOcc | 0.118 / 0.086 | 0.178 / 0.100 | 0.248 / 0.111 |
| peakOcc | 0.155 / 0.362 | 0.149 / 0.352 | 0.181 / 0.294 |
| thetaCz | 0.420 / 0.557 | 0.709 / 0.804 | 0.753 / 0.793 |
| betaCz | 0.279 / 0.159 | 0.433 / 0.276 | 0.330 / 0.263 |
| deltaCz | 0.376 / 0.424 | 0.568 / 0.635 | 0.603 / 0.644 |

The alphaCz top-100 is not more co-expressed than random genes (mean pairwise
correlation 0.019 vs 0.022). Matching raises the null mean (0.043 → 0.070), so
matched genes are, if anything, more target-elevated than the alpha set.

## 9. Lobe-stratified contrast (R2 #1d)

`scripts/r9_lobe_stratified.py` → `results/lobe_stratified.csv`. Glasser parcels
assigned to lobes by majority Desikan-Killiany label on fsaverage5. Targets fall in
frontal (44 targets / 83 non-targets), parietal (21/67) and occipital (17/14); each
target is compared only with non-targets of its own lobe.

Location baseline: 0.035 (p_spin 0.106), against 0.0435 (0.062) unstratified. Within
lobe it is largest in the occipital lobe (0.080; frontal 0.023, parietal 0.025).

| Phenotype | Top-100 p_spin | Top-100 p_geneset | Continuous p_spin | MAGMA t | MAGMA p_spin |
|---|---|---|---|---|---|
| alphaCz | 0.101 | 0.364 | 0.048 | 0.80 | 0.213 |
| alphaOcc | 0.023 | 0.089 | 0.357 | −0.06 | 0.524 |
| peakOcc | 0.066 | 0.108 | 0.263 | 0.92 | 0.202 |
| thetaCz | 0.193 | 0.505 | 0.035 | 0.51 | 0.277 |
| betaCz | 0.095 | 0.375 | 0.061 | 0.49 | 0.299 |
| deltaCz | 0.126 | 0.357 | 0.025 | 2.34 | 0.003 |

No alpha phenotype is supported by the gene-set null or MAGMA. The one result
surviving correction over six phenotypes is the deltaCz control band in the
stratified MAGMA model (p_spin 0.003; ×6 = 0.018); exploratory, not interpreted.

## 10. Alpha conditioned on the other bands (R2 #5)

`scripts/r10_alpha_conditioned.py` → `results/alpha_conditioned_*.csv`. Gene z
correlations: alphaCz with thetaCz 0.26, betaCz 0.37, deltaCz 0.11; theta and delta
control bands explain 17% of alphaCz gene z variance (6% alphaOcc, 4% peakOcc).

(a) MAGMA model A plus theta, beta, delta gene z as hidden covariates: alphaCz t 0.90,
p_spin 0.199; alphaOcc 0.343; peakOcc 0.276.

(b) Residualised alpha z (alpha-specific top-100 overlaps the published one by 51,
57, 70 genes):

| Phenotype | Top-100 p_spin | Top-100 p_geneset | Continuous p_spin |
|---|---|---|---|
| alphaCz | 0.118 | 0.514 | 0.048 |
| alphaOcc | 0.234 | 0.756 | 0.225 |
| peakOcc | 0.055 | 0.128 | 0.157 |

## 11. Minimum detectable effect and positive controls (R2 #6)

`scripts/r11_power_simulation.py` → `results/power_*.csv`; figure
`figures/rev_fig_power.png` (`scripts/r12_power_figure.py`).

A. Planted top-100 sets (84 genes, a share of them drawn from the top decile of Δg,
Δg ≥ 0.49; 500 simulations per level). Location baseline 0.0435; observed alphaCz
excess over it 0.017.

| Planted genes | Set Δg above baseline | Power spin test | Power gene-set null | Power spin_z vs random sets |
|---|---|---|---|---|
| 0 | 0.002 | 0.296 | 0.064 | 0.062 |
| 4 | 0.028 | 0.584 | 0.170 | 0.144 |
| 8 | 0.054 | 0.824 | 0.396 | 0.314 |
| 13 | 0.085 | 0.952 | 0.750 | 0.520 |
| 17 | 0.115 | 0.988 | 0.946 | 0.662 |
| 25 | 0.164 | 1.000 | 1.000 | 0.762 |

With no planted signal the spin test rejects for 30% of random gene sets: on its own
it is not a test of gene-set specificity. The gene-set null holds its nominal rate
(6.4%) and reaches 80% power at an excess of about 0.09 (13–14 of 84 genes strongly
target-enriched); the observed excess (0.017) corresponds to about 2 such genes.

B. Synthetic gene z (real alphaCz z circularly shifted, plus signal correlated ρ with
Δg; 300 simulations per level). Observed unconditioned ρ for alphaCz = 0.018.

| ρ | Continuous, spin null | Continuous, gene null | Gene-property OLS, gene null |
|---|---|---|---|
| 0 | 0.097 | 0.047 | 0.060 |
| 0.01 | 0.337 | 0.303 | 0.327 |
| 0.02 | 0.633 | 0.683 | 0.670 |
| 0.03 | 0.877 | 0.953 | 0.950 |
| 0.04 | 0.957 | 0.997 | 1.000 |

C. Real MAGMA gene-property (model A) on synthetic z, 40 runs per level: power 0.125
(ρ 0), 0.650 (0.02), 1.000 (0.04, 0.06).

The gene-level tests reach 80% power at ρ ≈ 0.025–0.03 (about 0.1% of gene-z variance).
The observed unconditioned ρ (0.018) sits where power is about 60%, so effects of that
size cannot be excluded; but the effect shrinks once mean expression and LD are
modelled (section 7). Associations of ρ ≥ 0.03 and gene sets with ≥ ~15% strongly
target-enriched genes would very likely have been detected.

## Reading for the revision (batch 2)

- The gene-set conclusion holds under matched and co-expression-preserving nulls,
  within lobes, and after conditioning on the other bands. Every alpha p_geneset or
  MAGMA p_spin is ≥ 0.08.
- "Co-expression" is ruled out as the explanation: the alpha set is not more
  co-expressed than random sets.
- The spin test alone rejects for 30% of random gene sets in this target territory:
  the strongest form of reviewer 2's point, and a quantitative methodological message.
- Power is stated honestly: strong or moderate effects would have been found; a weak
  gene-level association (ρ < 0.02) cannot be excluded.
- Open, exploratory: deltaCz in the lobe-stratified MAGMA model (p_spin 0.003).

# Round 2 (20 Dec 2026)

PCI decision of 19 Dec 2026: Dr Aydin recommends; the anonymous reviewer asks four
more points. Scripts `r15_round2_location.py`, `r16_round2_fdr.py`.

## 12. Does the offset come from the gradients? (point 1)

`results/round2_dg_reconstruction.csv`. Expression reconstructed from its first k
principal components; mean Δg of the reconstruction vs the observed 0.0435.

| Components | Mean Δg reconstructed | Share of observed | Expression variance |
|---|---|---|---|
| 1 | −0.0228 | −52% | 17.0% |
| 2 | 0.0030 | 7% | 27.5% |
| 3 | 0.0014 | 3% | 36.5% |
| 5 | 0.0077 | 18% | 48.6% |
| 10 | 0.0516 | 119% | 64.6% |
| 20 | 0.0461 | 106% | 76.3% |
| 50 | 0.0431 | 99% | 86.4% |

PC1 and PC2 contribute −0.023 and +0.026 and cancel. The gradients explain how Δg
varies across genes (R² 0.78) but not its mean: regressing Δg on the PC1–3 loadings,
the intercept is 0.0437 and the fitted part has mean −0.0003. The round-1 wording
("tied to the main expression gradients") was wrong for the offset.

## 13. Location baseline per donor, left hemisphere (point 2)

`results/round2_left_baseline_per_donor.csv`. 180 left parcels, 41 targets, each
donor z-scored within the hemisphere; genes z-scored over the parcels the donor has.

| Donor | Left samples (targets) | Mean Δg | p_spin |
|---|---|---|---|
| 9861 | 212 (48) | 0.008 | 0.370 |
| 10021 | 173 (59) | 0.039 | 0.231 |
| 12876 | 170 (43) | −0.028 | 0.686 |
| 14380 | 252 (68) | −0.025 | 0.837 |
| 15697 | 226 (68) | 0.128 | 0.031 |
| all five (mean) | 1033 (286) | 0.051 | 0.061 |

The donors disagree in sign; only 15697 shows a clear left-hemisphere offset. With
the bilateral result (present in 10021, absent in 9861), the offset is of uncertain,
possibly donor-specific origin, not an established property of the target territory.

## 14. All tests and FDR across the full grid (point 3)

`results/round2_all_tests_fdr.csv` (every p-value computed on the data and reported;
power simulations and the PC1 implementation check excluded). 232 tests, 41 with
p < 0.05 (11.6 expected if all null). BH-FDR across all: minimum q = 0.26, none
below 0.05 (BY: all q = 1). Within families the smallest q is 0.09.

| Kind of test | Tests | p < 0.05 | Expected |
|---|---|---|---|
| gene-level (competitive) | 127 | 8 | 6.4 |
| spatial null on a score map | 67 | 22 | 3.4 |
| location baseline (all genes) | 20 | 6 | 1.0 |
| decomposition of one test | 18 | 5 | 0.9 |

Nominal results among gene-level tests are at chance level (8 vs 6.4: six are deltaCz
gene-property variants, two the alphaCz continuous gene-level null of section 4); the excess is in spatial-null tests on score maps and baseline maps, as
expected if the spin test picks up the location offset.

## Files

- `scripts/r1_location_diagnostics.py` → `results/r1_location_diagnostics.json`, `results/delta_g_glasser.csv`, `magma/covar_*.txt`
- `magma/run_geneprop.sh` → `magma/{obs,spin}{A,B}_<pheno>.gsa.out.txt`
- `scripts/r2_collect_geneprop.py` → `results/geneprop_magma.csv`, `results/geneprop_band_contrasts.csv`, `figures/rev_fig_location_geneprop.png`
- `scripts/r3_left_hemisphere.py` → `results/r3_left_hemisphere.json`
- `scripts/r4_abagen_per_donor.py` → `results/ahba_glasser_per_donor.npz`, `results/ahba_glasser_sample_counts.csv`
- `scripts/r5_donor_robustness.py` → `results/donor_robustness.csv`
- `scripts/r6_single_donor.py` → `results/single_donor.csv`
- `scripts/r7_decompose_continuous.py` → `results/decompose_continuous.csv`, `magma/decomp_*`
- `scripts/r8_matched_geneset_null.py` → `results/matched_geneset_null.csv`
- `scripts/r9_lobe_stratified.py` → `results/lobe_stratified.csv`, `magma/strat_*`
- `scripts/r10_alpha_conditioned.py` → `results/alpha_conditioned_*.csv`, `magma/cond_*`
- `scripts/r15_round2_location.py` → `results/round2_dg_reconstruction.csv`, `results/round2_left_baseline_per_donor.csv`
- `scripts/r16_round2_fdr.py` → `results/round2_all_tests_fdr.csv`, `results/round2_fdr_by_*.csv`
- `scripts/r11_power_simulation.py`, `scripts/r12_power_figure.py` → `results/power_*.csv`, `figures/rev_fig_power.png`
