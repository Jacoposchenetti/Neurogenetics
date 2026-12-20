# A spin-test enrichment that gene-level nulls reverse: no evidence for a regional transcriptomic signature of EEG alpha-power genetics

**Jacopo Schenetti**

Center for Mind/Brain Sciences (CIMeC), University of Trento, Rovereto, Italy (where the work was carried out). Present address: independent researcher, Italy.

ORCID: [0009-0000-9108-3806](https://orcid.org/0009-0000-9108-3806)

Correspondence: jschenetti@gmail.com

**Running title:** Spatial and gene-level nulls in transcriptomic enrichment of EEG genetics

---

## Abstract

**Background.** Imaging transcriptomics asks whether genes linked to a trait are more highly expressed in a region of interest, and the usual safeguard is a spin test that preserves the spatial autocorrelation of cortical maps. EEG oscillatory power is among the most heritable human neurophysiological traits, and the cortical generators of the alpha rhythm have been mapped independently with magnetoencephalography. This makes alpha power a useful test case for two questions: whether trait genetics is regionally organised, and what a spin-significant enrichment actually shows.

**Objective.** To test whether genes associated with EEG alpha power are preferentially expressed in the cortical generators of the alpha rhythm, and whether an enrichment that passes a spatial null also passes tests that compare the alpha genes with other genes in the same territory.

**Methods.** MAGMA gene-based analysis of ENIGMA-EEG summary statistics for six phenotypes: central and occipital alpha power, occipital alpha peak frequency, and theta, beta and delta power. Regional expression from the Allen Human Brain Atlas (AHBA) with *abagen* in the Glasser HCP-MMP1.0 atlas (Schaefer-100 and Yan-600 as sensitivity analyses). Enrichment in 41 cortical alpha-source regions was measured with a threshold-free continuous score and a top-100 gene-set score and tested against a spin null (10,000 rotations). In response to peer review we added gene-level tests: random, matched and co-expression-preserving gene-set nulls; a MAGMA gene-property regression with a spatial null on its coefficient; direct alpha–control contrasts; lobe-stratified, hemisphere and leave-one-donor-out analyses; and power simulations.

**Results.** By the spin test alone, alpha-power genes were enriched in the alpha generators (continuous score *p*_spin = 0.022; top-100 *p*_spin = 0.030), and an independent surrogate model agreed (*p* = 0.018). No gene-level test supported this. The alpha set was unremarkable against random gene sets (*p* = 0.33), against sets matched for gene length, SNP density and mean expression (*p* = 0.61), and when co-expression was also held fixed (*p* = 0.58). In the gene-property regression the association was null (*p*_spin = 0.21), and alpha did not exceed the control bands in direct contrasts (all *p* ≥ 0.24). The spin result reflected a small elevation of expression in the target regions that most genes share (mean target-minus-rest difference 0.043 across all genes). This offset was not carried by the main expression gradients and varied in sign across AHBA donors, so its origin is uncertain and possibly donor-specific. In simulations, the spin test rejected for 30% of random gene sets in this territory. Of 232 tests reported, none survived false-discovery-rate correction across the full set (minimum *q* = 0.26), and nominal results among the gene-level tests were at the rate expected by chance. The study had 80% power for gene-level associations of ρ ≈ 0.03, so a weaker association cannot be excluded.

**Conclusion.** We found no evidence for a regionally specific transcriptomic signature of EEG alpha-power genetics in the generators of the rhythm. A spin test cannot separate a phenotype-specific signal from a generic property of the target location; enrichment claims in imaging transcriptomics need a competitive gene-level test as well.

**Keywords:** imaging transcriptomics; spatial null models; gene-set enrichment; gene-property analysis; EEG; alpha rhythm; GWAS; MAGMA; null result.

---

## 1. Introduction

The occipito-parietal alpha rhythm (~8–13 Hz) dominates the awake human EEG at rest. Twin studies place the heritability of alpha power and peak frequency among the highest of any neurophysiological trait (h^2^ ≈ 0.7–0.8; Smit et al., 2005), and a meta-analytic GWAS of EEG oscillatory power by the ENIGMA-EEG working group (Smit et al., 2018) identified common variants associated with band-limited power across delta, theta, alpha and beta, linking several psychiatric-liability genes to oscillatory brain activity.

Where in the cortex that heritable variance acts is a separate question. The alpha rhythm is not generated uniformly: Tabarelli et al. (2022) mapped its cortical generators with resting-state magnetoencephalography (MEG) from the Cam-CAN cohort and minimum-norm source reconstruction in the Glasser HCP-MMP1.0 parcellation, identifying 41 alpha sources across occipital, parietal and frontal cortex. If the genetics of alpha power were regionally organised, so that the genes affecting how much alpha a person produces acted preferentially where alpha is generated, those regions should carry a distinguishable molecular signature. To our knowledge this has not been tested.

Imaging transcriptomics provides the test. It correlates brain maps with regional gene expression from the Allen Human Brain Atlas (AHBA; Hawrylycz et al., 2012), usually through toolboxes such as *abagen* (Markello et al., 2021), and is now an established way to relate neuroimaging phenotypes to molecular architecture (Arnatkeviciute et al., 2019; Fornito et al., 2019). It has not, however, been applied to the GWAS of an EEG trait.

The same test raises a methodological question. Enrichment results are usually guarded with a spin test, which rotates brain maps while preserving their spatial autocorrelation (Alexander-Bloch et al., 2018). A spin test keeps the gene set fixed and asks whether its map overlaps the target regions more than chance. It does not ask whether the gene set is any different from other genes. Several studies have shown that spatial nulls and gene-level nulls can disagree, and that gene-set results in imaging transcriptomics are prone to false positives unless both are considered (Fulcher et al., 2021; Wei et al., 2022; Cao et al., 2024; for an applied example, Li et al., 2021). How the disagreement plays out on a real trait, and what drives it, is rarely shown in detail.

We therefore asked two questions (Fig. 1). The substantive question is whether genes associated with EEG alpha power are more highly expressed in the cortical alpha generators than in the rest of cortex, and more so than genes associated with theta, beta or delta power. The methodological question is whether an enrichment that passes a spin test also passes tests that compare the alpha genes with other genes in the same territory: random and matched gene-set nulls, and a competitive gene-property regression with a spatial null on its coefficient. As reported below, the spin test alone supports the substantive hypothesis and every gene-level test rejects it. Most of the gene-level analyses were added in response to peer review; Section 2.9 sets out which analyses were run when.

![**Study design.** From the ENIGMA-EEG oscillatory-power GWAS through MAGMA gene-based analysis and AHBA regional expression to the cortical alpha-source regions, tested against spatial and gene-level null models.](figures/fig1_pipeline.png)

## 2. Methods

All analyses used publicly available secondary data; no primary data were collected (see *Ethics statement*). Code and derived results are openly available (see *Data, script and code availability*).

### 2.1 GWAS summary statistics

We obtained ENIGMA-EEG oscillatory-power summary statistics (Smit et al., 2018; 2018-11-01 release, `select_N6000_Hom100`) for six scalp-derived phenotypes: alpha power at the central electrode Cz (**alphaCz**, the main phenotype), alpha power at an occipital site (**alphaOcc**), the occipital alpha peak frequency (**peakOcc**, an index of individual alpha frequency), and, as control bands, theta, beta and delta power at Cz (**thetaCz, betaCz, deltaCz**). Each file contained ≈4.96 million autosomal SNPs with per-SNP sample size (N ≈ 6,000–7,700). The genome build was verified as GRCh37/hg19 (e.g., rs3094315 at chr1:752,566), matching the gene-location and reference-panel builds.

### 2.2 Gene-based analysis (MAGMA)

Gene-based association was computed with MAGMA v1.10 (de Leeuw et al., 2015). SNPs were annotated to genes (build-37 NCBI gene locations; 19,427 genes) with a 35 kb upstream / 10 kb downstream window; the 18,053 genes with at least one mapped SNP entered the gene-based test. The SNP-wise mean model used the 1000 Genomes European reference panel (1000 Genomes Project Consortium, 2015; 503 individuals) for linkage disequilibrium (LD). Entrez identifiers were mapped to HGNC symbols with the gene-location file. Gene *p*-values were corrected by Bonferroni and Benjamini–Hochberg FDR (Benjamini & Hochberg, 1995). The enrichment analysis used (i) the genome-wide vector of gene-level *z*-statistics and (ii) the top-100 genes ranked by gene *p*-value.

### 2.3 Regional gene expression (AHBA / abagen)

Regional expression was estimated with *abagen* (development build post-0.1.3, GitHub `netneurolab/abagen`, required for pandas ≥2 compatibility; Markello et al., 2021) from AHBA microarray data (Hawrylycz et al., 2012), with default processing: intensity-based filtering threshold 0.5; probe selection by differential stability (Hawrylycz et al., 2015); within-donor scaled robust sigmoid normalisation; `missing="interpolate"`; matched-sample normalisation. Five of the six AHBA donors were used; donor 15496 (H0351.1015, left hemisphere only) was excluded because its normalised microarray archive was unavailable at source at the time of analysis (persistent HTTP 404). Of the five donors used, three (12876, 14380, 15697) have left-hemisphere samples only, so right-hemisphere expression rests on two donors (9861, 10021). The primary parcellation was Glasser HCP-MMP1.0 (Glasser et al., 2016; 360 regions), the space in which the alpha sources are defined. Because *abagen* maps AHBA samples to fsaverage5, the Glasser atlas was resampled from fsLR32k to fsaverage5 with the Human Connectome Project `resample_fsaverage` spheres (Van Essen et al., 2012; Glasser et al., 2013; nearest neighbour); all 180 parcels per hemisphere were preserved. The resulting matrix had 360 regions × 15,563 genes, with all 82 target parcels covered. Expression was also computed in the Schaefer-100 (Schaefer et al., 2018) and Yan-600 homotopic (Yan et al., 2023) parcellations, both in fsaverage5.

### 2.4 Alpha-source region set

The 41 alpha-source regions of Tabarelli et al. (2022) were the target set (16 occipital, 7 parietal and 18 frontal HCP-MMP labels), applied bilaterally (82 parcels; Fig. 2). Because the sources are defined in the Glasser atlas, the mapping is one-to-one by label. A prefrontal-hub subset (8C, 8Av and 9a; 6 parcels), following the hub definition of Tabarelli et al. (2022), was also tested; with six parcels this test has little power, and it is reported as exploratory in Supplementary Table S1. For the Schaefer-100 and Yan-600 analyses, a parcel was flagged as target if at least 50% of its fsaverage5 vertices fell within the Glasser alpha-source set (31/100 Schaefer parcels; 180/600 Yan parcels).

![**Alpha-source regions on the inflated cortex, across parcellations.** The 41 alpha-source regions of Tabarelli et al. (2022), bilateral, on the fsaverage5 inflated surface for Glasser HCP-MMP1.0, Schaefer-100 and Yan-600. Target parcels are coloured by sector (occipital, parietal, frontal); for Schaefer and Yan each target parcel takes the sector of the Glasser source it most overlaps. Thin dark lines are parcel boundaries; grey is non-target cortex.](figures/fig2_atlas_rois.png)

### 2.5 Enrichment scores and spin test

Two per-region scores were computed. The **continuous** score is the Spearman correlation, across all genes shared by the expression matrix and the gene-based results, between a region's expression profile and the gene-level *z*-statistics; it uses the whole association signal without a threshold. The **top-100** score is the mean expression of the top-100 genes, each *z*-scored across regions. With a single gene passing genome-wide correction, the top-100 set necessarily mixes signal and noise (Section 3.1), which is one reason we report the threshold-free analyses alongside it. Enrichment was the difference between the mean score in the target regions and in the rest of cortex. For the top-100 score this difference equals the mean, over the set's genes, of each gene's target-minus-rest difference in *z*-scored expression, which we call Δg.

Significance was first assessed with a spin test (Alexander-Bloch et al., 2018). We generated 10,000 rotations of the parcel centroids on the fsaverage5 sphere (nearest-neighbour reassignment; left and right rotations mirror-matched; fixed seed) and computed a one-sided *p*-value (target > rest) as the fraction of rotated maps with a target mean at least as large as observed. We used this self-contained implementation because the spin generator had been removed from the version of *netneurotools* (Liu et al., 2025) available at the time. The test was repeated for all six phenotypes and both scores, and the resulting grid was corrected by Benjamini–Hochberg FDR. The primary phenotype was also tested in the Schaefer-100 and Yan-600 parcellations.

### 2.6 Validation and the random-gene-set null

**Implementation check.** As a check that the code detects a spatial effect when one is built in, the gene statistic was replaced by the gene loadings of the first principal component (PC1) of the expression matrix, and the target by the top-tertile PC1 regions. Because the score map then approximates PC1 by construction, this confirms the implementation but says nothing about sensitivity at realistic effect sizes; sensitivity is addressed by simulation (Section 2.7).

**Random-gene-set null.** The spin test permutes space, never genes. To ask whether the alpha set differs from other genes, we drew 10,000 random gene sets of the same size and computed *p*_geneset as the fraction whose target-minus-rest difference met or exceeded the observed value. Random genes were drawn uniformly, without matching (matched nulls in Section 2.7).

**Surrogate-model check.** The spin generator was compared with an independent spatial null (brainsmash; Burt et al., 2020; Markello & Mišić, 2021): 1,000 surrogate maps of the primary alpha score over a Euclidean parcel-distance matrix.

### 2.7 Gene-level, location and robustness analyses (added in revision)

These analyses use the same expression matrix, gene statistics and rotations (seed 20260721), and test the primary phenotype unless stated otherwise. Results for all phenotypes are in Supplementary Tables S2–S10.

**Location baseline and gradients.** For every gene we computed Δg (Section 2.5). Its mean over all genes is the enrichment expected for an arbitrary gene set, which we call the location baseline. We examined the distribution of Δg and where the alpha genes fall in it; projected the target and non-target regions on the first three principal components (PC1–3) of the expression matrix (two-sided spin test); and regressed Δg on the PC1–3 gene loadings. To ask whether the offset itself, rather than the gene-to-gene variation in Δg, comes from the gradients, we reconstructed the expression matrix from its first *k* components and recomputed the mean Δg of the reconstruction.

**Gene-property regression with a spatial null.** Following the gene-property framework of MAGMA (de Leeuw et al., 2015; Watanabe et al., 2017), the gene *z*-statistics were regressed on Δg with `--gene-covar`, using generalised least squares with the gene–gene LD correlation. The model conditions on gene size, gene density, sample size and inverse minor allele count and their logarithms (MAGMA's internal covariates), and on mean cortical expression (model A); model B also conditions on the PC1–3 gene loadings. The same regression was run for 1,000 spin-rotated target sets, with Δg recomputed for each, and *p*_spin was the share of rotated *t*-statistics at least as large as observed (13,418 genes with expression, gene statistics and a unique Entrez identifier).

**Band specificity.** Alpha and control bands were contrasted directly: *t*(alpha) − *t*(control) from the gene-property regression, against a paired null from the same rotations. The alpha gene statistics were also conditioned on the other bands, (a) by adding the theta, beta and delta gene *z*-statistics as covariates in the gene-property model, and (b) by residualising the alpha gene *z* on them and re-selecting the top-100 set.

**Matched and co-expression-preserving gene-set nulls.** In the matched null, each random set took one gene from each alpha gene's 100 nearest neighbours in log gene length, log SNP density and mean cortical expression (rank-standardised). In the co-expression-preserving null, matched sets were kept only if their mean pairwise correlation across regions was within ±0.25 SD of the alpha set's. For every set, the enrichment was also standardised by the set's own spin null, *z* = (observed − mean of rotations) / SD of rotations, over 1,000 rotations, and the alpha set's *z* was compared with those of the null sets. 10,000 sets per null.

**Gene-level null for the continuous score.** The gene *z*-statistics were shifted circularly along genomic position within each chromosome, which keeps the LD-induced correlation between neighbouring genes, with the target set fixed (10,000 shifts).

**Lobe-stratified contrast.** Each Glasser parcel was assigned to a lobe by the Desikan–Killiany label (Desikan et al., 2006) covering most of its fsaverage5 vertices. Within each lobe containing targets, target parcels were compared with non-target parcels; the per-lobe differences were averaged with weights equal to the number of targets, and the score map was rotated with targets and lobes fixed.

**Hemisphere and donors.** All statistics were recomputed (i) on the left hemisphere only (180 parcels, 41 targets, expression re-standardised within hemisphere, left-hemisphere rotations); (ii) on parcels containing at least one AHBA sample; (iii) leaving out each donor in turn; (iv) for each donor alone; and (v) for each donor in the left hemisphere, the only hemisphere sampled in all five donors. Per-donor matrices were obtained by re-running *abagen* with the same parameters and averaging donors with missing values ignored, which reproduces the published matrix (maximum absolute difference 1.3 × 10^-7^).

**Multiple testing across all analyses.** Every *p*-value computed on the data and reported in the article or the supplementary tables was collected, and Benjamini–Hochberg FDR was applied across the full set and within families of related tests; the Benjamini–Yekutieli procedure, valid under any dependence, is also reported. Power simulations and the PC1 implementation check were excluded, since they test the method rather than the data.

**Power simulations.** For the gene-set analysis, we planted sets of 84 genes (the alpha top-100 genes present in the expression matrix) in which a given number came from the top decile of Δg and the rest at random (500 simulations per level). For the gene-level analyses, synthetic gene *z*-statistics were made by circularly shifting the real alphaCz *z*-statistics within chromosome, which removes any real association and keeps their distribution and local LD structure, and adding a component correlated ρ with Δg (300 simulations per level). The MAGMA gene-property regression was run on a subset of the synthetic data (40 runs per level). Power was the share of simulations with *p* < 0.05.

### 2.8 Reproducibility

Every pipeline stage logged its parameters (seed, parcellation version, *abagen* and package versions, MAGMA build) with a UTC time stamp to a machine-readable run log. A global seed (20260721) governed all permutations. Analyses ran under Python 3.12. The revision analyses are separate scripts that read the archived derived data and write their own results (*Data, script and code availability*).

### 2.9 Analysis history

The study was not pre-registered, and no analysis plan was time-stamped before the data were analysed. The run logs document the order in which analyses were run. On 21 July 2026, the target set and parcellation were fixed and regional expression was computed (08:45–09:08 UTC) before any gene-based statistics existed. The first enrichment run (14:01 UTC) followed the gene-based analysis by minutes and already included both scores, the full and hub target sets and the spin null. The remaining five phenotypes (15:35 UTC) and the alternative parcellations (19:52 UTC) were run the same day. The random-gene-set null, the PC1 check and the brainsmash comparison were first run on 22 July (00:17 UTC), after the spin results were known. Which score would be primary was not recorded before the gene-based results were seen, so we treat the two scores on an equal footing. All analyses in Section 2.7 were added during peer review (November–December 2026), most at the reviewers' request.

## 3. Results

### 3.1 Gene-based analysis

MAGMA tested 18,053 genes for central alpha power. One gene survived genome-wide Bonferroni and FDR correction, *PRKG2* (*p* = 4.0 × 10^-7^, *q* = 0.007), consistent with the modest sample size. The next strongest genes fall in a few loci rather than forming independent signals (Fig. 3B): *MTERF4* (*p* = 1.6 × 10^-5^), which shares a chr2q37 locus with *PASK*; *MAP3K9*, *SERPINH1* and *GIMAP8* (*p* = 1.9–3.1 × 10^-5^); and the chr3p21 cluster (*PBRM1*, *GNL3*, *SPCS1*, *GLT8D1*, *NT5DC2*; *p* = 4.3–5.7 × 10^-5^), a locus repeatedly implicated in psychiatric genetics. Their association was largely specific to central alpha among the six phenotypes (Fig. 3C).

Because only one gene passed correction, the top-100 set is a mixture of signal and noise. The proportion of null genes estimated from the gene *p*-value distribution is π0 ≈ 0.92 (Storey & Tibshirani, 2003; λ = 0.5); the 100th gene has *p* = 0.0031, so about 51 of the top 100 genes are expected under the null.

![**Gene-based genetics.** (A) MAGMA gene-based association for central alpha power (alphaCz); *PRKG2* passes Bonferroni, and the chr3p21 cluster is one of the leading sub-threshold loci. (B) Top 10 genes. (C) −log~10~ *p* of the top alphaCz genes across the six phenotypes.](figures/fig3_genetics.png)

### 3.2 Implementation checks

With the PC1 gene loadings as the gene statistic and the top-tertile PC1 regions as the target, the spin test recovered a large enrichment (target-minus-rest difference 0.74; *p*_spin = 2 × 10^-4^; Fig. 4A), confirming that the code detects a spatial effect built into the data. The self-implemented spin agreed with brainsmash surrogates for the primary alpha map (*p* = 0.022 and 0.018; Fig. 4C). Sensitivity at realistic effect sizes is reported in Section 3.8.

![**Implementation checks and the random-gene-set null.** (A) PC1 check: with the dominant expression gradient as the gene statistic, the spin test recovers a large enrichment. (B) Random-gene-set null: the alpha top-100 target-minus-rest difference lies near the centre of 10,000 random gene sets (*p*_geneset = 0.33). (C) The custom spin agrees with brainsmash surrogates.](figures/fig6_validation.png)

### 3.3 By the spin test, alpha genes are enriched in the alpha generators

In the Glasser parcellation, central alpha power showed enrichment in the 41 alpha-source regions for both scores: the continuous score at *z* = 1.98 relative to the spin null (*p*_spin = 0.022) and the top-100 score at *z* = 1.77 (*p*_spin = 0.030; Fig. 8A). The score map is weakly and diffusely patterned (Fig. 5). The prefrontal-hub subset was not significant (Supplementary Table S1).

![**Alpha transcriptomic score on the cortex.** The continuous alpha score (alphaCz) per Glasser region, tertile-binned for display, on the inflated surface; the black outline marks the 41 alpha-source regions.](figures/fig4_score_map.png)

### 3.4 The enrichment is not specific to alpha

Across the six phenotypes (Table 1; Fig. 8B,D), the theta control band was also nominally enriched for the continuous score (*p*_spin = 0.042), while occipital alpha, the natural replication of central alpha, was not (*p*_spin = 0.20). For the top-100 score, occipital alpha (*p*_spin = 0.008) and the beta control band (*p*_spin = 0.011) gave the strongest results, and delta was also nominal (*p*_spin = 0.042). The alpha peak-frequency phenotype was not significant for either score (*p*_spin = 0.13 and 0.066). After Benjamini–Hochberg correction across the 24-cell grid (6 phenotypes × 2 scores × 2 target sets), no test remained significant (minimum *q* = 0.127); restricted to the 12 cells of the full target set, the minimum *q* was 0.064.

Tested directly, alpha did not exceed the control bands. In the gene-property regression (Section 3.6), the nine differences *t*(alpha) − *t*(control) had paired-spin *p* ≥ 0.24 in model A, and in model B every difference was ≤ 0 (*p* ≥ 0.51; Supplementary Table S3). Gene *z*-statistics correlate across bands (central alpha with theta 0.26, beta 0.37 and delta 0.11), and the three control bands explain 17% of the variance of central-alpha gene *z*. Conditioning on them did not reveal an alpha-specific signal: with the control-band *z*-statistics as covariates, the gene-property test gave *p*_spin = 0.20, 0.34 and 0.28 for the three alpha phenotypes, and alpha-specific top-100 sets gave *p*_geneset = 0.51, 0.76 and 0.13 (Supplementary Table S4).

**Table 1.** Spin-test enrichment in the 41 alpha-source regions (Glasser HCP-MMP1.0), by phenotype and score. *z* is relative to the 10,000-rotation spin null; *p*_spin is one-sided (target > rest); *q* is Benjamini–Hochberg FDR across the 24-cell grid (6 phenotypes × 2 scores × 2 target sets; hub results in Supplementary Table S1).

| Score | Phenotype | Band | *z* vs null | *p*_spin | *q* (FDR) |
|---|---|---|---|---|---|
| Continuous | alphaCz | alpha power | 1.98 | 0.022 | 0.169 |
| Continuous | alphaOcc | alpha power | 0.87 | 0.203 | 0.325 |
| Continuous | peakOcc | alpha frequency | 1.16 | 0.130 | 0.283 |
| Continuous | thetaCz | control | 1.68 | 0.042 | 0.169 |
| Continuous | betaCz | control | 1.22 | 0.123 | 0.283 |
| Continuous | deltaCz | control | 0.99 | 0.168 | 0.310 |
| Top-100 | alphaCz | alpha power | 1.77 | 0.030 | 0.169 |
| Top-100 | alphaOcc | alpha power | 2.28 | 0.008 | 0.127 |
| Top-100 | peakOcc | alpha frequency | 1.72 | 0.066 | 0.227 |
| Top-100 | betaCz | control | 2.13 | 0.011 | 0.127 |
| Top-100 | deltaCz | control | 1.62 | 0.042 | 0.169 |
| Top-100 | thetaCz | control | 1.32 | 0.079 | 0.237 |

### 3.5 Against other genes, the alpha set is unremarkable

Against 10,000 random gene sets of the same size, the alpha top-100 difference (0.060) fell near the centre of the null distribution (mean 0.043; *p*_geneset = 0.33; Fig. 4B). The result did not change with stricter nulls (Supplementary Table S5). Against sets matched for gene length, SNP density and mean cortical expression, *p* = 0.61; when co-expression was also held fixed, *p* = 0.58. With each set's enrichment standardised by its own spin null, the alpha set again did not stand out (*p* = 0.35, 0.54 and 0.58 for the random, matched and co-expression-preserving nulls). The alpha genes were not more co-expressed than random genes (mean pairwise correlation 0.019, against 0.022 for random sets), and matching raised the null mean from 0.043 to 0.070: genes resembling the alpha genes in size, SNP density and expression are, if anything, more elevated in the target territory than the alpha genes themselves. Across the six phenotypes and three nulls, the lowest *p* was 0.086.

For the continuous score, a gene-level null that circularly shifts the gene *z*-statistics within chromosome gave a nominal result for central alpha (*p* = 0.034; other phenotypes 0.12–0.28). The gene-property regression, which models LD fully and conditions on gene properties, did not (*p* = 0.22; Section 3.6). Switching the differences between the two tests on one at a time (Supplementary Table S6) showed that the scale of the gene statistic and the exact form of the score did not matter. Two factors did, about equally: conditioning on mean cortical expression raised the *p*-value to 0.09–0.12, and modelling the full gene–gene LD correlation raised it to 0.08–0.09; together they gave 0.22–0.24. The nominal circular-shift result therefore reflects gene expression level and clusters of correlated neighbouring genes.

### 3.6 The spin result reflects a location baseline shared by most genes

If most genes are somewhat more expressed in the target regions than elsewhere, every gene set will appear enriched by a spin test. This is the case here (Fig. 6A). Across all 15,563 genes the mean Δg was 0.0435, the median 0.055, and 55.6% of genes had Δg > 0, within a wide distribution (5th–95th percentile −0.54 to 0.59). The whole distribution is shifted slightly, with no subset of strongly enriched genes behind the baseline, and the alpha genes sit in its middle (median percentile 52.8, IQR 24.6–77.3). The PC1–3 gene loadings explained 78% of the variance of Δg; no single gradient separated targets from rest (targets vs rest on PC1, PC2 and PC3: *z* = −1.66, −1.80 and +1.54; two-sided *p* = 0.098, 0.066 and 0.131), but together the gradients account for most of how Δg varies across genes (Supplementary Table S9). They do not account for its mean. Reconstructed from PC1–3, the expression matrix gives a mean Δg of 0.0014, 3% of the observed 0.0435, because the contributions of PC1 (−0.023) and PC2 (+0.026) cancel; equivalently, regressing Δg on the PC1–3 loadings leaves an intercept of 0.044. The offset is recovered only with 10 or more components (Supplementary Table S11).

The gene-property regression asks the question the spin test cannot: whether genes with stronger alpha association are more target-elevated than other genes. They were not (Fig. 6B,C; Table 3). For central alpha, *t* = 0.78 (*p* = 0.22; *p*_spin = 0.21); with the PC1–3 loadings as covariates, *p*_spin = 0.28. Occipital alpha and peak frequency were also null (*p*_spin = 0.38 and 0.30). The only nominal result was the delta control band (*t* = 1.66, *p*_spin = 0.033), which does not survive correction over six phenotypes (Supplementary Table S2).

![**Location baseline and gene-property regression.** (A) Δg, the target-minus-rest difference in expression, for all 15,563 genes; red ticks mark the alpha top-100 genes. The mean over all genes (dashed) is the location baseline that random gene sets reproduce. (B) Gene-property regression for central alpha (MAGMA, model A): observed *t* against 1,000 rotated target sets. (C) Gene-property *z* relative to the spin null for the six phenotypes (alpha in red), with *p*_spin above each bar.](figures/rev_fig_location_geneprop.png)

**Table 3.** Gene-level and adjusted tests for the three alpha phenotypes. Gene-property: MAGMA regression of gene *z* on Δg, model A (Section 2.7), *p* from 1,000 rotated target sets. Matched and co-expression nulls: 10,000 sets, raw statistic. Lobe-stratified: within-lobe target-minus-rest contrast; gene-property *p*_spin and random-gene-set *p*. Full results in Supplementary Tables S2–S7.

| Test | alphaCz | alphaOcc | peakOcc |
|---|---|---|---|
| Spin test, continuous score (*p*_spin) | 0.022 | 0.203 | 0.130 |
| Spin test, top-100 score (*p*_spin) | 0.030 | 0.008 | 0.066 |
| Random-gene-set null, top-100 (*p*) | 0.33 | 0.12 | 0.16 |
| Matched null (*p*) | 0.61 | 0.18 | 0.15 |
| Matched, co-expression-preserving null (*p*) | 0.58 | 0.25 | 0.18 |
| Gene-property regression, model A (*p*_spin) | 0.21 | 0.38 | 0.30 |
| Gene-property, model B (+ PC1–3) (*p*_spin) | 0.28 | 0.57 | 0.25 |
| Gene-property, conditioned on control bands (*p*_spin) | 0.20 | 0.34 | 0.28 |
| Lobe-stratified gene-property (*p*_spin) | 0.21 | 0.52 | 0.20 |
| Lobe-stratified random-gene-set null (*p*) | 0.36 | 0.09 | 0.11 |

### 3.7 The location baseline depends on the target lobes and on the donors

Comparing targets only with non-targets in the same lobe (frontal 44 targets / 83 non-targets, parietal 21/67, occipital 17/14) reduced the location baseline to 0.035 (*p*_spin = 0.11; largest within the occipital lobe). For central alpha the top-100 score was then no longer spin-significant (*p*_spin = 0.10), the continuous score was borderline (*p*_spin = 0.048), and the gene-level tests were null (Table 3; Supplementary Table S7). In the stratified gene-property regression, the delta control band reached *p*_spin = 0.003, which survives Bonferroni correction over six phenotypes (0.018) but not correction across all the tests reported (*q* = 0.26; Section 3.10). We did not predict this result, it concerns a control band, and it appears in one of several adjusted models, so we report it as exploratory and do not interpret it.

The baseline was not an interpolation artefact: it persisted in the left hemisphere alone (0.051; *p*_spin = 0.061) and in the 301 parcels holding at least one AHBA sample (0.048; *p*_spin = 0.041; 69 of 82 targets). In the left hemisphere, the only one sampled in all five donors, the alpha top-100 difference (0.032) fell below the baseline (*p*_spin = 0.21; *p*_geneset = 0.66). The spin-level result did depend on the donors (Supplementary Table S8). Leaving out donor 10021, one of the two donors with right-hemisphere samples, removed the baseline (Δg −0.007; *p*_spin = 0.66) and both nominal spin results (top-100 *p*_spin = 0.41; continuous 0.22). Analysed alone, the two bilateral donors disagreed: the baseline was present in donor 10021 (0.063; *p*_spin = 0.044) and absent in donor 9861 (−0.013; *p*_spin = 0.70). In the left hemisphere, where all five donors have samples, the donors disagreed in sign: the baseline was 0.008, 0.039, −0.028, −0.025 and 0.128 for donors 9861, 10021, 12876, 14380 and 15697, and only the last was nominally significant (*p*_spin = 0.031; Supplementary Table S11). The offset is therefore of uncertain, possibly donor-specific origin; the data do not establish it as a property of the target regions. The random-gene-set result was stable in every variant (*p*_geneset 0.26–0.40).

### 3.8 Sensitivity: what effects the study could detect

Planted gene sets show what the gene-set analysis could detect (Fig. 7A; Supplementary Table S10). With no planted signal, the random-gene-set null rejected at close to the nominal rate (6.4%), whereas the spin test rejected for 30% of random gene sets: in this territory a spin test alone does not test whether a gene set is special. The random-gene-set null reached 80% power when the set's mean Δg exceeded the location baseline by about 0.09, which corresponds to roughly 13 of 84 genes being strongly target-enriched. The observed excess for central alpha was 0.017, about two such genes' worth.

For the gene-level analyses (Fig. 7B), the circular-shift null and the gene-property regression reached 80% power at ρ ≈ 0.025–0.03 between gene *z* and Δg, and MAGMA itself behaved the same way (power 0.65 at ρ = 0.02 and 1.00 at ρ = 0.04). The observed correlation for central alpha before any covariate adjustment was ρ = 0.018, where power is about 60%. A weak gene-level association of that size therefore cannot be excluded; it becomes smaller once mean expression and LD are modelled (Section 3.5). Associations of ρ ≥ 0.03, or gene sets with at least ~15% strongly target-enriched genes, would very likely have been detected.

![**Power simulations.** (A) Planted top-100 gene sets: share of simulations with *p* < 0.05 against the set's mean Δg above the location baseline (numbers on top: planted genes, of 84, from the top decile of Δg). The spin test alone rejects for 30% of sets with no planted signal. (B) Synthetic gene *z*-statistics with a component correlated ρ with Δg: power of the continuous score (spin and gene-level nulls), of the gene-property regression and of MAGMA (black diamonds). Dotted red lines: observed values for central alpha.](figures/rev_fig_power.png)

### 3.9 Parcellation

For the primary phenotype, the continuous-score enrichment was positive in all three parcellations (*z* between 1.5 and 2.0), but nominally significant only in the native Glasser space (Table 2; Fig. 8C). Coarsening to Schaefer-100, closer to the spatial resolution of MEG source reconstruction, did not strengthen it (*p*_spin = 0.071); Yan-600 gave a similar trend (*p*_spin = 0.058). The top-100 score was significant only in the Glasser parcellation.

![**Enrichment, specificity and robustness under the spin test.** (A) Primary alphaCz enrichment against the spin null (both scores). (B) Spin *p* across the six phenotypes (alpha in colour, controls in grey; dashed line *p* = 0.05). (C) Parcellation sensitivity. (D) Enrichment *z* vs null across phenotypes and scores.](figures/fig5_enrichment.png)

**Table 2.** Parcellation sensitivity for central alpha power (alphaCz). Target counts reflect the parcels overlapping the Glasser alpha-source set.

| Parcellation | Parcels | Targets | Score | *z* vs null | *p*_spin |
|---|---|---|---|---|---|
| Schaefer-100 | 100 | 31 | Continuous | 1.53 | 0.071 |
| Schaefer-100 | 100 | 31 | Top-100 | 1.19 | 0.115 |
| **Glasser-360** | 360 | 82 | **Continuous** | **1.98** | **0.022** |
| **Glasser-360** | 360 | 82 | **Top-100** | **1.77** | **0.030** |
| Yan-600 | 600 | 180 | Continuous | 1.64 | 0.058 |
| Yan-600 | 600 | 180 | Top-100 | 0.94 | 0.200 |

### 3.10 Multiple testing across all analyses

Counting every *p*-value computed on the data and reported here or in the supplementary tables gives 232 tests, of which 41 have *p* < 0.05 (11.6 expected if all null hypotheses were true). None survives Benjamini–Hochberg correction across the full set (minimum *q* = 0.26; Benjamini–Yekutieli: all *q* = 1), and within families of related tests the smallest *q* is 0.09 (Supplementary Table S12). The nominal results are not spread evenly. Among the 127 gene-level tests, which compare the alpha genes with other genes, 8 are nominal against 6.4 expected by chance: six are variants of the delta gene-property regression and two are the gene-level nulls (circular shift and label permutation) for the central-alpha continuous score (Section 3.5). Among the 67 tests of a spatial null on a score map, 22 are nominal against 3.4 expected, 6 of the 20 tests on the all-gene baseline map, and 5 of the 18 variants in the decomposition of the continuous-score test (Section 3.5). The excess of nominal results is in the tests that pick up the location offset, as the simulations predict (Section 3.8).

## 4. Discussion

We asked whether genes associated with EEG alpha power are more highly expressed in the cortical generators of the alpha rhythm than elsewhere, and more so than genes for other bands. We found no evidence that they are. A spin test supports enrichment for one alpha phenotype in one parcellation, but the alpha genes are no different from random or matched genes in the same territory, show no association in a gene-property regression with a spatial null, do not exceed the control bands in direct contrasts, and do not survive correction for multiple tests.

### 4.1 What the spin test does and does not show

A spin test asks whether a brain map overlaps the target regions more than its spatial smoothness allows. Here the answer was yes, and a second spatial null agreed. But the gene-level analyses show what the overlap consists of: most genes are slightly more expressed in the target regions than in the rest of cortex. The main expression gradients do not explain this offset, and it varies in sign across AHBA donors, so it may be a property of particular donors rather than of the target regions. Whatever its origin, any gene set inherits it. In this territory the spin test rejected for 30% of random gene sets, so a spin-significant result here says little about the genes.

Co-expression does not account for it. Co-expression within a gene set inflates nulls that permute genes (Fulcher et al., 2021); a spin test keeps the set fixed and so preserves its co-expression. The alpha genes were in fact not more co-expressed than random genes, and holding co-expression fixed did not change the result. Spatial and gene-level nulls answer different questions, as Wei et al. (2022) and Cao et al. (2024) have shown with simulations, and two spatial nulls agreeing only shows that the spatial correction is stable. Enrichment claims need a competitive gene-level test as well. The gene-property regression with a spatial null on its coefficient, proposed by a reviewer of this paper, separates the two in a single model: it asks whether genes with stronger trait association are more target-elevated than other genes, and whether that holds for this target set more than for rotated ones.

### 4.2 What bounds the null result

**Power.** The ENIGMA-EEG GWAS is modest by current standards, and only one gene passed genome-wide correction. The simulations put numbers on what this means. The study would very likely have detected a gene-level association of ρ ≥ 0.03 between gene *z* and Δg, or a gene set in which about 15% of genes were strongly target-enriched. A weaker association, of the size seen for central alpha before adjustment (ρ = 0.018), could have been missed. The result therefore excludes a moderate regional concentration of alpha genetics; it cannot exclude a weak one.

**Shared genetics of EEG bands.** Band-limited powers are genetically correlated (Smit et al., 2018), and here the gene statistics of central alpha correlate 0.11–0.37 with those of the control bands. Conditioning on the control bands did not reveal an alpha-specific signal. To the extent that any EEG-power genetics is over-represented in this territory, it is not specific to alpha. The strongest single result, in an adjusted model, concerned delta; it was not predicted and does not survive correction across all tests.

**Spatial resolution of the target.** The alpha sources were localised with MEG minimum-norm estimation, whose point-spread is on the order of centimetres, so the "alpha-source" label of a fine parcel is uncertain. This mismatch with parcel-level expression biases a localised contrast toward the null. Coarsening the parcellation toward MEG resolution, which should recover a blurred signal, did not (Schaefer-100 was weaker than Glasser-360), arguing against a large effect hidden by resolution. Other inverse methods share centimetre-scale point-spread, and beamformers suppress the coherent sources at issue here.

**The phenotype mixes periodic and aperiodic activity.** ENIGMA-EEG band power is the mean spectral power in a fixed window and does not separate oscillatory power from the aperiodic 1/f background, whose offset and exponent index excitation/inhibition balance (Gao et al., 2017) and which spectral parametrisation was developed to isolate (Donoghue et al., 2020). Part of the alpha-power association signal may therefore reflect aperiodic rather than oscillatory variation; a GWAS association between *GABRA2* and beta power (Hodgkinson et al., 2010) fits this possibility, given the role of GABAergic signalling in the aperiodic exponent.

**Strengths.** To our knowledge this is the first application of imaging transcriptomics to the GWAS of an EEG trait. The target regions are defined natively in the analysis parcellation, and specificity, gene-level nulls, location confounds, donors, hemispheres and parcellations are all reported, together with the effect sizes the design could detect. For closed-loop EEG–TMS, which targets the same generators, the result gives no support for choosing targets by the regional expression of alpha-associated genes.

## 5. Limitations

Beyond the bounds above: (i) The AHBA comprises six donors, of which we used five; only two have right-hemisphere samples, the spin-level result depended on one of them, and the location offset differed in sign across donors, so regional estimates carry substantial uncertainty. (ii) The genetic phenotypes are scalp EEG band power, while the generators were localised with MEG, which is relatively insensitive to radial sources; the MEG generators are an imperfect proxy for the sources of the genotyped EEG signal. (iii) The 41 alpha sources are a curated selection designed for broad coverage, not an exhaustive generator map, and their large frontal contingent may partly reflect connectivity hubs. (iv) The origin of the location baseline is uncertain: it is not carried by the main expression gradients and may be donor-specific. The lobe-stratified and gene-property analyses address it but do not remove every possible location confound. (v) The matched nulls match on gene length, SNP density and mean expression; other gene properties could matter. (vi) The power simulations assume a linear relation between gene association and Δg, and a planted signal drawn from the most target-enriched genes; other forms of signal could be detected with different power. (vii) The study was not pre-registered; the gene-level nulls were first run after the spin results were known, and most analyses were added during review (Section 2.9). With 232 tests reported, nominal results are expected by chance; none survives correction across the full set (Section 3.10). (viii) Regional expression is correlated with function but does not license mechanistic claims, and the analysis is restricted to cortex and to common variants tagged by the reference panel.

## 6. Future directions: an aperiodic-component GWAS

The most direct next step is to repeat this pipeline with gene-based statistics from a GWAS of the aperiodic exponent and offset rather than band power. This phenotype has a clearer molecular interpretation (excitation/inhibition balance, with GABAergic and glutamatergic receptor genes as natural candidates). Resting EEG band power is highly heritable (Smit et al., 2005) and partly reflects the aperiodic component, which is consistent with a heritable aperiodic contribution, although the heritability of the aperiodic component itself has not, to our knowledge, been estimated by twin or family designs. And it follows a graded sensorimotor-to-association topography that may align with the main transcriptomic gradients of the AHBA.

To our knowledge, no GWAS of aperiodic parameters with public summary statistics exists. ENIGMA-EEG member cohorts keep their raw EEG and genotypes locally and contribute only summary statistics, so this would require either an aperiodic-parameter sub-study within the working group, in which cohorts run a shared spectral-parametrisation pipeline, or a smaller proof-of-concept in a single cohort with resting EEG and genotypes under controlled access (e.g., COGA via dbGaP). The pipeline described here does not depend on the phenotype after the MAGMA step (Fig. 1) and would take aperiodic gene-based statistics without modification. Any such analysis should report gene-level tests alongside the spatial null from the start.

## 7. Conclusion

We found no evidence that genes associated with EEG alpha power are regionally concentrated, in transcriptomic terms, in the cortical generators of the alpha rhythm. A spin test suggested enrichment, but the alpha genes did not differ from random or matched genes in the same territory, showed no association in a gene-property regression with a spatial null, and did not exceed the control bands. The spin-significant result came from a small elevation of expression in the target regions that most genes share, of uncertain and possibly donor-specific origin. Detecting a weak true signal, if one exists, would need a larger EEG GWAS, generator maps at a resolution closer to that of transcriptomic parcellations, and phenotypes that separate periodic from aperiodic activity.

A spin test can tell whether a brain map is spatially unusual; it cannot tell whether a gene set is. In territories where most genes are slightly elevated, it will flag almost any gene set. Enrichment claims in imaging transcriptomics should report a competitive gene-level test, such as a gene-property regression with a spatial null on its coefficient or matched gene-set nulls, alongside the spatial null.

---

## Ethics statement

This study analysed only publicly available secondary data: GWAS summary statistics from the ENIGMA-EEG working group, which are aggregate statistics with no individual-level information; post-mortem gene-expression data from the Allen Human Brain Atlas, collected by the Allen Institute with informed consent from next of kin under its own ethical approvals (Hawrylycz et al., 2012); and the open-access 1000 Genomes reference panel (1000 Genomes Project Consortium, 2015). No human participants were recruited, and no individual-level or identifiable data were accessed. Anonymous and aggregate data are not personal data under the EU General Data Protection Regulation (Regulation (EU) 2016/679, Article 4(1) and Recital 26), so the Regulation does not apply to them. As no participants were involved and no personal data were processed, review by an ethics committee was not required.

## Data, script and code availability

Analysis code, derived results (gene-level statistics, region × gene expression, enrichment tables, run logs) and the revision analyses (scripts, result tables and figures) are openly available under an MIT licence at Zenodo (Schenetti, 2026; https://doi.org/10.5281/zenodo.21514560) and mirrored at https://github.com/Jacoposchenetti/Neurogenetics. Raw data are not redistributed and must be obtained from their sources under the applicable terms: ENIGMA-EEG summary statistics (ENIGMA-EEG working group), the Allen Human Brain Atlas (via *abagen*), and the 1000 Genomes / MAGMA reference files (CTG lab). Parameters, seeds and software versions are recorded in the run logs, and every figure and reported value can be regenerated from the archived code.

## Supplementary information

Supplementary Tables S1–S12 (prefrontal-hub subset; gene-property regression; alpha–control contrasts; conditioning on the other bands; random, matched and co-expression-preserving gene-set nulls; gene-level null for the continuous score and its decomposition; lobe-stratified contrast; hemisphere, sampling and donor robustness; location baseline and gradients; power simulations; origin of the location baseline; all tests with FDR) are available in the Zenodo archive (Schenetti, 2026), file `revision/supplementary.md`, with the underlying result files in machine-readable form (CSV, JSON).

## Author contributions

J.S. is the sole author and was responsible for conceptualisation, methodology, formal analysis, software, visualisation and writing.

## Funding

This research received no external funding.

## Conflict of interest disclosure

The authors declare they have no conflict of interest relating to the content of this article.

## References

1. Alexander-Bloch, A. F., Shou, H., Liu, S., Satterthwaite, T. D., Glahn, D. C., Shinohara, R. T., Vandekar, S. N., & Raznahan, A. (2018). On testing for spatial correspondence between maps of human brain structure and function. *NeuroImage*, 178, 540–551.
2. Arnatkeviciute, A., Fulcher, B. D., & Fornito, A. (2019). A practical guide to linking brain-wide gene expression and neuroimaging data. *NeuroImage*, 189, 353–367.
3. Benjamini, Y., & Hochberg, Y. (1995). Controlling the false discovery rate: A practical and powerful approach to multiple testing. *Journal of the Royal Statistical Society: Series B (Methodological)*, 57(1), 289–300.
4. Burt, J. B., Helmer, M., Shinn, M., Anticevic, A., & Murray, J. D. (2020). Generative modeling of brain maps with spatial autocorrelation. *NeuroImage*, 220, 117038.
5. Cao, Z., Zhan, G., Qin, J., et al., & Garavan, H. (2024). Unraveling the molecular relevance of brain phenotypes: A comparative analysis of null models and test statistics. *NeuroImage*, 293, 120622. https://doi.org/10.1016/j.neuroimage.2024.120622
6. de Leeuw, C. A., Mooij, J. M., Heskes, T., & Posthuma, D. (2015). MAGMA: Generalized gene-set analysis of GWAS data. *PLoS Computational Biology*, 11(4), e1004219.
7. Desikan, R. S., Ségonne, F., Fischl, B., Quinn, B. T., Dickerson, B. C., Blacker, D., et al. (2006). An automated labeling system for subdividing the human cerebral cortex on MRI scans into gyral based regions of interest. *NeuroImage*, 31(3), 968–980.
8. Donoghue, T., Haller, M., Peterson, E. J., Varma, P., Sebastian, P., Gao, R., Noto, T., Lara, A. H., Wallis, J. D., Knight, R. T., Shestyuk, A., & Voytek, B. (2020). Parameterizing neural power spectra into periodic and aperiodic components. *Nature Neuroscience*, 23(12), 1655–1665.
9. Fornito, A., Arnatkeviciute, A., & Fulcher, B. D. (2019). Bridging the gap between connectome and transcriptome. *Trends in Cognitive Sciences*, 23(1), 34–50.
10. Fulcher, B. D., Arnatkeviciute, A., & Fornito, A. (2021). Overcoming false-positive gene-category enrichment in the analysis of spatially resolved transcriptomic brain atlas data. *Nature Communications*, 12(1), 2669. https://doi.org/10.1038/s41467-021-22862-1
11. Gao, R., Peterson, E. J., & Voytek, B. (2017). Inferring synaptic excitation/inhibition balance from field potentials. *NeuroImage*, 158, 70–78.
12. Glasser, M. F., Sotiropoulos, S. N., Wilson, J. A., Coalson, T. S., Fischl, B., Andersson, J. L., Xu, J., Jbabdi, S., Webster, M., Polimeni, J. R., Van Essen, D. C., & Jenkinson, M. (2013). The minimal preprocessing pipelines for the Human Connectome Project. *NeuroImage*, 80, 105–124.
13. Glasser, M. F., Coalson, T. S., Robinson, E. C., Hacker, C. D., Harwell, J., Yacoub, E., Ugurbil, K., Andersson, J., Beckmann, C. F., Jenkinson, M., Smith, S. M., & Van Essen, D. C. (2016). A multi-modal parcellation of human cerebral cortex. *Nature*, 536(7615), 171–178.
14. Hawrylycz, M. J., Lein, E. S., Guillozet-Bongaarts, A. L., et al. (2012). An anatomically comprehensive atlas of the adult human brain transcriptome. *Nature*, 489(7416), 391–399.
15. Hawrylycz, M., Miller, J. A., Menon, V., Feng, D., Dolbeare, T., Guillozet-Bongaarts, A. L., et al. (2015). Canonical genetic signatures of the adult human brain. *Nature Neuroscience*, 18(12), 1832–1844.
16. Hodgkinson, C. A., Enoch, M.-A., Srivastava, V., Cummins-Oman, J. S., Ferrier, C., Iarikova, P., Sankararaman, S., Yamini, G., Yuan, Q., Zhou, Z., Albaugh, B., White, K. V., Shen, P.-H., & Goldman, D. (2010). Genome-wide association identifies candidate genes that influence the human electroencephalogram. *Proceedings of the National Academy of Sciences*, 107(19), 8695–8700.
17. Li, J., Seidlitz, J., Suckling, J., et al., Liao, W., & Chen, H. (2021). Cortical structural differences in major depressive disorder correlate with cell type-specific transcriptional signatures. *Nature Communications*, 12, 1647. https://doi.org/10.1038/s41467-021-21943-5
18. Liu, Z.-Q., Bazinet, V., Hansen, J. Y., Milisav, F., Luppi, A. I., Ceballos, E. G., Farahani, A., Suárez, L. E., Shafiei, G., Markello, R. D., & Mišić, B. (2025). netneurotools: A trainee-oriented approach to network neuroscience. *bioRxiv*. https://doi.org/10.1101/2025.09.09.675160
19. Markello, R. D., Arnatkeviciute, A., Poline, J.-B., Fulcher, B. D., Fornito, A., & Mišić, B. (2021). Standardizing workflows in imaging transcriptomics with the abagen toolbox. *eLife*, 10, e72129.
20. Markello, R. D., & Mišić, B. (2021). Comparing spatial null models for brain maps. *NeuroImage*, 236, 118052.
21. Schaefer, A., Kong, R., Gordon, E. M., Laumann, T. O., Zuo, X.-N., Holmes, A. J., Eickhoff, S. B., & Yeo, B. T. T. (2018). Local-global parcellation of the human cerebral cortex from intrinsic functional connectivity MRI. *Cerebral Cortex*, 28(9), 3095–3114.
22. Schenetti, J. (2026). *Neurogenetics: imaging transcriptomics of EEG alpha-power genetics, code, derived data and revision analyses* (Version 1.2.0) [Software and data]. Zenodo. https://doi.org/10.5281/zenodo.21514560
23. Smit, D. J. A., Posthuma, D., Boomsma, D. I., & de Geus, E. J. C. (2005). Heritability of background EEG across the power spectrum. *Psychophysiology*, 42(6), 691–697.
24. Smit, D. J. A., et al. (2018). Genome-wide association analysis links multiple psychiatric liability genes to oscillatory brain activity. *Human Brain Mapping*, 39(11), 4183–4195.
25. Storey, J. D., & Tibshirani, R. (2003). Statistical significance for genomewide studies. *Proceedings of the National Academy of Sciences*, 100(16), 9440–9445.
26. Tabarelli, D., Brancaccio, A., Zrenner, C., & Belardinelli, P. (2022). Functional connectivity states of alpha rhythm sources in the human cortex at rest: Implications for real-time brain state dependent EEG-TMS. *Brain Sciences*, 12(3), 348.
27. The 1000 Genomes Project Consortium. (2015). A global reference for human genetic variation. *Nature*, 526(7571), 68–74.
28. Van Essen, D. C., Ugurbil, K., Auerbach, E., Barch, D., Behrens, T. E. J., Bucholz, R., Chang, A., Chen, L., Corbetta, M., Curtiss, S. W., et al. (2012). The Human Connectome Project: A data acquisition perspective. *NeuroImage*, 62(4), 2222–2231.
29. Watanabe, K., Taskesen, E., van Bochoven, A., & Posthuma, D. (2017). Functional mapping and annotation of genetic associations with FUMA. *Nature Communications*, 8, 1826.
30. Wei, Y., de Lange, S. C., Pijnenburg, R., Scholtens, L. H., Ardesch, D. J., Watanabe, K., Posthuma, D., & van den Heuvel, M. P. (2022). Statistical testing in transcriptomic-neuroimaging studies: A how-to and evaluation of methods assessing spatial and gene specificity. *Human Brain Mapping*, 43(3), 885–901.
31. Yan, X., Kong, R., Xue, A., et al. (2023). Homotopic local-global parcellation of the human cerebral cortex from resting-state functional connectivity. *NeuroImage*, 273, 120010.
