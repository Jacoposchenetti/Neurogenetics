# Neurogenetics: imaging transcriptomics of EEG alpha-power genetics in the cortical alpha generators

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.21514560.svg)](https://doi.org/10.5281/zenodo.21514560)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

Code and derived results for the study:

> **A spin-test enrichment that gene-level nulls reverse: no evidence for a regional
> transcriptomic signature of EEG alpha-power genetics**

The manuscript is in [`paper/manuscript.pdf`](paper/manuscript.pdf) (source:
`paper/manuscript.md`, `paper/manuscript.tex`). This is the version revised after the
second round of review at PCI Neuroscience (December 2026); the analyses added in
revision are in [`revision/`](revision/README.md). The first preprint version
(v1.0.0, July 2026) had the title *A significant enrichment that is not: spatial
nulls, co-expression, and the imaging transcriptomics of EEG alpha-power genetics*.

## What this study does

It asks two questions at once.

**Substantive:** are genes associated with EEG alpha power expressed more highly in
the 41 cortical generators of the alpha rhythm (Tabarelli et al., 2022) than in the
rest of cortex, and is any such enrichment *specific* to the alpha band?

**Methodological:** does an enrichment that passes the spin test also pass tests
that compare the alpha genes with other genes in the same territory?

Pipeline: ENIGMA-EEG GWAS summary statistics → MAGMA gene-based analysis → Allen
Human Brain Atlas regional expression (`abagen`) → enrichment tested against a
spatial (spin) null and against gene-level tests (random, matched and
co-expression-preserving gene-set nulls; a MAGMA gene-property regression with a
spatial null on its coefficient), across 6 phenotypes and 3 parcellations.

**Result.** By the spin test alone the hypothesis appears supported
(*p*_spin = 0.022), and an independent surrogate model agrees. No gene-level test
supports it: the alpha genes do not differ from random gene sets (*p* = 0.33), from
sets matched for gene length, SNP density and mean expression (*p* = 0.61), or from
co-expression-matched sets (*p* = 0.58), and the gene-property regression is null
(*p*_spin = 0.21). The spin result comes from a small elevation of expression in the
target regions that most genes share, of uncertain and possibly donor-specific origin;
in this territory the spin test rejects for 30% of random gene sets. Of 232 tests
reported, none survives FDR correction across the full set.
Enrichment claims should report a competitive gene-level test alongside the spatial
null.

---

## Repository layout

```
config.yaml              single source of all analysis parameters (seeds, atlases, thresholds)
requirements.txt         pinned Python environment
scripts/                 analysis pipeline (numbered in execution order)
data/raw/                GWAS summary statistics  (NOT redistributed - see below)
data/reference/          MAGMA binary, 1000G panel, atlases (NOT redistributed)
data/derived/            gene-level statistics and gene sets produced by the pipeline
results/tables/          MAGMA output, enrichment statistics
results/figures/         intermediate figures produced by the analysis scripts
results/logs/            per-run JSON logs (parameters, seeds, package versions)
paper/                   manuscript + publication figures
paper/figures/           final figures and shared plotting style
revision/                analyses added in peer review (PCI Neuro, rounds 1-2): scripts,
                         results, figures, supplementary tables
docs/methods_notes.md    methodological decisions and rationale
```

## Requirements

- **Python 3.12.** The neuroimaging stack does not provide wheels for 3.13+; 3.12 is
  required. Verified on Windows 11, but nothing is platform-specific except the
  MAGMA binary.
- **MAGMA v1.10** (external C binary, not pip-installable).
- ~10 GB free disk (Allen Human Brain Atlas cache ~6.4 GB, 1000G reference panel ~3.6 GB).

```bash
# Linux/macOS:
python3.12 -m venv venv && source venv/bin/activate
# Windows (the py launcher; `python3.12` is not a valid command there):
py -3.12 -m venv venv && venv\Scripts\activate

pip install -r requirements.txt
```

Two notes on the environment, both already reflected in `requirements.txt`:

- `abagen` is installed from GitHub, not PyPI: the released 0.1.3 calls
  `DataFrame.set_axis(..., inplace=)`, removed in pandas 2, and crashes.
- `setuptools<81` is pinned because `abagen` still imports `pkg_resources`.

---

## Data you must obtain yourself

Raw data are **not redistributed** here — they carry their own licences and access
agreements. Only derived results are versioned. Each folder has a README with the
exact instructions.

| Data | Source | Access | Goes in |
|---|---|---|---|
| ENIGMA-EEG GWAS summary statistics | ENIGMA-EEG working group | application form, reviewed ~5 business days | `data/raw/` |
| MAGMA v1.10 binary + NCBI37.3 gene locations + 1000G EUR panel | CTG lab (`cncr.nl/research/magma/`) | public download | `data/reference/` |
| Allen Human Brain Atlas microarray | Allen Institute | downloaded automatically by `abagen` on first run (~6.4 GB, cached) | (cache) |
| Glasser HCP-MMP1.0, Schaefer-100 | fetched automatically by `netneurotools` | public | (cache) |
| Yan-600 homotopic parcellation (`lh/rh.600Parcels_Kong2022_17Networks.annot`, fsaverage5 — **rename to `yan600_{lh,rh}.annot`**) | CBIG repository (`ThomasYeoLab/CBIG`) | public download, [exact commands here](data/reference/README.md#yan-600-homotopic-parcellation-phase-6) | `data/reference/` |

Expected filenames are documented in [`data/raw/README.md`](data/raw/README.md) and
[`data/reference/README.md`](data/reference/README.md).

**Genome build:** the ENIGMA-EEG statistics are GRCh37/hg19 (verified: rs3094315 at
chr1:752,566), matching the Build-37 gene locations and the 1000G panel — no
liftOver is required. If you substitute another GWAS, check this first.

---

## Reproducing the analysis

All parameters live in `config.yaml`; the scripts read from it, so the pipeline is
reproduced by running them in order. Every script writes a JSON log to
`results/logs/` recording its parameters, the random seed and installed package
versions.

```bash
# 1. Gene-based association (per phenotype). Requires MAGMA + reference panel.
#    ~80 min per phenotype; run for all six.
python scripts/01_gene_based_magma.py   --pheno alphaCz
python scripts/01_postprocess_magma.py  --pheno alphaCz     # -> gene sets, gene-level Z
#    repeat for: alphaOcc  peakOcc  thetaCz  betaCz  deltaCz

# 2. Target region set: the 41 Tabarelli alpha-source ROIs in Glasser space
python scripts/02_roi_mapping.py

# 2b. Resample the Glasser atlas from fsLR32k to fsaverage5 (abagen's sample space)
python scripts/make_glasser_fsaverage5.py

# 3. Regional gene expression from the Allen Human Brain Atlas
#    First run downloads the AHBA (~6.4 GB, cached afterwards).
python scripts/03_abagen_expression.py --atlas glasser

# 4. Primary spatial enrichment test (spin null, 10,000 rotations)
python scripts/04_spin_test_enrichment.py --pheno alphaCz

# 5. Specificity across all phenotypes + FDR over the full grid
python scripts/05_sensitivity.py

# 6. Parcellation sensitivity
python scripts/06_parcellation_sensitivity.py --parc schaefer100 --pheno alphaCz
python scripts/06_parcellation_sensitivity.py --parc yan600      --pheno alphaCz

# 7. Method-validation analyses (positive control, gene-set null, surrogate check)
python scripts/07_method_validation.py

# 8. Figures  (written into paper/figures/, overwriting the versioned PNGs)
python scripts/08_figures_brain.py     # surface figures     (Fig 2, Fig 4)
python scripts/09_figures_stats.py     # statistical figures (Fig 1, 3, 5, 6)
```

**Starting from the committed results (no restricted data).** Only step 1
(`scripts/01_*`) needs the ENIGMA-EEG statistics, the MAGMA binary and the 1000G
panel. The gene-level statistics they produce are versioned here
(`data/derived/*_geneZ.csv`, the gene sets, `results/tables/*_genes_ranked.csv`),
so steps 2b–8 reproduce every number and figure in the manuscript from a plain
clone — the only inputs still needed are the AHBA (auto-downloaded by `abagen`),
Schaefer-100 (auto-fetched) and Yan-600 (one public download, see the table above).

`scripts/enrichment_lib.py` holds the shared machinery (parcel centroids, spin
generation, the two alpha scores, the spin p-value) used by steps 4–7; `scripts/utils.py`
handles config loading and run logging.

### Determinism

A single seed (`config.yaml: seed`) governs every permutation. Spin permutations are
generated on first use and cached to `results/derived/` (created automatically; the
`.npy` caches are git-ignored, so a fresh clone regenerates them from the seed), then
reused, so repeated runs give identical numbers. Re-running the pipeline from scratch
reproduces every value in the manuscript tables and figures.

---

## Rebuilding the manuscript

The manuscript is written in Markdown and converted to LaTeX, then compiled to PDF:

```bash
cd paper
pandoc manuscript.md -s -V papersize=letter -V geometry:margin=1in \
       -V fontsize=11pt -V colorlinks=true -H pdf-header.tex -o manuscript.tex
tectonic -X compile manuscript.tex
```

Requires [pandoc](https://pandoc.org) and [tectonic](https://tectonic-typesetting.github.io).
Figure paths in `manuscript.md` are relative to `paper/`, so run the commands from
inside that directory.

---

## Key methodological points

- **Parcellation.** Glasser HCP-MMP1.0 is the primary atlas because the alpha sources
  are natively defined in it, making the region mapping one-to-one and avoiding a
  subjective region translation. Schaefer-100 and Yan-600 are sensitivity analyses,
  with the target set re-mapped by fsaverage5 surface overlap (≥50% of a parcel's
  cortical vertices).
- **Two enrichment scores.** A threshold-free *continuous* score (rank correlation
  between a region's expression profile and the genome-wide gene-level statistics)
  and a *top-100* gene-set composite. Only one gene survives genome-wide correction,
  so about half of the top-100 genes are expected to be noise.
- **Spatial null.** Enrichment is tested against sphere-rotation (spin) permutations
  of parcel centroids on fsaverage5, implemented in `enrichment_lib.gen_spins` because
  the spin generator was removed from the installed `netneurotools` version. It is
  cross-checked against `brainsmash` surrogate maps.
- **Gene-level nulls.** The spin test permutes space, never genes, so it cannot tell
  whether a gene set differs from other genes. The top-100 result is tested against
  10,000 random gene sets of the same size (the *random-gene-set null*), and in
  revision against matched and co-expression-preserving sets and a MAGMA
  gene-property regression with a spatial null (see `revision/`).
- **AHBA donors.** Five of six donors are used; donor 15496 was unavailable at source
  (the Allen file returns HTTP 404). Set `config.yaml: abagen.donors` back to all six
  if it is restored.

Further rationale is in [`docs/methods_notes.md`](docs/methods_notes.md).

## Citation

If you use this code, please cite the archived release:

> Schenetti, J. (2026). *Neurogenetics: analysis code and derived results for an
> imaging-transcriptomics test of EEG alpha-power genetics* (v1.2.0) [Software].
> Zenodo. https://doi.org/10.5281/zenodo.21514560

together with the manuscript and the underlying resources:
ENIGMA-EEG (Smit et al., 2018), the Allen Human Brain Atlas (Hawrylycz et al., 2012),
`abagen` (Markello et al., 2021), MAGMA (de Leeuw et al., 2015), and the parcellations
(Glasser et al., 2016; Schaefer et al., 2018; Yan et al., 2023). Full references are
in the manuscript.

## Licence

Code is released under the MIT Licence (see `LICENSE`). Raw GWAS, AHBA and reference
panel data remain under their original terms and are not redistributed here.
