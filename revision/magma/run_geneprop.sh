#!/bin/bash
# MAGMA gene-property analysis for all phenotypes: observed + spin null, models A and B.
# Run from this folder after scripts/r1_location_diagnostics.py has written the covariate files.
# Needs results/tables/magma/<pheno>.genes.raw from the Tier-2 pipeline (scripts/01_gene_based_magma.py)
# and the MAGMA binary (default data/reference/magma.exe; override with MAGMA_BIN).
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
MAGMA="${MAGMA_BIN:-$ROOT/data/reference/magma.exe}"
for ph in alphaCz alphaOcc peakOcc thetaCz betaCz deltaCz; do
  RAW="$ROOT/results/tables/magma/$ph.genes.raw"
  "$MAGMA" --gene-results "$RAW" --gene-covar covar_A.txt    --model condition-hide=avg_expr direction=pos             --out obsA_$ph  > /dev/null 2>&1
  "$MAGMA" --gene-results "$RAW" --gene-covar covar_B.txt    --model condition-hide=avg_expr,pc1,pc2,pc3 direction=pos --out obsB_$ph  > /dev/null 2>&1
  "$MAGMA" --gene-results "$RAW" --gene-covar covar_spin.txt --model condition-hide=avg_expr direction=pos             --out spinA_$ph > /dev/null 2>&1
  "$MAGMA" --gene-results "$RAW" --gene-covar covar_spin.txt --model condition-hide=avg_expr,pc1,pc2,pc3 direction=pos --out spinB_$ph > /dev/null 2>&1
  echo "done $ph"
done
