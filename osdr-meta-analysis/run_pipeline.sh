#!/usr/bin/env bash
# Runs the analysis from the downloaded files to the meta-analysis tables, one step after the other.
# PYTHON and RSCRIPT name the interpreters of the two environments in envs/ (default: python,
# Rscript on PATH); PARALLEL is the number of models and fgsea runs fitted at the same time.
set -euo pipefail
cd "$(dirname "$0")"
PYTHON="${PYTHON:-python}"
PARALLEL="${PARALLEL:-4}"

$PYTHON scripts/differential-expression/prepare_model_inputs.py
$PYTHON scripts/differential-expression/run_models.py --parallel "$PARALLEL"
$PYTHON scripts/ranked-lists/organism_gene_sets.py
$PYTHON scripts/ranked-lists/make_ranked_lists.py
$PYTHON scripts/ranked-lists/make_ranked_lists.py --comparisons protein-comparisons.tsv --name ranked-lists-proteins
$PYTHON scripts/enrichment/run_fgsea.py --parallel "$PARALLEL"
$PYTHON scripts/enrichment/run_fgsea.py --comparisons protein-comparisons.tsv --ranked-lists ranked-lists-proteins \
    --name fgsea-proteins --min-fraction 0 --collection custom curated mitocarta --parallel "$PARALLEL"
$PYTHON scripts/enrichment/nuclear_oxphos_subunits.py --parallel "$PARALLEL"
for step in mouse_spaceflight dose_association mitochondrial_elements mouse_study_arms human_studies \
            across_species mitocarta_pathways gene_level rna_protein; do
    $PYTHON scripts/meta-analysis/$step.py
done
