# OSDR transcriptomic meta-analysis

**Paper sections:** Dataset identification, selection, and metadata harmonization; differential expression analysis; gene set enrichment analysis; meta-analysis
**Figures:** 1, 2, 3, 4, 5, 9, 10 and the related supplementary figures

## What this folder does

It takes the processed files of 169 studies of the NASA Open Science Data Repository (OSDR), produces one fgsea result per comparison and gene set, and combines these results across comparisons and studies. A comparison is an exposed group A (spaceflight, altered gravity or radiation) against its control group B. There are 363 comparisons: 277 non-human and 86 human.

No raw data are processed. For 286 comparisons the differential expression table of GeneLab is used as published. For the other 77 comparisons (35 tables in 33 studies) the table is computed here from GeneLab counts, GeneLab probe-set expression or the processed data provided with the study; `manifest/computed-tables.tsv` gives the reason for each.

Ten protein comparisons (mouse, spaceflight against ground control) are analysed beside the transcriptomic ones: `manifest/protein-comparisons.tsv`. Nine come from GeneLab protein tables of TMT experiments and are computed here; the tenth is the retina comparison of OSD-715, which is also one of the 363.

## Steps

`run_pipeline.sh` runs steps 2 to 7 in order. All output goes to `work/`, which is not committed.

| Step | Script | Reads | Writes |
|---|---|---|---|
| 1. Download | `scripts/download/download_files.py` | `manifest/osdr-files.tsv` | `work/downloads/<accession>/` |
| 2. Model inputs | `scripts/differential-expression/prepare_model_inputs.py` | downloads, `manifest/computed-tables.tsv`, `manifest/model-samples.tsv` | `work/model-inputs/<table>/` |
| 3. Models | `scripts/differential-expression/run_models.py` | model inputs | `work/differential-expression/<table>.csv` |
| 4. Gene sets per organism | `scripts/ranked-lists/organism_gene_sets.py` | `gene-sets/`, reference files | `work/gene-sets/<organism>/` |
| 5. Ranked lists | `scripts/ranked-lists/make_ranked_lists.py` | `manifest/comparisons.tsv` or `manifest/protein-comparisons.tsv`, GeneLab and computed tables | `work/ranked-lists/`, `work/ranked-lists-proteins/` |
| 6. fgsea | `scripts/enrichment/run_fgsea.py`, `scripts/enrichment/nuclear_oxphos_subunits.py` | ranked lists, gene sets per organism | `work/fgsea/fgsea-results.tsv.gz`, `work/fgsea-proteins/`, `work/fgsea-nuclear-oxphos/` |
| 7. Meta-analysis | `scripts/meta-analysis/*.py` | fgsea tables, manifests | `work/meta-analysis/` |

### 1. Download

`manifest/osdr-files.tsv` lists the 823 OSDR files the analysis reads (27 GB), with address, size and SHA-256 checksum: the processed files, and the ISA metadata archive of each study. The script downloads them, checks each checksum and unpacks the archives that hold the processed matrices of a study. From the archives of the TMT protein experiments only the protein tables are extracted.

Reference files are not downloaded by a script. `manifest/reference-files.tsv` lists each file with its source, address, version and checksum; place them under `work/reference/` at the path given there (the PANTHER archive is unpacked in its folder).

### 2 and 3. Differential expression tables computed here

`prepare_model_inputs.py` reads the expression files of each table (`study_files.py`), assigns the gene symbol of each feature (`feature_annotation.py`, `bioconductor_ids.R`) and writes the values, the sample table, the comparisons and the annotation. The samples and groups of each table are in `manifest/model-samples.tsv`. `run_models.py` then calls one model script per table:

| Model | Script | Tables |
|---|---|---|
| DESeq2, Wald test | `fit_deseq2.R` | 17: GeneLab RSEM counts (with RSEM effective gene lengths, as in the GeneLab pipeline) and count tables provided with the study |
| limma, `eBayes(trend = TRUE, robust = TRUE)` | `fit_limma.R` | 16: GeneLab probe-set expression and array matrices provided with the study, as given (11) or after log2 (5) |
| limma on median-centred log2 protein abundances | `fit_limma_proteins.R` | 10: MaxQuant protein groups of OSD-715, and the Proteome Discoverer protein tables of nine TMT experiments (the model includes the TMT plex when the samples are in two plexes) |
| limma for two-colour arrays with a dye term | `fit_limma_two_colour.R` | 1: OSD-144 |

Each script states its model in its header. The output has the column layout of GeneLab tables (`Log2fc_`, `Stat_` or `T.stat_`, `P.value_`, `Adj.p.value_` per comparison, group means), so the next step treats both kinds of table the same way.

### 4. Gene sets per organism

Gene sets are given with human symbols. For mouse, fly, worm and Arabidopsis each human gene is replaced by its orthologs: HCOP pairs supported by at least two sources for mouse, fly and worm (mouse mitochondrial-DNA genes: one source); pairs found by at least two of Ensembl pan-compara, PANTHER and OMA for Arabidopsis. A gene of the organism is written by its name in `gene-sets/gene-names/<organism>.tsv`, the name under which it appears in GeneLab tables. For Arabidopsis the name is the AGI locus code.

### 5. Ranked lists

One list per comparison, ranked by the DESeq2 Wald statistic or the limma moderated t.

- Rows without a finite statistic are removed. In DESeq2 tables, rows without p value, without adjusted p value, or with a largest group mean below 10 are removed.
- The key of a gene is its symbol in the table (mouse, fly, worm), its AGI locus code (Arabidopsis) or its current HGNC symbol (human). Proteins are assigned to genes through their UniProt accession.
- When several rows have the same key, the row with the largest absolute statistic is kept.

The protein comparisons get their own lists (`--comparisons protein-comparisons.tsv --name ranked-lists-proteins`).

### 6. fgsea

`fgsea_one_comparison.R` runs `fgseaMultilevel` (eps = 0, minimum size 5, no maximum size, seed 20261116, one thread) on every collection in `work/gene-sets/<organism>/`. A gene set is tested when at least five of its genes and at least half of its genes are in the ranked list. P values are adjusted with Benjamini-Hochberg within each collection and comparison. The reporting threshold of the paper is an adjusted p of 0.05.

Two more runs use the same script and settings:

- Protein comparisons (`work/fgsea-proteins/`): collections custom, curated and MitoCarta. A gene set is tested when at least five of its proteins are measured; the rule of half of the set is not applied, because a proteome covers far fewer genes than a transcriptome.
- Nuclear-encoded OXPHOS subunits (`nuclear_oxphos_subunits.py`, `work/fgsea-nuclear-oxphos/`): the MitoCarta pathway "OXPHOS subunits" without the genes of the mitochondrial genome, tested with the mouse MitoCarta collection in the mouse spaceflight comparisons.

### 7. Meta-analysis

`meta_analysis.py` holds the method. The standard error of an NES is |NES| / z, with z the normal quantile of its p value, and is not allowed below 0.2. Comparisons of one study share control samples, so they are first combined into one study value (weights: sample sizes; p from the mean signed z). Studies are then combined with a random-effects model (between-study variance by restricted maximum likelihood; standard error, p and 95% confidence interval by the Hartung-Knapp method). A module is a group of gene sets (`manifest/gene-set-groups.tsv`); its value combines the gene sets with random-effects weights. P values are adjusted with Benjamini-Hochberg; each script states the family. Human comparisons are never combined with another species.

Gene sets with more than 500 genes in the ranked list are left out, except in the study-arm tables and the dose analysis, which use gene sets of every size.

| Script | Analysis | Output in `work/meta-analysis/` |
|---|---|---|
| `mouse_spaceflight.py` | mouse spaceflight comparisons by tissue and collection timing: gene sets, modules, conditions, study values, radiosensitivity tiers | `mouse-spaceflight/` |
| `dose_association.py` | association of pathway NES with the absorbed dose: Pearson and Spearman correlation, and a linear mixed model adjusted for flight duration, age, sex and strain with tissue and mission as random effects | `mouse-spaceflight/dose-association.tsv` |
| `mitochondrial_elements.py` | mitochondrial elements and glycolysis by collection timing and radiosensitivity tier | `mouse-spaceflight/mitochondrial-elements.tsv` |
| `mouse_study_arms.py` | every mouse study arm (spaceflight, gravity analog, radiation): pathways per arm, modules per tissue and exposure, leading-edge genes | `mouse-study-arms/` |
| `human_studies.py` | human studies: modules per study and per exposure | `human/` |
| `across_species.py` | modules in mouse, fly, worm, Arabidopsis and human, the direction shared by the non-human species, and the Arabidopsis pathway sets | `across-species/` |
| `mitocarta_pathways.py` | MitoCarta 3.0 pathways by mouse tissue and timing, and by human tissue | `mitocarta-pathways/` |
| `gene_level.py` | log2 fold change of the genes of `manifest/module-genes.tsv` by tissue, from the differential expression tables | `gene-level/` |
| `rna_protein.py` | NES of transcript and protein in the same tissue, side by side | `rna-protein/` |

## Manifest

| File | Content |
|---|---|
| `osdr-studies.csv` | the 169 studies: organism, mission, assay, release date, title |
| `osdr-files.tsv` | the OSDR files read by the analysis: address, size, SHA-256, whether to unpack |
| `reference-files.tsv` | reference files (HGNC, HCOP, UniProt, Ensembl pan-compara, PANTHER, OMA, GEO platform records): source, address, version, SHA-256 |
| `comparisons.tsv` | the 363 comparisons: identifier (`accession|group A|group B`), organism, exposure, tissue, assay, the two groups and the differential expression table used |
| `comparison-exposure.tsv` | dose, dose rate, radiation type, duration, age and time to sampling of each comparison, read from the ISA study table of each study by `scripts/study-metadata/comparison_exposure.py` |
| `protein-comparisons.tsv` | the 10 protein comparisons, each with the RNA comparison of the same tissue |
| `mouse-conditions.tsv` | the mouse comparisons: tissue, mission, strain, sex, age, dose, flight duration, collection timing and days after return |
| `tissue-tiers.tsv` | radiosensitivity tier (S1 to S3) of each mouse tissue |
| `study-arms.tsv` | the study arm of each mouse comparison: tissue group, exposure, collection timing, tier |
| `gene-set-groups.tsv` | the gene sets of each analysis, with their module or group and their label |
| `module-genes.tsv` | the genes of the gene-level analysis, by module |
| `computed-tables.tsv` | the 44 tables computed here: source of the values, model, reason, and notes on samples left out or regrouped |
| `model-samples.tsv` | the samples and groups of each computed table; for the TMT protein tables also the file, the column and the plex of each sample |
| `gene-annotation-tables.tsv` | the GeneLab tables that give gene symbols for RSEM counts |

## Gene sets

| File | Collection | Gene sets | Genes |
|---|---|---|---|
| `gene-sets/custom.gmt` | Space Mito custom pathway set (version Nov 2024, cleaned) | 144 | 2,117 |
| `gene-sets/arabidopsis/arabidopsis_pathways.gmt` | Arabidopsis pathway sets, given as AGI locus codes and analysed in the Arabidopsis comparisons only | 18 | 3,015 |
| `gene-sets/curated.gmt` | Curated gene sets (version 2026-11-27, curated by hand from the literature): mitophagy, Fe-S cluster, iron homeostasis, ferroptosis, DNA double-strand break repair, mitochondrial dynamics | 17 | 368 |

MitoCarta 3.0 (149 gene sets, 1,034 genes) and other public collections are not redistributed here. The meta-analysis and the two additional fgsea runs need the MitoCarta collection. Put a collection in `gene-sets/` as a GMT file with human symbols (for example `gene-sets/mitocarta.gmt`) and it is analysed like the two above.

## Software

- R 4.5.3, fgsea 1.36.2, DESeq2 1.50.2, limma 3.68.5 and the Bioconductor annotation packages (`envs/fgsea.yml`, `envs/fgsea.R-sessionInfo.txt`)
- Python 3.12.16, numpy 2.5.4, scipy 1.18.1, pandas 3.1.1, statsmodels 0.15.0 (`envs/sci.yml`)

Set `PYTHON` and `RSCRIPT` to the interpreters of the two environments when they are not the ones on `PATH`.

The fgsea results and the meta-analysis tables are deposited with the paper, not committed here.
