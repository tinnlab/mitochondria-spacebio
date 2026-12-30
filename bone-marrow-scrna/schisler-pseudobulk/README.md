# Bone marrow pseudobulk analysis (Schisler Lab)

**Figures:** 6 and S8, S9, S10

## What this folder does

It tests the flight effect on mitochondrial pathways in bone marrow cell types with the animal as the unit of replication. It starts from the labeled single-cell objects made by the processing and label transfer in `bone-marrow-scrna/` (femur OSD-402 and humerus OSD-403, RRRM-2, 4 flight and 4 ground mice per age, young and old, each animal contributing both bones). The objects are inputs here. Nothing in this folder processes reads or labels cells.

- Pseudobulk: RNA counts summed per animal, bone and cell type (`predicted.id` of the objects). Samples under 20 cells are dropped and listed.
- edgeR quasi-likelihood per bone and cell type, `~ 0 + age.condition` after `filterByExpr` and TMM. Contrasts are flight vs ground in young, in old, and their mean.
- camera (inter-gene correlation estimated) and fry on those fits, sets of 5 to 500 genes in the fit, with Benjamini-Hochberg within cell type, model and contrast. fry is run for the young and old contrasts.
- OXPHOS module test, pre-specified on 2026-12-03: per animal and cell type, the mean logCPM z-score over the union of the OXPHOS module genes (config `bone_marrow.oxphos_module`). The model per bone is `score ~ age + age:condition + (1 | cell_type) + (1 | animal)`. The p value is exact over all 70 flight/ground relabelings of the 8 animals of the age tested (smallest attainable p = 2/70). The same test on the Fig 6 panel C rows as displayed is run as a post hoc check, as are aggregate direction tests on the animal scores.
- Femur vs humerus concordance: Spearman rho of camera z between the bones over pathway and cell type pairs, against a null of 70 relabelings per age stratum. The same relabeling applies to both bones, because every animal gave both. The all-ages null (4,900 joint relabelings) was not run.
- Differential abundance of cell types: propeller, checked by edgeR on cell counts and by exact relabeling.
- The four figures, with a font, size, stroke and clipping check on each.

## Run

Snakemake is the entry point. Run it from this folder:

```
snakemake all -c4 --use-conda --resources heavy=1
```

`--resources heavy=1` runs the jobs that load a whole object one at a time (they were run on a 16 GB machine). Run under a UTF-8 locale (for example `LC_ALL=en_US.UTF-8`); the figure rules set it themselves.

| Target | Builds |
|---|---|
| `all` | everything below |
| `fig6` | Fig 6 (`work/figures/fig_bone_marrow.{svg,pdf}`) and its check |
| `figS8` | Fig S8, atlases and femur vs humerus concordance (`fig_bm_supp_atlas`) |
| `figS9` | Fig S9, metabolic and immune pathways (`fig_bm_supp_modules`) |
| `figS10` | Fig S10, the cell-level fgsea of the original analysis (`fig_bm_supp_cell_fgsea`; its script also writes the lollipop figures `fig_bm_lollipop_{all,young,old}`) |
| `set_tests` | camera, fry, the OXPHOS module test and its post hoc variants, the concordance null and the abundance tests, without figures |

All output goes to `work/`, which is not committed: `work/results/` (tables), `work/figures/` (SVG and PDF), `work/logs/` (logs and figure checks), `work/downloads/` (ISA archives). The SVG is the file for final assembly. The PDF is rendered from it by librsvg.

## Steps

| Step | Rule | Script | Writes (under `work/results/`) |
|---|---|---|---|
| Inventory | `bm_inventory` | `scripts/analysis/bm_inventory.R` | `bone_marrow/inventory_{animals,cells}.csv` |
| UMAP coordinates | `bm_umap` | `scripts/analysis/bm_umap.R` | `processed/umap_{femur,humerus}.csv` |
| Study design | `osdr_isa`, `bm_study_design` | `scripts/analysis/bm_study_design.R` | `bone_marrow/study_design.csv` (flight and recovery durations, from the OSDR ISA metadata) |
| Pseudobulk | `pb_aggregate` | `scripts/analysis/pb_aggregate_seurat.R` | `pseudobulk/real/agg/` |
| edgeR QL | `pb_edger` | `scripts/analysis/pb_edger.R` | `pseudobulk/real/edger*.csv*`, `edger_fits.rds`, `dropped_samples.csv` |
| Gene sets | `bm_gene_list`, `bm_gene_sets` | `scripts/analysis/bm_gene_sets.R` | `gene-sets/` |
| camera and fry | `pb_camera` | `scripts/analysis/pb_camera.R` | `pseudobulk/real/{camera,fry}.csv` |
| OXPHOS module | `pb_oxphos_module`, `pb_oxphos_module_panel_c`, `pb_oxphos_aggregate` | `scripts/analysis/pb_oxphos_module.R`, `pb_oxphos_aggregate.R` | `pseudobulk/real/oxphos_*`, `pseudobulk/real/posthoc_panel_c/` |
| Concordance null | `pb_concordance_perm` | `scripts/analysis/pb_concordance_perm.R` | `pseudobulk/real/concordance_perm.csv` |
| Abundance | `bm_abundance` | `scripts/analysis/bm_abundance.R` | `bone_marrow/abundance_*.csv` |
| Figures | `fig_*`, `fig_check` | `scripts/figures/` | `work/figures/`, and the data drawn in panels (`pseudobulk/real/*_data.csv`) |

`config.yaml` holds every setting: paths, the figure rows (`pathways`), the panel C rows, the pre-specified module, the FDR threshold (0.05) and the minimum cells per sample. Colors, cell-type order and short labels are in `journal_fig.json`.

## Inputs

Place these files under `work/` at the paths given. Each was used with the SHA-256 shown.

### Labeled objects from `bone-marrow-scrna/`

The objects of JangKeun Kim's processing and Tabula Muris label transfer, whose code is in `bone-marrow-scrna/`. They hold RNA counts, the transferred cell type (`predicted.id`), the cell metadata and the stored UMAP. Folder: `work/inputs/bone-marrow-objects/`.

| File | SHA-256 |
|---|---|
| `mouse_sample_key.tsv` | `f8faa2b81c5e01e1ec73866e3d9055a054f66a5fd3ab7205aed9ce58ebb34d64` |
| `OSD-402_femur/marrow.seurat.rds` | `2b13038f1df7ad71dc3b182c476a86bd8e32d44713ae6664f88364bc2acf9106` |
| `OSD-402_femur/cells.tsv.gz` | `a42e7d00c084c172b8a318dadc06391004b0ad76d4038a3a2bab1561155370d5` |
| `OSD-403_humerus/marrow.seurat.rds` | `fd70a56438a461d06925a533023cefa8f8f0981a2e06e3fe637d1775ccd33834` |
| `OSD-403_humerus/cells.tsv.gz` | `66de6cb77959ad61437b408259dbf9b141b0387029729ec5e7b9470848c35481` |

### Cell-level fgsea tables from `bone-marrow-scrna/` (Fig S10 only)

Fig S10 draws the cell-level result of the original analysis as it was delivered: Seurat FindMarkers per cell type with cells as replicates, ranked by average log2 fold change, fgsea on the gene set file of that analysis. These tables come from the `bone-marrow-scrna/` part of the folder and are not recomputed here. Folder: `work/inputs/cell-level-fgsea/`.

| File | SHA-256 |
|---|---|
| `OSD-402_femur_existing_fgsea.csv` | `819678c5d7ea04887cb7617154b77f2941a01297cabc7db242246a70db9d0125` |
| `OSD-403_humerus_existing_fgsea.csv` | `4feabe95fbf94cfc8d04a61f6e5f152c3434804528562d79229b53b645bbd204` |

Two sets of that gene set file are drawn as untested (config `gene_sets.unresolved_rds`). Its Antioxidant Defenses set is a copy of Nucleotide Synthesis, and its mitochondrial genome set is written `Mt-` and matches no gene. Three of its names are shown as corrected in the clean GMT (`gene_sets.rds_relabel`). The tables themselves are not edited.

### Studies and reference

- OSD-402, femur bone marrow scRNA-seq: https://osdr.nasa.gov/bio/repo/data/studies/OSD-402
- OSD-403, humerus bone marrow scRNA-seq: https://osdr.nasa.gov/bio/repo/data/studies/OSD-403
- The ISA metadata archives of both studies are downloaded by rule `osdr_isa` to `work/downloads/isa/`. The copies used had SHA-256 `022f46835bf08b0c1a5dba7c8508256cf07078ffb2fbb8ea865b623cb041595d` (OSD-402) and `cf73fb0fd107ecdb9ae6af03495072b6ac13218032f3ca0c58eba08488327b72` (OSD-403). OSDR may reissue them.
- Tabula Muris (2018) droplet data, the marrow reference of the label transfer in `bone-marrow-scrna/`: https://doi.org/10.6084/m9.figshare.5968960. It is not read here. The cell types of the objects are its marrow labels.
- MitoCarta3.0 mouse workbook (Broad Institute, `Mouse.MitoCarta3.0.xls`, SHA-256 `283acf0abbe7206ef9184f697b3cc88a43021990eb5f970ac62f9ccbd034cf96`): https://www.broadinstitute.org/mitocarta. Like the other public collections of this repository, it is not redistributed. Place it at `work/reference/mitocarta/Mouse.MitoCarta3.0.xls`. One set is taken from it (next section).

## Gene sets

`gene-sets/MT-SpaceBio_mouse_clean.gmt` holds the 145 consortium pathway sets (MT-SpaceBio, 2,073 genes, 6,591 set-gene pairs) in current MGI symbols. It comes from the same 2024-11-27 source file (`24_11.27_MT-SpaceBio_Pathways_Ms_Recent.gmt`, SHA-256 `02e8adc9547591431061f5e5f225b0a87042361eab858f067e09e72d2b0040e0`) as `osdr-meta-analysis/gene-sets/custom.gmt`. That file gives the sets in human symbols. Each entry of the source was mapped by, in order: an exact current symbol (org.Mm.eg.db 3.22.0), a unique case-insensitive match, or a `limma::alias2SymbolTable` alias. Human-only families (HLA, CXCL8, MIR, KIR) are not mapped, and an alias that renames a human symbol into a different gene is rejected. Repeats after mapping are dropped. Of 7,184 entries, 6,210 were exact, 195 case, 186 alias, 258 repeats, 38 human-only, 41 rejected aliases and 256 unresolved. Every set keeps at least one gene.

Rule `bm_gene_sets` adds one set from MitoCarta3.0 (`MitoCarta3.0: Mitochondrial central dogma`, the MT-Central Dogma row of Fig 6, cleaned by the same rules), which gives 146 sets. It then translates the GMT to the older gene names of the objects. This is the GMT every set test reads.

| File | Content |
|---|---|
| `gene-sets/MT-SpaceBio_mouse_clean.gmt` | the 145 sets, set name and module, then genes |
| `manifest/gene-set-symbols.tsv` | every source entry: the set (corrected and as in the source), the entry as written, the symbol it maps to, the rule, and notes |
| `manifest/gene-set-corrections.tsv` | the 12 set names corrected from the source, with the reason and the date approved. Gene content is unchanged. Necroptosis and Pyroptosis were swapped back (5 sets), Cytosolic Protein Import renamed Mitochondrial Protein Import (5), Complex I-IV renamed Complex I-V, and "MAVS singlesome" corrected to "MAVS signalosome" |
| `manifest/gene-set-names.tsv` | each of the 145 sets against its set in `osdr-meta-analysis/gene-sets/custom.gmt`: matched by name for 140 (the name in osdr notation, `Custom:` prefix and `: ` written `_ `), by gene content for 5, with the case-insensitive gene Jaccard |

The 5 sets matched by content are Senescence: Induced and Senescence: Inhibited (CellAge build 3 sets in `custom.gmt`), Extracellular Matrix (a Reactome set there), PANoptosis: Apoptosis/Pyroptosis: Extrinsic (named Apoptosis/Necroptosis there) and RAAS: Tissue Damage: PANoptosis. The last shares its match, `Custom:RAAS_ Tissue Damage`, with RAAS: Tissue Damage, so `custom.gmt` has 144 sets. `custom.gmt` keeps "MAVS singlesome". Human and mouse symbols differ beyond case for some genes (MHC class II, for example), so a low Jaccard on a name match is expected there.

## Software

| Environment | Used by | Versions |
|---|---|---|
| `envs/bioc.yml` | inventory, UMAP, pseudobulk, edgeR, camera, fry, concordance | R 4.5.3, edgeR 4.10.7, limma 3.68.5, SeuratObject 5.4.0 |
| `envs/lme4.yml` | OXPHOS module tests | R 4.5.3, lme4 2.0-6, edgeR 4.10.7 |
| `envs/abundance.yml` | abundance tests | R 4.5.3, speckle 1.10.0, limma 3.66.0, edgeR 4.8.2 |
| `envs/genesets.yml` | gene sets | R 4.5.3, limma 3.68.5, org.Mm.eg.db 3.22.0, org.Hs.eg.db 3.22.0 |
| `envs/figures.yml` | study design, figures | R 4.3.3, ggplot2 3.5.2, patchwork 1.3.2, librsvg 2.58.4, journalfig 0.4.1 |
| `envs/check.yml` | figure checks | Python 3.12.16, PyMuPDF 2.2, uharfbuzz 0.57.0 |

Each `envs/*.yml` pins the version of every package it names. `envs/<env>.R-sessionInfo.txt` is the R `sessionInfo()` of that environment as run (macOS, arm64). journalfig, the figure geometry and font package, is installed from GitHub at a pinned commit by `envs/figures.post-deploy.sh` (https://github.com/schisler-lab/journalfig). The figures use Arial, which must be installed on the machine.
