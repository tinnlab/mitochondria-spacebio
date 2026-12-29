"""Transcript and protein enrichment of the same tissue, side by side.

Each protein comparison of manifest/protein-comparisons.tsv is paired with the RNA comparison of
the same tissue named in its column rna_comparison_id (the same study, or the same mission when the
study has no RNA data). Gene sets: "pathways by tissue and timing" of manifest/gene-set-groups.tsv.
Values are the fgsea NES and adjusted p of one comparison on each side: work/fgsea/ for RNA and
work/fgsea-proteins/ for protein (a gene set is tested there when at least 5 of its proteins are
measured).

Output: work/meta-analysis/rna-protein/pathways.tsv
Usage: python rna_protein.py
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import inputs  # noqa: E402

COLUMNS = ["comparison_id", "pathway", "status", "NES", "padj", "measured"]


def tested(table, largest_set=None):
    d = pd.read_csv(inputs.WORK / table, sep="\t", usecols=COLUMNS, low_memory=False)
    d = d[d.status == "tested"]
    return d[d.measured <= largest_set] if largest_set else d


def main():
    pairs = inputs.manifest("protein-comparisons.tsv", keep_default_na=False)
    sets = inputs.gene_set_groups("pathways by tissue and timing")
    rna = tested("fgsea/fgsea-results.tsv.gz", inputs.LARGEST_SET).rename(
        columns={"comparison_id": "rna_comparison_id", "NES": "rna_nes", "padj": "rna_fdr"})
    protein = tested("fgsea-proteins/fgsea-results.tsv.gz").rename(
        columns={"NES": "protein_nes", "padj": "protein_fdr", "measured": "proteins_measured"})
    d = pairs[["comparison_id", "rna_comparison_id", "tissue"]].merge(sets, how="cross")
    d = d.merge(rna[["rna_comparison_id", "pathway", "rna_nes", "rna_fdr"]], how="left",
                left_on=["rna_comparison_id", "gene_set"], right_on=["rna_comparison_id", "pathway"]).drop(columns="pathway")
    d = d.merge(protein[["comparison_id", "pathway", "protein_nes", "protein_fdr", "proteins_measured"]], how="left",
                left_on=["comparison_id", "gene_set"], right_on=["comparison_id", "pathway"]).drop(columns="pathway")
    both = d.rna_nes.notna() & d.protein_nes.notna()
    d["same_direction"] = np.where(both, np.sign(d.rna_nes) == np.sign(d.protein_nes), np.nan)
    inputs.write(d.rename(columns={"comparison_id": "protein_comparison_id"}), "rna-protein/pathways.tsv")


if __name__ == "__main__":
    main()
