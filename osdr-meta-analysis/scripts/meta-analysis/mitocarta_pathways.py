"""MitoCarta 3.0 pathways by tissue: mouse spaceflight by collection timing, and human by tissue.

Pathways: manifest/gene-set-groups.tsv, analysis "MitoCarta pathways". Columns: every mouse tissue
at each collection timing (spaceflight comparisons), and every human tissue (all human comparisons
of the tissue; cell cultures of all types form one column). Human and mouse are never combined.

Per column and pathway the comparisons of a study are combined (sample-size weights) and the studies
are combined (random effects). Adjusted p: Benjamini-Hochberg over the pathways of the column.

Output: work/meta-analysis/mitocarta-pathways/pathways-by-tissue.tsv and columns.tsv
Usage: python mitocarta_pathways.py
"""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import inputs  # noqa: E402
import meta_analysis as ma  # noqa: E402

COLUMN = ["tier", "tissue", "timing"]


def columns():
    """Comparisons of each column: mouse spaceflight tissue and timing, human tissue."""
    mouse = inputs.mouse_spaceflight()[["comparison_id", "accession", "tier", "tissue", "timing"]]
    c = inputs.comparisons()
    human = c[c.organism == "Homo sapiens"][["comparison_id", "accession", "tissue"]].copy()
    human.loc[human.tissue.str.startswith("cell culture"), "tissue"] = "cell cultures (all types)"
    return pd.concat([mouse, human.assign(tier="human", timing="human")], ignore_index=True)


def combine(d, item):
    """Random-effects value per column and item (gene set or gene) from comparison rows with NES, pval and N."""
    study = ma.within(d, ["accession"] + COLUMN + item)
    return ma.across(study, COLUMN + item).rename(columns={"n": "n_studies"})


def main():
    cols = columns()
    shown = inputs.gene_set_groups("MitoCarta pathways").rename(columns={"gene_set": "pathway", "group": "panel"})
    fr = inputs.fgsea(["mitocarta", "curated"]).drop(columns="accession").merge(cols, on="comparison_id")
    fr = fr.merge(shown[["panel", "label", "collection", "pathway"]], on=["collection", "pathway"])
    cells = combine(fr, ["label"])
    cells["fdr"] = cells.groupby(COLUMN).p.transform(ma.bh)
    cells = cells.merge(shown[["panel", "label"]].drop_duplicates("label"), on="label")
    inputs.write(cells, "mitocarta-pathways/pathways-by-tissue.tsv")
    inputs.write(cols.groupby(COLUMN).agg(n_studies=("accession", "nunique"), n_comparisons=("comparison_id", "nunique")).reset_index(),
                 "mitocarta-pathways/columns.tsv")


if __name__ == "__main__":
    main()
