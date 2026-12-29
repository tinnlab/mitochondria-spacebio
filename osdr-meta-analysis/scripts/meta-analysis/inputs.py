"""Tables shared by the meta-analysis scripts: fgsea results with sample sizes, and the manifests."""
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
MANIFEST = ROOT / "manifest"
WORK = ROOT / "work"
OUT = WORK / "meta-analysis"
FDR = 0.05
LARGEST_SET = 500


def manifest(name, **kw):
    return pd.read_csv(MANIFEST / name, sep="\t", **kw)


def comparisons():
    return manifest("comparisons.tsv", keep_default_na=False)


def fgsea(collections=None, table="fgsea/fgsea-results.tsv.gz", largest_set=LARGEST_SET):
    """Tested gene sets with NES and p, one row per comparison and gene set; N = samples of both groups.
    Gene sets with more than largest_set genes in the ranked list are left out."""
    d = pd.read_csv(WORK / table, sep="\t", low_memory=False,
                    usecols=["comparison_id", "collection", "pathway", "status", "NES", "pval", "padj", "measured",
                             "leadingEdge"])
    d = d[(d.status == "tested") & d.NES.notna() & d.pval.notna()]
    if collections:
        d = d[d.collection.isin(collections)]
    if largest_set:
        d = d[d.measured <= largest_set]
    c = comparisons()
    c["N"] = c.n_a + c.n_b
    return d.merge(c[["comparison_id", "accession", "N"]], on="comparison_id")


def gene_set_groups(analysis):
    g = manifest("gene-set-groups.tsv", keep_default_na=False)
    return g[g.analysis == analysis].drop(columns="analysis").reset_index(drop=True)


def mouse_spaceflight():
    """Mouse spaceflight comparisons with their conditions and the radiosensitivity tier of the tissue."""
    c = comparisons()
    c = c[(c.organism == "Mus musculus") & (c.exposure == "spaceflight")][["comparison_id"]]
    m = c.merge(manifest("mouse-conditions.tsv", keep_default_na=False, na_values=[""]), on="comparison_id")
    tiers = manifest("tissue-tiers.tsv")
    m["tier"] = m.tissue.map(dict(zip(tiers.tissue, tiers.tier))).fillna("none")
    m["timing"] = m.collection_timing
    return m


def write(table, name):
    path = OUT / name
    path.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(path, sep="\t", index=False)
    print(f"{name}: {len(table)} rows")
