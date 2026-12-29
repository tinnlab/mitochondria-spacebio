"""Mitochondrial elements and glycolysis in the mouse spaceflight comparisons, by collection timing
and radiosensitivity tier.

Elements: manifest/gene-set-groups.tsv, analysis "mitochondrial elements", and the nuclear-encoded
OXPHOS subunits (scripts/enrichment/nuclear_oxphos_subunits.py). Transcriptomic comparisons only.

Within each group (timing: in-flight, return, all; tier: all, S1, S2, S3, none, S1+S2) the
comparisons of a study are combined per element (sample-size weights) and the studies are combined
(random effects). Adjusted p: Benjamini-Hochberg over the elements of the group.

Output: work/meta-analysis/mouse-spaceflight/mitochondrial-elements.tsv
Usage: python mitochondrial_elements.py
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import inputs  # noqa: E402
import meta_analysis as ma  # noqa: E402

NUCLEAR = "fgsea-nuclear-oxphos/fgsea-results.tsv.gz"
TIMINGS = {"in-flight": ["in-flight"], "return": ["return"], "all": ["in-flight", "return"]}
TIERS = {"all": ["S1", "S2", "S3", "none"], "S1": ["S1"], "S2": ["S2"], "S3": ["S3"], "none": ["none"], "S1+S2": ["S1", "S2"]}


def main():
    elements = inputs.gene_set_groups("mitochondrial elements").rename(columns={"gene_set": "pathway", "label": "element"})
    fr = inputs.fgsea(["custom", "mitocarta"]).merge(elements[["element", "collection", "pathway"]], on=["collection", "pathway"])
    if (inputs.WORK / NUCLEAR).exists():
        fr = pd.concat([fr, inputs.fgsea(table=NUCLEAR).assign(element="nDNA OXPHOS subunits")], ignore_index=True)
    c = inputs.comparisons()
    meta = inputs.mouse_spaceflight().merge(c[c.assay != "proteomics"][["comparison_id"]], on="comparison_id")
    fr = fr.merge(meta[["comparison_id", "tier", "timing"]], on="comparison_id")
    rows = []
    for timing, timings in TIMINGS.items():
        for tier, tiers in TIERS.items():
            sub = fr[fr.timing.isin(timings) & fr.tier.isin(tiers)]
            if sub.empty:
                continue
            study = ma.within(sub, ["accession", "element"])
            r = ma.across(study, ["element"]).rename(columns={"n": "n_studies"})
            sign = study.groupby("element").NES.agg(n_positive=lambda s: int((s > 0).sum()), n_negative=lambda s: int((s < 0).sum()))
            r = r.merge(sign.reset_index(), on="element").assign(timing=timing, tier=tier)
            r["fdr"] = ma.bh(r.p)
            rows.append(r)
    out = pd.concat(rows, ignore_index=True)
    inputs.write(out[["timing", "tier", "element", "score", "lo", "hi", "p", "fdr", "n_studies", "tau2", "n_positive", "n_negative"]],
                 "mouse-spaceflight/mitochondrial-elements.tsv")


if __name__ == "__main__":
    main()
