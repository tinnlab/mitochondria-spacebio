"""Human studies: module values per study and per exposure.

Human comparisons are analysed on their own and are never combined with another species.

  1. Per gene set (collections custom and curated), the comparisons of a study in one tissue are
     combined (sample-size weights).
  2. Module value of the study: the gene sets of the module combined (random-effects weights).
  3. Studies are combined per exposure (random effects).
Adjusted p: Benjamini-Hochberg over all study rows and exposure rows together (column fdr), and over
the exposure rows alone (column fdr_exposure_rows).

Output: work/meta-analysis/human/modules.tsv
Usage: python human_studies.py
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import inputs  # noqa: E402
import meta_analysis as ma  # noqa: E402


def main():
    c = inputs.comparisons()
    c = c[c.organism == "Homo sapiens"][["comparison_id", "exposure", "tissue"]].copy()
    c["setting"] = np.where(c.tissue.str.startswith("cell culture"), "cell culture", "in vivo")
    c["tissue"] = c.tissue.str.replace("cell culture: ", "", regex=False)
    members = inputs.gene_set_groups("modules").rename(columns={"group": "module", "gene_set": "pathway"})
    fr = inputs.fgsea(["custom", "curated"]).merge(c, on="comparison_id").merge(
        members[["module", "collection", "pathway"]], on=["collection", "pathway"])
    unit = ["exposure", "setting", "tissue", "accession"]
    sets = ma.within(fr, unit + ["module", "pathway"])
    study = ma.within(sets, unit + ["module"], weight="re").rename(columns={"NES": "score", "pval": "p"})
    study["row"] = "study"
    by_exposure = []
    for exposure, g in study.groupby("exposure"):
        r = ma.across(g.rename(columns={"score": "NES", "p": "pval"}), ["module"])
        by_exposure.append(r[["module", "score", "p", "n", "lo", "hi"]].assign(exposure=exposure, row="exposure"))
    by_exposure = pd.concat(by_exposure, ignore_index=True)
    by_exposure["fdr_exposure_rows"] = ma.bh(by_exposure.p)
    out = pd.concat([study, by_exposure], ignore_index=True)
    out["fdr"] = ma.bh(out.p)
    inputs.write(out, "human/modules.tsv")


if __name__ == "__main__":
    main()
