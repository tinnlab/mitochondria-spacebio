"""Mouse study arms: pathway values per study arm and module effects per tissue and exposure.

A study arm is a study (OSD accession) in one tissue group under one exposure (spaceflight, gravity
analog or radiation); spaceflight arms are split by collection timing. manifest/study-arms.tsv
assigns every mouse comparison to its arm and to the radiosensitivity tier of the tissue group.

  pathways-by-study-arm.tsv    the pathways of manifest/gene-set-groups.tsv (analysis "pathways by
                               study arm"): comparisons of the arm combined (sample-size weights);
                               adjusted p: Benjamini-Hochberg over these pathways within the arm
                               and gene-set collection.
  study-modules.tsv            six modules (analysis "modules by tissue and exposure"), one value
                               per study, tissue group and exposure; adjusted p over the modules of
                               the study.
  modules-by-tissue-exposure.tsv  studies combined (random effects) per tissue group and exposure,
                               95% confidence interval when there are two or more studies; adjusted
                               p over all rows of the tier.
  leading-edge-genes.tsv       for the same modules, in how many comparisons each gene is in the
                               leading edge, and with which sign of the NES.

Gene sets of every size are used here.
Output: work/meta-analysis/mouse-study-arms/*.tsv
Usage: python mouse_study_arms.py
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import inputs  # noqa: E402
import meta_analysis as ma  # noqa: E402

OUT = "mouse-study-arms/"
ARM = ["tier", "tissue_group", "exposure", "accession", "collection_timing"]


def main():
    arms = inputs.manifest("study-arms.tsv", keep_default_na=False)
    fr = inputs.fgsea(["custom", "curated", "mitocarta"], largest_set=None).drop(columns="accession")
    fr = fr.merge(arms, on="comparison_id").merge(inputs.comparisons()[["comparison_id", "accession"]], on="comparison_id")

    shown = inputs.gene_set_groups("pathways by study arm").rename(columns={"gene_set": "pathway", "group": "family"})
    d = fr.merge(shown, on=["collection", "pathway"])
    s = ma.within(d, ARM + ["collection", "label"]).rename(columns={"NES": "nes", "n": "n_comparisons"})
    s["fdr"] = s.groupby(ARM + ["collection"]).pval.transform(ma.bh)
    s = s.merge(shown[["label", "family", "pathway"]], on="label").drop(columns="z")
    inputs.write(s, OUT + "pathways-by-study-arm.tsv")

    modules = inputs.gene_set_groups("modules by tissue and exposure").rename(columns={"gene_set": "pathway", "label": "module"})
    a = fr.merge(modules[["module", "collection", "pathway"]], on=["collection", "pathway"])
    unit = ["tier", "tissue_group", "exposure", "module"]
    study = ma.within(a, unit + ["accession"]).rename(columns={"NES": "study_nes", "n": "n_comparisons"})
    study["study_fdr"] = study.groupby(["tier", "tissue_group", "exposure", "accession"]).pval.transform(ma.bh)
    inputs.write(study, OUT + "study-modules.tsv")
    effect = ma.across(study.rename(columns={"study_nes": "NES"}), unit).rename(columns={"n": "n_studies"})
    effect.loc[effect.n_studies < 2, ["lo", "hi"]] = np.nan
    marked = study[study.study_fdr <= inputs.FDR].groupby(unit).size().rename("n_studies_significant").reset_index()
    effect = effect.merge(marked, on=unit, how="left").fillna({"n_studies_significant": 0}).astype({"n_studies_significant": int})
    effect["fdr"] = effect.groupby("tier").p.transform(ma.bh)
    inputs.write(effect[unit + ["score", "lo", "hi", "p", "fdr", "n_studies", "n_studies_significant"]],
                 OUT + "modules-by-tissue-exposure.tsv")

    rows = []
    for key, g in a.groupby(unit):
        count = {}
        for nes, edge in zip(g.NES, g.leadingEdge):
            if isinstance(edge, str):
                for gene in set(edge.split(";")):
                    c = count.setdefault(gene, [0, 0, 0])
                    c[0] += 1
                    c[1 if nes > 0 else 2] += 1
        rows += [dict(zip(unit, key), gene=gene, n_comparisons_with_gene=c[0], n_comparisons=len(g),
                      n_nes_positive=c[1], n_nes_negative=c[2]) for gene, c in count.items()]
    inputs.write(pd.DataFrame(rows).sort_values(unit + ["n_comparisons_with_gene", "gene"],
                                                ascending=[True] * 4 + [False, True]), OUT + "leading-edge-genes.tsv")


if __name__ == "__main__":
    main()
