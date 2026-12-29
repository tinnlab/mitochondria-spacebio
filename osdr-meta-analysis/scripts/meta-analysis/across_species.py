"""Modules across species, and the Arabidopsis pathway sets.

Modules: manifest/gene-set-groups.tsv, analysis "modules across species" (one gene set per module,
written in each organism's genes by orthology). All comparisons of manifest/comparisons.tsv.

  1. Study value: the comparisons of a study are combined (random-effects weights; p from the mean z).
  2. Species value: the studies of a species are combined (random effects). Adjusted p:
     Benjamini-Hochberg over all species and modules.
  3. Consensus: the direction shared, with |NES| >= 0.2, by at least three of the four non-human
     species. Human is not part of the consensus.
  4. Arabidopsis pathway sets (collection arabidopsis_pathways): the same two steps over the
     Arabidopsis studies; adjusted p within each study, and over the sets for the combined value.

Output: work/meta-analysis/across-species/*.tsv
Usage: python across_species.py
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import inputs  # noqa: E402
import meta_analysis as ma  # noqa: E402

OUT = "across-species/"
SPECIES = {"Arabidopsis thaliana": "Arabidopsis", "Drosophila melanogaster": "fly", "Caenorhabditis elegans": "worm",
           "Mus musculus": "mouse", "Homo sapiens": "human"}
SMALLEST_EFFECT = 0.2


def main():
    c = inputs.comparisons()
    c["species"] = c.organism.map(SPECIES)
    modules = inputs.gene_set_groups("modules across species").rename(columns={"gene_set": "pathway", "label": "module"})
    fr = inputs.fgsea().merge(c[["comparison_id", "species"]], on="comparison_id")
    d = fr.merge(modules[["module", "collection", "pathway"]], on=["collection", "pathway"])
    study = ma.within(d, ["species", "module", "accession"], weight="re")
    inputs.write(study, OUT + "study-modules.tsv")
    cells = ma.across(study, ["species", "module"]).rename(columns={"n": "n_studies"})
    cells["fdr"] = ma.bh(cells.p)
    inputs.write(cells, OUT + "modules-by-species.tsv")

    rows = []
    for module in modules.module:
        signs = []
        for species in ("Arabidopsis", "fly", "worm", "mouse"):
            r = cells[(cells.species == species) & (cells.module == module)]
            signs.append(0 if r.empty or abs(r.score.iloc[0]) < SMALLEST_EFFECT else int(np.sign(r.score.iloc[0])))
        higher, lower = signs.count(1), signs.count(-1)
        rows.append(dict(module=module, n_species_higher=higher, n_species_lower=lower,
                         consensus="lower" if lower >= 3 else "higher" if higher >= 3 else ""))
    inputs.write(pd.DataFrame(rows), OUT + "consensus.tsv")

    plant = fr[(fr.collection == "arabidopsis_pathways") & (fr.species == "Arabidopsis")]
    plant_study = ma.within(plant, ["accession", "pathway"], weight="re")
    plant_study["fdr"] = plant_study.groupby("accession").pval.transform(ma.bh)
    inputs.write(plant_study, OUT + "arabidopsis-study-pathways.tsv")
    combined = ma.across(plant_study, ["pathway"]).rename(columns={"n": "n_studies"})
    combined["fdr"] = ma.bh(combined.p)
    inputs.write(combined, OUT + "arabidopsis-pathways.tsv")


if __name__ == "__main__":
    main()
