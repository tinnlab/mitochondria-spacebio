"""fgsea of the nuclear-encoded OXPHOS subunits in the mouse spaceflight comparisons.

The set is the MitoCarta 3.0 pathway "OXPHOS subunits" without the genes encoded by the
mitochondrial genome (mouse gene names starting with "mt-"). It is added to the mouse MitoCarta
collection, so it is tested in the same family as the other MitoCarta pathways, and fgsea is run for
that collection only. The main fgsea table is not changed.

Needs gene-sets/mitocarta.gmt and the outputs of organism_gene_sets.py and make_ranked_lists.py.
Output: work/fgsea-nuclear-oxphos/fgsea-results.tsv.gz (the rows of the new set).
Usage: python nuclear_oxphos_subunits.py [--parallel 4]
"""
import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_fgsea  # noqa: E402

ROOT, WORK = run_fgsea.ROOT, run_fgsea.WORK
OUT = WORK / "fgsea-nuclear-oxphos"
SOURCE, NAME = "MitoCarta:OXPHOS subunits", "MitoCarta:OXPHOS subunits (nuclear-encoded)"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--parallel", type=int, default=4)
    a = ap.parse_args()
    lines = (WORK / "gene-sets" / "mouse" / "mitocarta.gmt").read_text(encoding="utf-8").rstrip("\n").split("\n")
    source = [l for l in lines if l.split("\t")[0] == SOURCE][0].split("\t")
    nuclear = [g for g in source[2:] if not g.lower().startswith("mt-")]
    folder = OUT / "gene-sets" / "mouse"
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "mitocarta.gmt").write_text("\n".join(lines + ["\t".join([NAME, "OXPHOS subunits encoded in the nucleus"] + nuclear)]) + "\n",
                                          encoding="utf-8")
    comp = pd.read_csv(ROOT / "manifest" / "comparisons.tsv", sep="\t", dtype=str, keep_default_na=False)
    comp = comp[(comp.organism == "Mus musculus") & (comp.exposure == "spaceflight")]
    table = run_fgsea.run(run_fgsea.jobs_of(comp, OUT), gene_sets=OUT / "gene-sets", collections=["mitocarta"],
                          parallel=a.parallel)
    table[table.pathway == NAME].to_csv(OUT / "fgsea-results.tsv.gz", sep="\t", index=False)
    print(f"{len(nuclear)} of {len(source) - 2} subunits are encoded in the nucleus")


if __name__ == "__main__":
    main()
