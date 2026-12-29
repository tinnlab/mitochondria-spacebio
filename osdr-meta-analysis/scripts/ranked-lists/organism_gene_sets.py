"""Gene sets in the gene names of each organism.

The gene sets in gene-sets/*.gmt are lists of human symbols. Ranked lists of mouse, fly and worm use
the gene symbols printed in the differential expression tables, and Arabidopsis lists use AGI loci
(make_ranked_lists.py). This script writes each gene set in those names.

Each human symbol is mapped to its HGNC gene and to the orthologs accepted in gene_ids.py. An
ortholog is written under its name in gene-sets/gene-names/<organism>.tsv (columns: gene, name,
alternative_names); orthologs without a name there are measured in no table and are left out.

A collection in gene-sets/<organism>/ is already written in the gene names of that organism
(Arabidopsis pathway sets, AGI loci) and is copied as it is.

Output, per organism, in work/gene-sets/<organism>/: one <collection>.gmt per file in gene-sets/.
work/gene-sets/human/ holds copies of the human files. work/gene-sets/set_sizes.tsv gives the size
of each set in each organism.

Usage: python organism_gene_sets.py
"""
import shutil
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gene_ids as gi  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
WORK = ROOT / "work"
OUT = WORK / "gene-sets"
FOLDER = {"mouse": "mouse", "fly": "fly", "worm": "worm", "plant": "arabidopsis"}


def read_gmt(fp):
    sets = {}
    for line in open(fp, encoding="utf-8"):
        c = line.rstrip("\n").split("\t")
        if len(c) > 2:
            sets[c[0]] = (c[1], list(dict.fromkeys(g for g in c[2:] if g)))
    return sets


def main():
    collections = {p.stem: read_gmt(p) for p in sorted((ROOT / "gene-sets").glob("*.gmt"))}
    hg = gi.Hgnc()
    sizes = []
    (OUT / "human").mkdir(parents=True, exist_ok=True)
    for name, sets in collections.items():
        shutil.copyfile(ROOT / "gene-sets" / f"{name}.gmt", OUT / "human" / f"{name}.gmt")
        sizes += [dict(collection=name, set=sid, organism="human", human_size=len(g), organism_size=len(g))
                  for sid, (_, g) in sets.items()]
    for org, folder in FOLDER.items():
        orth = gi.Orthology(org, hg)
        names = pd.read_csv(ROOT / "gene-sets" / "gene-names" / f"{folder}.tsv", sep="\t", dtype=str, keep_default_na=False)
        main_name = dict(zip(names.gene, names.name))
        od = OUT / folder
        od.mkdir(parents=True, exist_ok=True)
        for name, sets in collections.items():
            with open(od / f"{name}.gmt", "w") as fh:
                for sid, (desc, genes) in sets.items():
                    orthologs = set()
                    for s in genes:
                        h = hg.from_symbol(s)[0]
                        orthologs |= orth.rev.get(h, set()) if h else set()
                    members = [main_name[g] for g in sorted(orthologs) if g in main_name]
                    fh.write("\t".join([sid, desc] + members) + "\n")
                    sizes.append(dict(collection=name, set=sid, organism=folder, human_size=len(genes),
                                      organism_size=len(members)))
        for own in sorted((ROOT / "gene-sets" / folder).glob("*.gmt")):   # collection in the organism's own gene names
            shutil.copyfile(own, od / own.name)
            sizes += [dict(collection=own.stem, set=sid, organism=folder, human_size="", organism_size=len(g))
                      for sid, (_, g) in read_gmt(own).items()]
    pd.DataFrame(sizes).to_csv(OUT / "set_sizes.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
