"""fgsea for every comparison of a comparison manifest.

Inputs: work/<ranked lists>/ranked-lists.tsv (make_ranked_lists.py) and work/gene-sets/<organism>/
(organism_gene_sets.py). Each comparison is run by fgsea_one_comparison.R in its own single-threaded
R process. A comparison whose output exists is skipped. If an R process fails, the collections of
that comparison are run one process each.

Output: work/<name>/<accession>/<ranked list name>.tsv and work/<name>/fgsea-results.tsv.gz (all
comparisons in one table, with comparison_id, accession and organism).

Usage:
  python run_fgsea.py [--parallel 4] [--seed 20261116] [--accession OSD-1 ...]
      the comparisons of manifest/comparisons.tsv, every collection; a gene set is tested when at
      least 5 of its genes and at least half of the set are in the ranked list; output work/fgsea/
  python run_fgsea.py --comparisons protein-comparisons.tsv --ranked-lists ranked-lists-proteins \
                      --name fgsea-proteins --min-fraction 0 --collection custom curated mitocarta
      the protein comparisons: a gene set is tested when at least 5 of its proteins are measured
The R interpreter is `Rscript` on the PATH, or the one named in the environment variable RSCRIPT.
"""
import argparse
import os
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
WORK = ROOT / "work"
ONE = Path(__file__).resolve().parent / "fgsea_one_comparison.R"
RSCRIPT = os.environ.get("RSCRIPT", "Rscript")
FOLDER = {"Homo sapiens": "human", "Mus musculus": "mouse",
          "Drosophila melanogaster": "fly", "Caenorhabditis elegans": "worm", "Arabidopsis thaliana": "arabidopsis"}
ONE_THREAD = {k: "1" for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS",
                               "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS", "OMP_THREAD_LIMIT")}


def command(job, seed, out, gene_sets, min_fraction, collection=None):
    names = ROOT / "gene-sets" / "gene-names" / f"{job['folder']}.tsv"
    cmd = [RSCRIPT, str(ONE), str(WORK / job["ranked_list"]), str(gene_sets / job["folder"]),
           str(names) if names.exists() else "", str(out), str(seed), str(min_fraction)]
    return cmd + ([collection] if collection else [])


def by_collection(job, seed, env, gene_sets, min_fraction, collections=None):
    """One R process per collection, merged into the output of the comparison."""
    parts = []
    for gmt in sorted((gene_sets / job["folder"]).glob("*.gmt")):
        if collections and gmt.stem not in collections:
            continue
        part = job["out"].with_suffix(f".{gmt.stem}.tsv")
        r = subprocess.run(command(job, seed, part, gene_sets, min_fraction, gmt.stem), env=env, capture_output=True, text=True)
        if r.returncode != 0 or not part.exists():
            return False
        parts.append(part)
    pd.concat([pd.read_csv(p, sep="\t") for p in parts], ignore_index=True).to_csv(job["out"], sep="\t", index=False)
    for p in parts:
        p.unlink()
    return True


def jobs_of(comparisons, out, ranked_lists="ranked-lists"):
    lists = pd.read_csv(WORK / ranked_lists / "ranked-lists.tsv", sep="\t", dtype=str, keep_default_na=False)
    jobs = comparisons.merge(lists[["comparison_id", "ranked_list"]], on="comparison_id")
    jobs["folder"] = jobs.organism.map(FOLDER)
    jobs["out"] = [out / Path(p).relative_to(ranked_lists).with_suffix(".tsv") for p in jobs.ranked_list]
    return jobs.to_dict("records")


def run(jobs, gene_sets=WORK / "gene-sets", seed=20261116, min_fraction=0.5, collections=None, parallel=4):
    """Runs the jobs without an output and returns the results of all jobs in one table."""
    env = {**os.environ, **ONE_THREAD}

    def one(j):
        j["out"].parent.mkdir(parents=True, exist_ok=True)
        if not collections:
            with open(j["out"].with_suffix(".log"), "w") as log:
                r = subprocess.run(command(j, seed, j["out"], gene_sets, min_fraction), env=env, stdout=log,
                                   stderr=subprocess.STDOUT)
            if r.returncode == 0 and j["out"].exists():
                return True
        return by_collection(j, seed, env, gene_sets, min_fraction, collections)

    todo = [j for j in jobs if not j["out"].exists()]
    print(f"comparisons {len(jobs)}; to run {len(todo)}", flush=True)
    done, failed, t0 = 0, 0, time.time()
    with ThreadPoolExecutor(parallel) as pool:
        for j, ok in zip(todo, pool.map(one, todo)):
            done, failed = done + ok, failed + (not ok)
            if not ok:
                print(f"FAILED {j['comparison_id']} (see {j['out'].with_suffix('.log')})", flush=True)
            if (done + failed) % 25 == 0:
                print(f"{time.strftime('%H:%M:%S')} done {done} failed {failed} of {len(todo)} "
                      f"({int(time.time() - t0)} s)", flush=True)
    tables = []
    for j in jobs:
        if j["out"].exists():
            d = pd.read_csv(j["out"], sep="\t")
            d.insert(0, "organism", j["organism"])
            d.insert(0, "accession", j["accession"])
            d.insert(0, "comparison_id", j["comparison_id"])
            tables.append(d)
    print(f"finished: {done} run, {failed} failed, {len(tables)} of {len(jobs)} comparisons with results")
    return pd.concat(tables, ignore_index=True) if tables else pd.DataFrame()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--comparisons", default="comparisons.tsv", help="file in manifest/")
    ap.add_argument("--ranked-lists", default="ranked-lists", help="folder of the ranked lists in work/")
    ap.add_argument("--name", default="fgsea", help="output folder in work/")
    ap.add_argument("--min-fraction", type=float, default=0.5)
    ap.add_argument("--collection", nargs="*")
    ap.add_argument("--parallel", type=int, default=4)
    ap.add_argument("--seed", type=int, default=20261116)
    ap.add_argument("--accession", nargs="*")
    a = ap.parse_args()
    comp = pd.read_csv(ROOT / "manifest" / a.comparisons, sep="\t", dtype=str, keep_default_na=False)
    if a.accession:
        comp = comp[comp.accession.isin(a.accession)]
    out = WORK / a.name
    table = run(jobs_of(comp, out, a.ranked_lists), seed=a.seed, min_fraction=a.min_fraction, collections=a.collection,
                parallel=a.parallel)
    if len(table) and not a.accession:
        table.to_csv(out / "fgsea-results.tsv.gz", sep="\t", index=False)


if __name__ == "__main__":
    main()
