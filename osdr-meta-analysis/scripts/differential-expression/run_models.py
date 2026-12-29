"""Fits the model of every table in manifest/computed-tables.tsv from its inputs in
work/model-inputs/<table>/ (written by prepare_model_inputs.py) and writes
work/differential-expression/<table>.csv in the column layout of GeneLab tables.

Usage: python run_models.py [--parallel N] [table ...]
Rscript is taken from the environment variable RSCRIPT, else from PATH.
"""
import argparse
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
INPUTS = ROOT / "work" / "model-inputs"
OUT = ROOT / "work" / "differential-expression"
RSCRIPT = os.environ.get("RSCRIPT", "Rscript")
MODEL = {"DESeq2": ["fit_deseq2.R"], "limma": ["fit_limma.R"], "limma on log2 values": ["fit_limma.R", "log2"],
         "limma on median-centred protein abundances": ["fit_limma_proteins.R"], "limma two-colour": ["fit_limma_two_colour.R", "5"]}


def fit(table):
    script, *extra = MODEL[table.model]
    command = [RSCRIPT, str(HERE / script), str(INPUTS / table.table), str(OUT / f"{table.table}.csv")] + extra
    run = subprocess.run(command, capture_output=True, text=True, env=dict(os.environ, OMP_NUM_THREADS="1"))
    lines = run.stderr.strip().splitlines()
    return table.table, run.returncode, (lines[-1] if lines else "").replace(str(OUT) + "/", "")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("tables", nargs="*")
    parser.add_argument("--parallel", type=int, default=1)
    args = parser.parse_args()
    tables = pd.read_csv(ROOT / "manifest" / "computed-tables.tsv", sep="\t", dtype=str, keep_default_na=False)
    if args.tables:
        tables = tables[tables.table.isin(args.tables)]
    OUT.mkdir(parents=True, exist_ok=True)
    failed = 0
    with ThreadPoolExecutor(args.parallel) as pool:
        for name, code, message in pool.map(fit, tables.itertuples(index=False)):
            print(("FAILED " if code else "") + (message or name), flush=True)
            failed += bool(code)
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
