"""Gene-level changes in mitochondrial and stress modules: log2 fold change by tissue.

Genes: manifest/module-genes.tsv (human symbols). Columns as in mitocarta_pathways.py: every mouse
tissue at each collection timing (spaceflight comparisons) and every human tissue.

  1. Each row of a differential expression table is mapped to its human gene (HGNC; mouse rows by
     orthology), with the row filters of the ranked lists. When several rows map to one gene, the
     row with the largest |statistic| is used.
  2. Per comparison and gene: log2 fold change, its standard error |log2 fold change / statistic|
     and the two-sided normal p of the statistic.
  3. The comparisons of a study are combined (sample-size weights, for the value and for the
     variance), and the studies are combined (random effects, Hartung-Knapp).
  4. Adjusted p: Benjamini-Hochberg over all genes within the column.
  5. Per module, the eight genes with the most mouse columns at adjusted p <= 0.05 (ties: larger
     mean |log2 fold change|) are marked in column shown.

Output: work/meta-analysis/gene-level/comparison-genes.tsv.gz and genes-by-tissue.tsv
Usage: python gene_level.py
"""
import csv
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm, t as tdist

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "ranked-lists"))
import gene_ids as gi  # noqa: E402
import inputs  # noqa: E402
import make_ranked_lists as rl  # noqa: E402
import meta_analysis as ma  # noqa: E402
from mitocarta_pathways import COLUMN, columns  # noqa: E402

N_SHOWN = 8


def comparison_genes(comparisons, genes):
    """log2 fold change and statistic of the genes, one row per comparison and gene."""
    hg = gi.Hgnc()
    current = {g: hg.sym[hg.by_prev[g]] for g in genes if g not in hg.by_sym and g in hg.by_prev}
    listed = {v: k for k, v in current.items()}
    wanted = set(genes) | set(current.values())
    out = []
    for organism, of_organism in comparisons.groupby("organism"):
        org = gi.ORG[organism]
        resolver = gi.Resolver(org, gi.Orthology(org, hg))
        for table, rows in of_organism.groupby("de_table", sort=True):
            with open(inputs.WORK / table, newline="") as fh:
                header = next(csv.reader(fh))
            id_cols = [c for c in gi.ID_COLS if c in header]
            cols = id_cols + [c for c in ("ENTREZID", "SYMBOL") if c in header]
            for r in rows.itertuples():
                lab = f"({r.group_a})v({r.group_b})"
                cols += [c for c in ("Stat_" + lab, "T.stat_" + lab, "Log2fc_" + lab, "P.value_" + lab, "Adj.p.value_" + lab,
                                     f"Group.Mean_({r.group_a})", f"Group.Mean_({r.group_b})") if c in header]
            df = pd.read_csv(inputs.WORK / table, usecols=list(dict.fromkeys(cols)), dtype=str, keep_default_na=False,
                             na_filter=False, low_memory=False)
            n = len(df)
            ids = (df[id_cols].agg("|".join, axis=1) if id_cols else pd.Series([""] * n)).tolist()
            entrez = df["ENTREZID"].tolist() if "ENTREZID" in df else [""] * n
            symbol = df["SYMBOL"].str.strip().tolist() if "SYMBOL" in df else [""] * n
            row, gene = [], []
            for i in range(n):
                for h in resolver.resolve(ids[i].strip("|"), entrez[i], symbol[i])[1]:
                    if hg.sym[h] in wanted:
                        row.append(i)
                        gene.append(hg.sym[h])
            row, gene = np.asarray(row, dtype=np.int64), np.asarray(gene, dtype=object)
            for r in rows.itertuples():
                lab = f"({r.group_a})v({r.group_b})"
                stat, keep, _ = rl.rows_kept(df, header, lab, r.group_a, r.group_b)
                stat = stat.to_numpy(float)
                lfc = rl.numeric(df["Log2fc_" + lab]).to_numpy(float) if "Log2fc_" + lab in df else np.full(n, np.nan)
                k = keep.to_numpy()[row] if len(row) else np.zeros(0, bool)
                d = pd.DataFrame({"gene": gene[k], "stat": stat[row[k]], "log2fc": lfc[row[k]], "row": row[k]})
                d["size"] = d.stat.abs()
                d = d.sort_values(["size", "row"], ascending=[False, True], kind="mergesort").drop_duplicates("gene")
                d["gene"] = d.gene.map(lambda s: listed.get(s, s))
                out.append(d[["gene", "log2fc", "stat"]].assign(comparison_id=r.comparison_id))
    return pd.concat(out, ignore_index=True)


def combine(d, keys):
    """Studies combined per key from comparison rows with log2fc, se, pval, N and accession."""
    study = ma.within(d.rename(columns={"log2fc": "NES"}), ["accession"] + keys)
    d = d.assign(variance=d.se ** 2)
    variance = d.groupby(["accession"] + keys).apply(lambda g: np.average(g.variance, weights=g.N), include_groups=False)
    study = study.merge(variance.rename("variance").reset_index(), on=["accession"] + keys)
    rows = []
    for key, g in study.groupby(keys):
        y, v = g.NES.values.astype(float), g.variance.values.astype(float)
        if len(y) == 1:
            score, p, lo, hi = y[0], g.pval.values[0], np.nan, np.nan
        else:
            score, var, df, _ = ma.random_effects(y, v)
            se = np.sqrt(var)
            p = 2 * tdist.sf(abs(score / se), df) if se > 0 else np.nan
            q = tdist.ppf(0.975, df)
            lo, hi = score - q * se, score + q * se
        rows.append(dict(zip(keys, key), log2fc=score, p=p, n_studies=len(y), lo=lo, hi=hi))
    return pd.DataFrame(rows)


def main():
    modules = inputs.manifest("module-genes.tsv", keep_default_na=False)
    cols = columns()
    c = inputs.comparisons()
    c["N"] = c.n_a + c.n_b
    comparisons = c.drop(columns="tissue").merge(cols[["comparison_id"] + COLUMN], on="comparison_id")
    genes = comparison_genes(comparisons, sorted(modules.gene.unique()))
    out = inputs.OUT / "gene-level"
    out.mkdir(parents=True, exist_ok=True)
    genes.to_csv(out / "comparison-genes.tsv.gz", sep="\t", index=False)
    d = genes[genes.log2fc.notna() & genes.stat.notna() & (genes.stat != 0)].copy()
    d["se"] = (d.log2fc / d.stat).abs()
    d["pval"] = 2 * norm.sf(d.stat.abs())
    d = d.merge(comparisons[["comparison_id", "accession", "N"] + COLUMN], on="comparison_id").merge(modules, on="gene")
    cells = combine(d, COLUMN + ["module", "group", "gene"])
    cells["fdr"] = cells.groupby(COLUMN).p.transform(ma.bh)
    mouse = cells[cells.tier != "human"]
    rank = mouse.assign(significant=mouse.fdr <= inputs.FDR, size=mouse.log2fc.abs()).groupby(["module", "gene"]).agg(
        n_significant=("significant", "sum"), mean_size=("size", "mean")).reset_index()
    top = rank.sort_values(["module", "n_significant", "mean_size"], ascending=[True, False, False]).groupby("module").head(N_SHOWN)
    cells["shown"] = cells.gene.isin(top.gene)
    inputs.write(cells, "gene-level/genes-by-tissue.tsv")


if __name__ == "__main__":
    main()
