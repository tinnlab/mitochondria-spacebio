"""Ranked gene list for each comparison of a comparison manifest.

Input: the differential expression table of the comparison (column `de_table`), in the GeneLab
column layout: Stat_<contrast> (DESeq2 Wald statistic) or T.stat_<contrast> (limma moderated t),
P.value_, Adj.p.value_, Group.Mean_ and the gene identifier columns. <contrast> is
"(group A)v(group B)".

Rules
  - Rows need a finite statistic.
  - DESeq2 tables: rows with a missing p value, a missing adjusted p value, or a mean normalised
    count below 10 in both groups are left out.
  - One key per gene:
      mouse, fly, worm   the gene symbol of the table (rows without a symbol are left out);
      Arabidopsis        the AGI locus, from the identifier columns (rows that give no locus or
                         more than one are left out);
      human              the current HGNC symbol, from the identifier columns, then the symbol.
    Protein tables (mouse, fly): the UniProt accession gives the gene (the leading accession of a
    protein group, else all accessions when they agree), else the symbol of the table (current
    symbol, alternative name, or name of a mitochondrial-DNA gene). The key is the name of the gene
    in gene-sets/gene-names/<organism>.tsv; a protein whose gene has no name there keeps its symbol.
  - Several rows with the same key: the row with the largest absolute statistic is kept.
  - The list is sorted by the statistic, largest first.

Output: work/<name>/<accession>/<group A>_vs_<group B>.rnk (key <TAB> statistic) and
work/<name>/ranked-lists.tsv (one row per comparison: file, number of genes, rows left out).

Usage:
  python make_ranked_lists.py [--accession OSD-1 ...]
      the comparisons of manifest/comparisons.tsv; output work/ranked-lists/
  python make_ranked_lists.py --comparisons protein-comparisons.tsv --name ranked-lists-proteins
      the protein comparisons
"""
import argparse
import csv
import gzip
import hashlib
import re
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gene_ids as gi  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
WORK = ROOT / "work"
MIN_MEAN = 10.0


def numeric(x):
    return pd.to_numeric(x.replace({"": np.nan, "NA": np.nan, "NaN": np.nan}), errors="coerce")


def file_name(group_a, group_b, used):
    s = f"{group_a}_vs_{group_b}".replace("&", "and")
    s = re.sub(r"[^A-Za-z0-9._-]+", "_", s)
    s = re.sub(r"_+", "_", s).strip("_.")
    if len(s) > 150:
        s = s[:140] + "_" + hashlib.sha1(f"{group_a}|{group_b}".encode()).hexdigest()[:8]
    base, k = s, 2
    while s.lower() in used:
        s, k = f"{base}_{k}", k + 1
    used.add(s.lower())
    return s + ".rnk"


def rows_kept(df, header, label, group_a, group_b):
    """Statistic and the rows that pass the filters. Returns (statistic, keep, counts)."""
    deseq = "Stat_" + label in header
    s = numeric(df[("Stat_" if deseq else "T.stat_") + label])
    keep = s.notna() & np.isfinite(s)
    n = dict(n_rows=len(df), n_finite=int(keep.sum()), n_no_p=0, n_no_adjusted_p=0, n_low_count=0)
    if deseq:
        p = numeric(df["P.value_" + label])
        q = numeric(df["Adj.p.value_" + label])
        n["n_no_p"] = int((keep & p.isna()).sum())
        n["n_no_adjusted_p"] = int((keep & p.notna() & q.isna()).sum())
        keep = keep & p.notna() & q.notna()
        highest = np.fmax(numeric(df[f"Group.Mean_({group_a})"]), numeric(df[f"Group.Mean_({group_b})"]))
        n["n_low_count"] = int((keep & ~(highest >= MIN_MEAN)).sum())
        keep = keep & (highest >= MIN_MEAN)
    return s, keep, n


def collapse(key, stat, keep):
    """Largest |statistic| per key (first row on ties), sorted by the statistic, largest first."""
    d = pd.DataFrame({"key": key[keep], "stat": stat[keep]})
    d = d.assign(a=d["stat"].abs()).sort_values("a", ascending=False, kind="mergesort")
    d = d[~d["key"].duplicated(keep="first")]
    return d.sort_values("stat", ascending=False, kind="mergesort")[["key", "stat"]]


MT_NAME = {"ND1": "nd1", "ND2": "nd2", "ND3": "nd3", "ND4": "nd4", "ND4L": "nd4l", "ND5": "nd5", "ND6": "nd6",
           "CO1": "co1", "COX1": "co1", "COI": "co1", "CO2": "co2", "COX2": "co2", "COII": "co2",
           "CO3": "co3", "COX3": "co3", "COIII": "co3", "ATP6": "atp6", "ATP8": "atp8", "CYTB": "cytb",
           "CYB": "cytb", "COB": "cytb"}


def mt_name(symbol):
    """'mt-Co1', 'mt:CoI', 'Mtco1', 'MT-CO1' -> 'co1'. A name without prefix counts only in capitals
    ('COX2', 'ND1'), so that mouse 'Cox2' (an alias of Ptgs2) is not taken."""
    s = symbol.strip()
    if re.match(r"^mt[-:]?", s, re.I):
        return MT_NAME.get(re.sub(r"^mt[-:]?", "", s, flags=re.I).upper())
    return MT_NAME.get(s) if s.isupper() else None


class ProteinKeys:
    """Key of each protein row of a mouse or fly table."""

    def __init__(self, org):
        self.acc2gene, _, uniprot_names = gi.load_uniprot(org)
        folder = {"mouse": "mouse", "fly": "fly"}[org]
        names = pd.read_csv(ROOT / "gene-sets" / "gene-names" / f"{folder}.tsv", sep="\t", dtype=str,
                            keep_default_na=False)
        self.name = dict(zip(names.gene, names.name))
        genes_of = defaultdict(set)
        for g, n in self.name.items():
            genes_of[n].add(g)
        self.current = defaultdict(set)
        for n, gs in genes_of.items():
            if len(gs) == 1:
                self.current[n] |= gs
        with gzip.open(gi.ORTH / "hcop" / gi.HCOP_FILE[org], "rt") as fh:
            next(fh)
            for line in fh:
                c = line.rstrip("\n").split("\t")
                genes = [x for x in c[8].split(",") if x != "-"]
                if not genes and org != "mouse":
                    genes = [x for x in c[9].split(",") if x != "-"]
                if c[11] != "-":
                    for g in genes:
                        self.current[c[11]].add(g)
        for n, accs in uniprot_names.items():
            gs = set().union(*(self.acc2gene.get(a, set()) for a in accs))
            if n not in self.current and len(gs) == 1:
                self.current[n] = gs
        self.alternative = defaultdict(set)
        for g, alt in zip(names.gene, names.alternative_names):
            for a in filter(None, alt.split(" ;; ")):
                for x in a.split("|"):
                    self.alternative[x].add(g)
        self.mt = {}
        for s, gs in list(self.current.items()):
            if len(gs) == 1 and re.match(r"^mt[-:]", s, re.I) and mt_name(s):
                self.mt.setdefault(mt_name(s), next(iter(gs)))

    @staticmethod
    def accessions(v):
        out = []
        for x in re.split(r"[;,]", str(v)):
            x = x.strip()
            if x:
                out.append((x.split("|")[1] if x.count("|") == 2 else x).split("-")[0])
        return out

    def gene(self, ids, symbol):
        acc = self.accessions(ids)
        if acc:
            g = self.acc2gene.get(acc[0], set())
            if len(g) == 1:
                return next(iter(g))
            g = set().union(*(self.acc2gene.get(a, set()) for a in acc))
            if len(g) == 1:
                return next(iter(g))
        symbols = [s.strip() for s in re.split(r"[;|]", str(symbol)) if s.strip() and s.strip() not in gi.SYMBOL_NA]
        for table in (self.current, self.alternative):
            g = set()
            for s in symbols:
                g |= table.get(s, set())
            if len(g) == 1:
                return next(iter(g))
        for s in symbols:
            if mt_name(s) in self.mt:
                return self.mt[mt_name(s)]
        return None

    def key(self, ids, symbol):
        g = self.gene(ids, symbol)
        if g and g in self.name:
            return self.name[g]
        first = next((s.strip() for s in re.split(r"[;|]", symbol) if s.strip() and s.strip() not in gi.SYMBOL_NA), "")
        return first or (self.accessions(ids) or [ids])[0]


def human_list(df, stat, keep, resolver, ids, entrez, symbol):
    """Rows keyed by HGNC gene. A row can resolve to no gene (left out) or to one."""
    idx, target = [], []
    for i in range(len(df)):
        _, hgnc, _ = resolver.resolve(ids[i].strip("|"), entrez[i], symbol[i])
        for h in hgnc:
            idx.append(i)
            target.append(h)
    idx = np.asarray(idx, dtype=np.int64)
    code, uniq = pd.factorize(pd.Series(target, dtype=object))
    s = stat.to_numpy(float)
    k = keep.to_numpy()[idx] if len(idx) else np.zeros(0, bool)
    t, v = code[k], s[idx[k]]
    order = np.lexsort((np.arange(len(v)), -np.abs(v)))
    t, v = t[order], v[order]
    _, first = np.unique(t, return_index=True)
    t, v = t[first], v[first]
    order = np.lexsort((np.arange(len(v)), -v))
    sym = np.array([resolver.hg.sym[h] for h in uniq], dtype=object)
    return pd.DataFrame({"key": sym[t[order]], "stat": v[order]})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--comparisons", default="comparisons.tsv", help="file in manifest/")
    ap.add_argument("--name", default="ranked-lists", help="output folder in work/")
    ap.add_argument("--accession", nargs="*")
    a = ap.parse_args()
    out_folder = WORK / a.name
    comp = pd.read_csv(ROOT / "manifest" / a.comparisons, sep="\t", dtype=str, keep_default_na=False)
    if a.accession:
        comp = comp[comp.accession.isin(a.accession)]
    hg = gi.Hgnc()
    resolver, proteins = {}, {}
    records, used = [], {}
    for table, rows in comp.groupby("de_table", sort=True):
        org = gi.ORG[rows.organism.iloc[0]]
        with open(WORK / table, newline="") as fh:
            header = next(csv.reader(fh))
        id_cols = [c for c in gi.ID_COLS if c in header]
        cols = id_cols + [c for c in ("ENTREZID", "SYMBOL") if c in header]
        for r in rows.itertuples():
            lab = f"({r.group_a})v({r.group_b})"
            cols += [c for c in ("Stat_" + lab, "T.stat_" + lab, "P.value_" + lab, "Adj.p.value_" + lab,
                                 f"Group.Mean_({r.group_a})", f"Group.Mean_({r.group_b})") if c in header]
        df = pd.read_csv(WORK / table, usecols=list(dict.fromkeys(cols)), dtype=str, keep_default_na=False,
                         na_filter=False, low_memory=False)
        n = len(df)
        ids = (df[id_cols].agg("|".join, axis=1) if id_cols else pd.Series([""] * n))
        symbol = df["SYMBOL"].str.strip() if "SYMBOL" in df else pd.Series([""] * n)
        if org in ("human", "plant") and org not in resolver:
            resolver[org] = gi.Resolver(org, gi.Orthology(org, hg))
        if org == "plant":
            key = []
            for v, s in zip(ids.str.strip("|"), symbol):
                loci = resolver[org].native_from_ids(gi.split_multi(v, "|;")) if v else set()
                if not loci and s and gi.AGI_RE.match(s):
                    loci = {s.upper()}
                key.append(next(iter(loci)) if len(loci) == 1 else "")
            key = pd.Series(key, dtype=object, index=df.index)
        elif rows.assay.iloc[0] == "proteomics":
            if org not in proteins:
                proteins[org] = ProteinKeys(org)
            key = pd.Series([proteins[org].key(v, s) for v, s in zip(df[id_cols[0]], df["SYMBOL"])],
                            dtype=object, index=df.index)
        elif org != "human":
            key = symbol
        for r in rows.itertuples():
            lab = f"({r.group_a})v({r.group_b})"
            stat, keep, counts = rows_kept(df, header, lab, r.group_a, r.group_b)
            if org == "human":
                entrez = df["ENTREZID"].tolist() if "ENTREZID" in df else [""] * n
                out = human_list(df, stat, keep, resolver[org], ids.tolist(), entrez, symbol.tolist())
            else:
                out = collapse(key, stat, keep & ~key.isin(gi.SYMBOL_NA))
            fp = out_folder / r.accession / file_name(r.group_a, r.group_b, used.setdefault(r.accession, set()))
            fp.parent.mkdir(parents=True, exist_ok=True)
            with open(fp, "w", newline="") as fh:
                for g, v in zip(out["key"], out["stat"]):
                    fh.write(f"{g}\t{v:.10g}\n")
            records.append(dict(comparison_id=r.comparison_id, ranked_list=str(fp.relative_to(WORK)),
                                n_genes=len(out), **counts))
    res = pd.DataFrame(records)
    idx = out_folder / "ranked-lists.tsv"
    if a.accession and idx.exists():
        old = pd.read_csv(idx, sep="\t", dtype=str, keep_default_na=False)
        res = pd.concat([old[~old.comparison_id.isin(res.comparison_id)], res.astype(str)], ignore_index=True)
    res.to_csv(idx, sep="\t", index=False)
    print(f"{len(records)} ranked lists written to {out_folder}")


if __name__ == "__main__":
    main()
