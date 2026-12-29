"""Gene symbol (and gene identifiers) of the features of the tables we model ourselves.

GeneLab tables carry SYMBOL and ENTREZID columns; the tables computed here get the same columns
from the platform description of the study, from a Bioconductor annotation package, or, for RNA-seq
counts, from GeneLab differential expression tables of the same organism. A feature with several
genes has the symbols joined by "|"; such features are not used in the ranked lists.
"""
import csv
import io
import os
import re
import subprocess
import sys
from pathlib import Path

import pandas as pd

import study_files as sf

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PLATFORMS = ROOT / "work" / "reference" / "geo-platforms"
WORK = ROOT / "work" / "model-inputs" / "identifier-maps"
RSCRIPT = os.environ.get("RSCRIPT", "Rscript")
ORG_PACKAGE = {"Homo sapiens": "org.Hs.eg.db", "Mus musculus": "org.Mm.eg.db",
               "Caenorhabditis elegans": "org.Ce.eg.db", "Arabidopsis thaliana": "org.At.tair.db"}
NO_SYMBOL = {"", "NA", "N/A", "na", "#N/A", "NULL", "null"}   # "nan" is a fly gene


def bioconductor(package, key_type, keys):
    """key -> SYMBOL, ENTREZID (table indexed by key) from a Bioconductor annotation package."""
    WORK.mkdir(parents=True, exist_ok=True)
    keys_file = WORK / f"{package}_{key_type}_keys.txt"
    out_file = WORK / f"{package}_{key_type}.tsv"
    keys_file.write_text("\n".join(sorted({k for k in keys if isinstance(k, str) and k})) + "\n")
    run = subprocess.run([RSCRIPT, str(HERE / "bioconductor_ids.R"), package, key_type, str(keys_file), str(out_file)],
                         capture_output=True, text=True)
    if run.returncode:
        raise RuntimeError(run.stderr[-2000:])
    print("  " + run.stderr.strip().splitlines()[-1], file=sys.stderr)
    return pd.read_csv(out_file, sep="\t", dtype=str, keep_default_na=False).set_index("key")


def from_package(identifiers, package, key_type, strip_version=False):
    """Annotation of every identifier with one key each (the identifier itself)."""
    base = [sf.without_suffix(i) for i in identifiers]
    keys = [re.sub(r"\.\d+$", "", b) for b in base] if strip_version else base
    table = bioconductor(package, key_type, keys).reindex(keys).fillna("")
    table.index = identifiers
    return table[["SYMBOL", "ENTREZID"]]


def symbols_of_accessions(accessions, organism, key_type="ACCNUM"):
    """Series of sequence accessions (one or several per cell, with or without version) ->
    Series of gene symbols; several genes joined by '|' in the order of the accessions."""
    split = accessions.fillna("").map(
        lambda v: [re.sub(r"\.\d+$", "", x.strip()) for x in re.split(r"[,|;]", v) if x.strip()])
    symbol = bioconductor(ORG_PACKAGE[organism], key_type, [k for keys in split for k in keys])["SYMBOL"].to_dict()

    def joined(keys):
        out = []
        for k in keys:
            for s in symbol.get(k, "").split("|"):
                if s and s not in out:
                    out.append(s)
        return "|".join(out)
    return split.map(joined)


def uniprot_accession(protein_ids):
    """Leading UniProt accession of a protein group ('sp|P12345|NAME;...' or 'P12345;...')."""
    first = str(protein_ids).split(";")[0].strip()
    m = re.match(r"^(?:sp|tr)\|([^|]+)\|", first)
    return m.group(1) if m else first


def first_given(candidates):
    """First non-empty value per row over several Series."""
    out = candidates[0].fillna("")
    for s in candidates[1:]:
        out = out.where(out != "", s.reindex(out.index).fillna(""))
    return out


def arrayexpress_design(path):
    """Array design file (ADF) of ArrayExpress."""
    lines = [line.rstrip("\r") for line in re.split(r"\r\n|\r|\n", open(path, encoding="latin-1").read())]
    start = next(i for i, line in enumerate(lines) if line.startswith(("Reporter Name", "Block Column")))
    return pd.read_csv(io.StringIO("\n".join(lines[start:])), sep="\t", dtype=str, keep_default_na=False)


def geo_platform(accession):
    """Platform table of a GEO platform record (full SOFT text, reference/geo-platforms/<GPL>/)."""
    lines = sf.text_lines(PLATFORMS / accession / f"{accession}.full.txt")
    begin = next(i for i, line in enumerate(lines) if line.startswith("!platform_table_begin"))
    end = next(i for i, line in enumerate(lines) if line.startswith("!platform_table_end"))
    return pd.read_csv(io.StringIO("\n".join(lines[begin + 1:end])), sep="\t", dtype=str, keep_default_na=False)


def per_probe(identifiers, **columns):
    """Table indexed by the identifiers of the expression table, from Series indexed by probe."""
    base = [sf.without_suffix(i) for i in identifiers]
    return pd.DataFrame({name: values.reindex(base).fillna("").values for name, values in columns.items()},
                        index=identifiers)


def arabidopsis_symbols(loci):
    """AGI locus codes ('|'-joined) -> first symbol of each locus in org.At.tair.db, else the locus."""
    symbol = bioconductor("org.At.tair.db", "TAIR", [k for v in loci for k in v.split("|") if k])["SYMBOL"].to_dict()
    return loci.map(lambda v: "|".join(dict.fromkeys(
        (symbol.get(k, "").split("|")[0] or k) for k in v.split("|") if k)))


def genelab_gene_table(tables, id_column):
    """Gene identifier -> SYMBOL, ENTREZID from GeneLab differential expression tables of one
    organism, read in the given order; the first table that gives a symbol for a gene is used."""
    parts = []
    for path in tables:
        with open(path, newline="") as fh:
            header = next(csv.reader(fh))
        columns = [c for c in (id_column, "SYMBOL", "ENTREZID") if c in header]
        parts.append(pd.read_csv(path, usecols=columns, dtype=str, keep_default_na=False))
    table = pd.concat(parts, ignore_index=True)
    table = table[~table["SYMBOL"].str.strip().isin(NO_SYMBOL)]
    return table.drop_duplicates(id_column, keep="first").set_index(id_column)
