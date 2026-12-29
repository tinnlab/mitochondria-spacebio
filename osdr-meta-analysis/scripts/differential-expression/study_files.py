"""Readers for the expression files that the differential expression models start from.

Every reader returns a table of numbers with one row per feature (gene, transcript, probe or
protein) and one column per sample, array or sequencing lane, indexed by the feature identifier.
"""
import io
import re
from collections import Counter

import pandas as pd


def text_lines(path):
    with open(path, encoding="utf-8", errors="replace", newline=None) as fh:
        return fh.read().split("\n")


def table_from_lines(lines, start, sep, stop=None):
    body = lines[start:]
    if stop:
        body = body[:next((k for k, line in enumerate(body) if stop(line)), len(body))]
    return pd.read_csv(io.StringIO("\n".join(body)), sep=sep, dtype=str, keep_default_na=False, quotechar='"')


def numbers(table):
    """Text to numbers: thousands separators removed; NULL, NA and empty cells are missing."""
    return table.astype(str).apply(lambda s: pd.to_numeric(
        s.str.replace(",", "", regex=False).replace({"NULL": "", "null": "", "NA": ""}), errors="coerce"))


def distinct(identifiers):
    """Repeated identifiers get a suffix ('X', 'X#2', 'X#3') so that every row keeps its own name."""
    seen = Counter()
    out = []
    for i in identifiers:
        seen[i] += 1
        out.append(i if seen[i] == 1 else f"{i}#{seen[i]}")
    return out


def without_suffix(identifier):
    return re.sub(r"#\d+$", "", str(identifier))


def geo_sample_tables(folder, pattern, id_column, value_column="VALUE"):
    """One GEO table per sample (files named GSM<number>...): a column per GSM accession."""
    columns = {}
    for path in sorted(p for p in folder.rglob(pattern) if p.is_file() and not p.name.endswith(".gz")):
        lines = text_lines(path)
        start = next(i for i, line in enumerate(lines) if line.split("\t")[0].strip().strip('"') == id_column)
        table = table_from_lines(lines, start, "\t")
        table = table[table[id_column].astype(str).str.len() > 0]
        sample = re.search(r"GSM\d+", path.name).group(0)
        columns[sample] = pd.Series(table[value_column].values, index=distinct(table[id_column].values))
    return numbers(pd.concat(columns, axis=1))


def delimited_matrix(path, sep, header_starts, value_pattern, id_column=None, skip_lines=0, stop=None,
                     distinct_ids=False, header_has=""):
    """A text matrix. The header is the first line that starts with `header_starts` (and contains
    `header_has`); a column is a sample when its name matches `value_pattern`, and the first group
    of the pattern names it."""
    lines = text_lines(path)[skip_lines:]
    start = next(i for i, line in enumerate(lines) if line.startswith(header_starts) and header_has in line)
    table = table_from_lines(lines, start, sep, stop)
    table.columns = [c.strip().strip('"') for c in table.columns]
    id_column = id_column or table.columns[0]
    keep = {}
    for c in table.columns:
        m = re.search(value_pattern, c)
        if m and c != id_column:
            keep[m.group(1)] = c
    out = table[list(keep.values())].copy()
    out.columns = list(keep)
    out.index = distinct(table[id_column].values) if distinct_ids else table[id_column].values
    return numbers(out)


def geo_series_matrix(path):
    return delimited_matrix(path, "\t", ('"ID_REF"', "ID_REF"), r"^(GSM\d+)$", header_has="GSM",
                            stop=lambda line: line.startswith("!series_matrix_table_end"))


def count_files(folder, pattern, column):
    """One headerless tab-separated file per sample: identifier in the first column, the count in
    column `column` (counted from 0). Columns are named by the file name without its extension."""
    columns = {}
    for path in sorted(folder.glob(pattern)):
        table = pd.read_csv(path, sep="\t", header=None, dtype=str)
        columns[path.stem] = pd.Series(table[column].values, index=distinct(table[0].values))
    return numbers(pd.concat(columns, axis=1))


def genelab_probe_sets(path):
    """GeneLab normalised probe-set expression table: (annotation rows, expression per probe set).
    The table has one row per probe set and Ensembl gene; expression is repeated on those rows."""
    table = pd.read_csv(path, low_memory=False)
    return table, table.drop_duplicates("ProbesetID").set_index("ProbesetID")


def rsem_gene_results(folder, samples):
    """Expected counts and effective lengths from the GeneLab RSEM gene results of each sample."""
    files = [p for p in folder.glob("*.genes.results") if "rRNArm" not in p.name]
    counts, lengths = {}, {}
    for sample in samples:
        hit = [p for p in files if p.name.endswith(f"_{sample}_GLbulkRNAseq.genes.results")
               or p.name.endswith(f"_{sample}.genes.results")]
        if len(hit) != 1:
            raise RuntimeError(f"{folder.name}: RSEM gene results for {sample}: {[h.name for h in hit]}")
        table = pd.read_csv(hit[0], sep="\t", usecols=["gene_id", "expected_count", "effective_length"],
                            index_col="gene_id")
        counts[sample] = table["expected_count"]
        lengths[sample] = table["effective_length"]
    return pd.DataFrame(counts), pd.DataFrame(lengths)


def spreadsheet_rows(path, sheet):
    """Rows of one sheet of an .xlsx file as lists of text, read from the XML of the file (the
    protein spreadsheet of OSD-715 is not read correctly by openpyxl)."""
    import xml.etree.ElementTree as ET
    import zipfile
    main = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
    ns = {"m": main}
    archive = zipfile.ZipFile(path)
    shared = []
    if "xl/sharedStrings.xml" in archive.namelist():
        for item in ET.fromstring(archive.read("xl/sharedStrings.xml")).findall("m:si", ns):
            shared.append("".join(t.text or "" for t in item.iter("{%s}t" % main)))
    targets = {r.get("Id"): r.get("Target") for r in ET.fromstring(archive.read("xl/_rels/workbook.xml.rels"))}
    relation = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"
    target = next(targets[s.get(relation)] for s in ET.fromstring(archive.read("xl/workbook.xml")).find("m:sheets", ns)
                  if s.get("name") == sheet).lstrip("/")
    target = target if target.startswith("xl/") else "xl/" + target

    def column(reference):
        n = 0
        for letter in re.match(r"[A-Z]+", reference).group(0):
            n = n * 26 + ord(letter) - 64
        return n - 1
    rows = []
    with archive.open(target) as fh:
        for _, element in ET.iterparse(fh, events=("end",)):
            if element.tag != "{%s}row" % main:
                continue
            cells = {}
            for cell in element.findall("m:c", ns):
                value = cell.find("m:v", ns)
                text = None
                if cell.get("t") == "s" and value is not None:
                    text = shared[int(value.text)]
                elif cell.get("t") == "inlineStr":
                    text = "".join(t.text or "" for t in cell.iter("{%s}t" % main))
                elif value is not None:
                    text = value.text
                cells[column(cell.get("r"))] = text or ""
            rows.append([cells.get(i, "") for i in range(max(cells) + 1)] if cells else [])
            element.clear()
    return rows


def maxquant_protein_groups(path, sheet):
    """MaxQuant protein groups from a sheet of a spreadsheet whose second row is the header:
    log2 of the positive 'LFQ intensity <sample>' values (zero is missing), one column per sample,
    indexed by the list of protein identifiers of the group; and the 'Gene names' column. Reverse
    hits, potential contaminants and proteins only identified by site are removed."""
    import numpy as np
    rows = spreadsheet_rows(path, sheet)
    header = rows[1]
    seen = Counter()
    names = []
    for h in header:   # the sheet has two 'Protein IDs' columns: leading protein, then the full list
        seen[h] += 1
        names.append(h if seen[h] == 1 else f"{h}.{seen[h] - 1}")
    table = pd.DataFrame([(r + [""] * (len(names) - len(r)))[:len(names)] for r in rows[2:] if any(v != "" for v in r)],
                         columns=names)
    for column in ("Reverse", "Potential contaminant", "Only identified by site"):
        if column in table.columns:
            table = table[table[column].str.strip() != "+"]
    if "Protein IDs.1" in table.columns:
        table["Protein IDs"] = table["Protein IDs.1"]
    table = table.drop_duplicates("Protein IDs").set_index("Protein IDs")
    lfq = [c for c in table.columns if c.startswith("LFQ intensity ")]
    values = table[lfq].apply(lambda s: pd.to_numeric(s.replace({"": np.nan}), errors="coerce")).astype(float)
    values = np.log2(values.where(values > 0))
    values.columns = [c[len("LFQ intensity "):] for c in lfq]
    return values, table["Gene names"].astype(str)
