"""Dose, radiation, duration, time to sampling and age of each comparison, from the study metadata.

For each comparison of manifest/comparisons.tsv, the samples of group A and of group B are the
samples of the ISA study table (s_*.txt of the ISA archive of the study) whose factor values match
the group label. For those samples the script reads the columns on dose, dose rate, radiation type
and energy, linear energy transfer, duration, time to sampling and age (Factor Value, Parameter
Value, Characteristics or Comment columns, with their Unit column) and lists the distinct values of
each group, each followed by the name of its column in [brackets]. Values are as recorded in the
study metadata; nothing is filled in.

Matching of a group label to samples, in this order: the factor values of the sample equal the
label (with or without units); the label is part of the factor values; every factor value of the
sample is found in the label (the samples with the most factor values are kept).

Output: manifest/comparison-exposure.tsv
Usage: python comparison_exposure.py
"""
import io
import re
import zipfile
from collections import defaultdict
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
DOWNLOADS = ROOT / "work" / "downloads"

# field and the pattern of the column names it is read from; the first field that matches is used
FIELDS = [
    ("dose_rate", r"dose rate"),
    ("dose", r"absorbed (radiation )?dose|total absorbed dose|radiation dose$|^dose$"),
    ("radiation_type", r"ionizing radiation( categorized by source| source| device or source)?$|ion species|radiation type"),
    ("radiation_energy", r"ionizing radiation energy"),
    ("let", r"linear energy transfer"),
    ("time_to_sampling", r"time of sample collection|time between landing|recovery duration|time after|"
                         r"euthanasia location|^time$"),
    ("duration", r"duration|hindlimb unloading duration|bed rest duration|growth time"),
    ("age", r"^age|age at"),
]
PATTERNS = [(field, re.compile(pattern, re.I)) for field, pattern in FIELDS]
NOT_USED = re.compile(r"light treatment|storage|^not (applicable|available)$", re.I)
EMPTY = re.compile(r"^(|nan|not applicable|not available|n/?a|none)$", re.I)


def field_of(column):
    if NOT_USED.search(column):
        return None
    return next((field for field, pattern in PATTERNS if pattern.search(column)), None)


def key(label):
    """Set of the factor values of a label 'value & value & ...' (lower case; 'none' left out)."""
    values = (re.sub(r"\s+", " ", v).strip().lower() for v in re.split(r"\s*&\s*", str(label)))
    return frozenset(v for v in values if v and v != "none")


def study_samples(accession):
    """One entry per sample of the ISA study table: factor-value keys (without and with units) and
    the values of each field."""
    archive = sorted((DOWNLOADS / accession).glob("*ISA*.zip"))[0]
    with zipfile.ZipFile(archive) as z:
        table = [n for n in z.namelist() if n.split("/")[-1].startswith("s_")][0]
        d = pd.read_csv(io.BytesIO(z.read(table)), sep="\t", dtype=str, header=None).fillna("")
    header = [str(h).strip() for h in d.iloc[0]]
    d = d.iloc[1:].reset_index(drop=True)
    factors, columns = [], []
    for k, name in enumerate(header):
        m = re.match(r"^(Factor Value|Parameter Value|Characteristics|Comment)\[(.+)\]$", name)
        if not m:
            continue
        unit = k + 1 if k + 1 < len(header) and header[k + 1].startswith("Unit") else None
        if m.group(1) == "Factor Value":
            factors.append((k, unit))
        field = field_of(m.group(2).strip())
        if field:
            columns.append((field, m.group(2).strip(), k, unit))
    samples = []
    for _, r in d.iterrows():
        plain = " & ".join(str(r[k]).strip() for k, _ in factors)
        with_units = " & ".join((str(r[k]).strip() + (" " + str(r[u]).strip() if u is not None and str(r[u]).strip() else "")).strip()
                                for k, u in factors)
        values, sources = defaultdict(set), defaultdict(set)
        for field, column, k, u in columns:
            v = str(r[k]).strip()
            if EMPTY.match(v):
                continue
            if u is not None and str(r[u]).strip() and not EMPTY.match(str(r[u]).strip()):
                v = f"{v} {str(r[u]).strip()}"
            values[field].add(f"{v} [{column}]")
            sources[field].add(column)
        samples.append(dict(keys=(key(plain), key(with_units)), values=values, sources=sources))
    return samples


def samples_of(samples, label):
    k = key(label)
    hit = [s for s in samples if k in s["keys"]]
    if not hit and k:
        hit = [s for s in samples if any(k < other for other in s["keys"])]
    if not hit and k:
        def in_label(value):
            return any(value == part or part.startswith(value + " ") or re.search(r"\b" + re.escape(value) + r"\b", part)
                       for part in k)
        hit = [s for s in samples if s["keys"][0] and all(in_label(v) for v in s["keys"][0])]
        if hit:
            most = max(len(s["keys"][0]) for s in hit)
            hit = [s for s in hit if len(s["keys"][0]) == most]
    return hit


def distinct(samples, field):
    return "; ".join(sorted(set().union(*[s["values"].get(field, set()) for s in samples]))) if samples else ""


def main():
    comparisons = pd.read_csv(ROOT / "manifest" / "comparisons.tsv", sep="\t", dtype=str, keep_default_na=False)
    studies, rows = {}, []
    for c in comparisons.itertuples():
        if c.accession not in studies:
            studies[c.accession] = study_samples(c.accession)
        a, b = samples_of(studies[c.accession], c.group_a), samples_of(studies[c.accession], c.group_b)
        row = dict(comparison_id=c.comparison_id, accession=c.accession, organism=c.organism, exposure=c.exposure,
                   tissue=c.tissue, n_isa_samples_A=len(a), n_isa_samples_B=len(b))
        for field, _ in FIELDS:
            row[f"{field}_A"] = distinct(a, field)
            row[f"{field}_B"] = distinct(b, field)
        row["source_columns"] = "; ".join(sorted(set().union(*[s["sources"].get(field, set())
                                                               for s in a + b for field, _ in FIELDS])))
        rows.append(row)
    out = ROOT / "manifest" / "comparison-exposure.tsv"
    pd.DataFrame(rows).to_csv(out, sep="\t", index=False)
    print(f"{out.name}: {len(rows)} comparisons; group A matched to samples in "
          f"{sum(r['n_isa_samples_A'] > 0 for r in rows)}, group B in {sum(r['n_isa_samples_B'] > 0 for r in rows)}")


if __name__ == "__main__":
    main()
