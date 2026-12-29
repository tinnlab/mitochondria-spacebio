"""Model inputs for the differential expression tables that are computed here.

For most studies the comparisons use the differential expression table of GeneLab. For the tables
listed in manifest/computed-tables.tsv there is no usable GeneLab table (the study has only an
expression matrix, or samples had to be left out or regrouped), and the table is computed from
GeneLab counts, GeneLab probe-set expression, GeneLab protein tables or the processed matrix
provided with the study.

This script reads the expression files of each such table and writes, to
work/model-inputs/<table>/:
    values.tsv       feature identifier, then one column per sample
    samples.tsv      sample, group (and covariates, the TMT plex, or the test and reference of
                     each array)
    comparisons.tsv  group_a, group_b: the comparisons of manifest/comparisons.tsv and
                     manifest/protein-comparisons.tsv on this table
    annotation.tsv   feature identifier, SYMBOL and other identifier columns
    lengths.tsv      effective gene length per sample (RSEM counts only)
The samples, their groups and the notes on each table are in manifest/model-samples.tsv and
manifest/computed-tables.tsv. run_models.py then fits the models.

Usage: python prepare_model_inputs.py [table ...]
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import feature_annotation as fa  # noqa: E402
import study_files as sf  # noqa: E402

ROOT = HERE.parents[1]
MANIFEST = ROOT / "manifest"
DOWNLOADS = ROOT / "work" / "downloads"
OUT = ROOT / "work" / "model-inputs"
AGI = r"^AT[1-5CM]G\d{5}"


# ----------------------------------------------------------------------------- arrays: one table per sample
def osd_32(folder, organism):
    values = sf.geo_sample_tables(folder, "extracted/GSM*_sample_table.txt", "Reporter Identifier")
    design = fa.arrayexpress_design(folder / "GLDS-32_microarray_A-GEOD-1698.adf.txt").set_index("Reporter Name")
    design = design[~design.index.duplicated()]
    genbank = design["Reporter Database Entry [genbank]"]
    platform = fa.geo_platform("GPL1698").set_index("ID")
    platform = platform[~platform.index.duplicated()]
    given = platform["Symbol"].str.strip()
    current = fa.bioconductor("org.Mm.eg.db", "ALIAS", list(given))["SYMBOL"].to_dict()
    # symbol of the platform record, replaced by the current symbol when the alias names one gene
    updated = given.map(lambda v: (current.get(v, "") if current.get(v, "") and "|" not in current.get(v, "") else v)
                        if v else "")
    symbol = fa.first_given([fa.symbols_of_accessions(genbank, organism), updated])
    return values, lambda ids: fa.per_probe(ids, GB_ACC=genbank, SYMBOL=symbol)


def osd_114(folder, organism):
    values = sf.geo_sample_tables(folder, "extracted/GSM*_processed.txt", "ID_REF")
    lines = sf.text_lines(folder / "GLDS-114_microarray_GPL21185-21174.txt")
    start = next(i for i, line in enumerate(lines) if line.startswith("ID\tCONTROL_TYPE"))
    platform = sf.table_from_lines(lines, start, "\t").set_index("ID")
    platform = platform[~platform.index.duplicated()]
    return values, lambda ids: fa.per_probe(ids, SYMBOL=platform["GENE_SYMBOL"], REFSEQ=platform["REFSEQ"])


def osd_144(folder, organism):
    values = sf.geo_sample_tables(folder, "extracted/GSM*_sample_table.txt", "Reporter Identifier")
    platform = fa.geo_platform("GPL17404").set_index("ID")
    locus = platform["ORF"].str.strip().str.upper().where(platform["ORF"].str.match(AGI, case=False, na=False), "")

    def annotation(ids):
        table = fa.per_probe(ids, TAIR=locus)
        table["SYMBOL"] = fa.arabidopsis_symbols(table["TAIR"])
        return table
    return values, annotation


def osd_174(folder, organism):
    values = sf.geo_sample_tables(folder, "extracted/GSM*_sample_table.txt", "Reporter Identifier")
    platform = fa.geo_platform("GPL13497").set_index("ID")
    platform = platform[~platform.index.duplicated()]
    by_refseq = fa.symbols_of_accessions(platform["REFSEQ"], organism, "REFSEQ")

    def annotation(ids):
        base = [sf.without_suffix(i) for i in ids]
        by_probe = fa.bioconductor("hgug4112a.db", "PROBEID", base)["SYMBOL"]
        symbol = fa.first_given([by_refseq, platform["GENE_SYMBOL"].str.strip()]).reindex(base).fillna("")
        symbol = fa.first_given([symbol, by_probe.reindex(base).fillna("")])
        table = fa.per_probe(ids, REFSEQ=platform["REFSEQ"])
        table["SYMBOL"] = symbol.values
        return table
    return values, annotation


def osd_175(folder, organism):
    values = sf.geo_sample_tables(folder, "extracted/GSM*_sample_table.txt", "Reporter Identifier")
    design = fa.arrayexpress_design(folder / "GLDS-175_microarray_A-MEXP-1125.adf.txt")
    design = design[design["Reporter Name"] != ""].drop_duplicates("Reporter Name").set_index("Reporter Name")
    candidates = [fa.symbols_of_accessions(design["Reporter Database Entry[refseq]"], organism, "REFSEQ")]
    if "Reporter Database Entry[ensembl]" in design:
        candidates.append(fa.symbols_of_accessions(design["Reporter Database Entry[ensembl]"], organism, "ENSEMBLTRANS"))
    if "Reporter Database Entry[embl]" in design:
        candidates.append(fa.symbols_of_accessions(design["Reporter Database Entry[embl]"], organism, "ACCNUM"))
    # last: the gene name column of the design file, as given
    name = "Composite Element Name" if "Composite Element Name" in design else "Reporter Database Entry[locus]"
    candidates.append(design[name].where(
        ~design[name].str.match(r"^(A_\d+_P\d+|GE_|DarkCorner|NegativeControl)", na=False), ""))
    symbol = fa.first_given(candidates)
    return values, lambda ids: fa.per_probe(ids, REFSEQ=design["Reporter Database Entry[refseq]"], SYMBOL=symbol)


def illumina_mouse_v2(folder, organism):
    values = sf.geo_sample_tables(folder, "extracted/GSM*_sample_table.txt", "Reporter Identifier")
    return values, lambda ids: fa.from_package(ids, "illuminaMousev2.db", "PROBEID")


# ----------------------------------------------------------------------------- arrays: one matrix
def osd_118(folder, organism):
    path = folder / "GLDS-118_mRNA_microarray_MICRO7_Illumina.processed.txt"
    values = sf.delimited_matrix(path, "\t", "ProbeID", r"^(.+)\.AVG_Signal$")
    columns = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False,
                          usecols=["ProbeID", "ILMN_GENE", "ENTREZ_GENE_ID"]).drop_duplicates("ProbeID").set_index("ProbeID")
    return values, lambda ids: fa.per_probe(ids, SYMBOL=columns["ILMN_GENE"], ENTREZID=columns["ENTREZ_GENE_ID"])


def nimblegen_series_matrix(folder, organism):
    values = sf.geo_series_matrix(next((folder / "extracted").glob("*_series_matrix.txt")))
    return values, lambda ids: fa.from_package(ids, "org.Hs.eg.db", "ACCNUM", strip_version=True)


def osd_973(folder, organism):
    values = sf.delimited_matrix(folder / "GLDS-793_microarray_GSE14290_Kidney_raw_data.csv", ",",
                                 "Probe_ID,Target_ID", r"^AVG_Signal-(.+)$", id_column="Target_ID")
    return values, lambda ids: fa.from_package(ids, "illuminaMousev1.db", "PROBEID")


def osd_974(folder, organism):
    values = sf.delimited_matrix(folder / "GLDS-794_microarray_GSE14290_Testis_raw_data.csv", ",",
                                 "TargetID,", r"^(.+)\.AVG_Signal$", id_column="TargetID", skip_lines=1,
                                 distinct_ids=True)
    return values, lambda ids: fa.from_package(ids, "illuminaMousev1.db", "PROBEID")


# ----------------------------------------------------------------------------- counts provided with the study
def osd_941(folder, organism):
    values = sf.delimited_matrix(folder / "GLDS-769_rna-seq_ad_counts.tsv", "\t", "", r"^(\S+_L00\d)$")
    return values, lambda ids: fa.from_package(ids, "org.Hs.eg.db", "ENSEMBL", strip_version=True)


def osd_956(folder, organism):
    values = sf.count_files(folder, "GLDS-779_rna-seq_SITW005?.txt", 2)
    values.index = [i.replace("transcript:", "") for i in values.index]
    return values, lambda ids: fa.from_package(ids, "org.Ce.eg.db", "ENSEMBLTRANS")[["SYMBOL"]]


# ----------------------------------------------------------------------------- proteins
def osd_715(folder, organism):
    values, gene_names = sf.maxquant_protein_groups(
        folder / "GLDS-639_proteomics_01_Mao_RR9_Retina_092018_MQ_iBAQ.xlsx", "MQ protein groups")

    def annotation(ids):
        # first gene name of the protein group; else the gene of the leading UniProt accession
        symbol = gene_names.reindex(ids).map(lambda v: v.strip().split(";")[0].strip())
        leading = pd.Series([re.sub(r"-\d+$", "", fa.uniprot_accession(i)) for i in ids], index=ids)
        missing = symbol == ""
        by_accession = fa.bioconductor("org.Mm.eg.db", "UNIPROT", list(leading[missing]))["SYMBOL"]
        symbol[missing] = leading[missing].map(by_accession).fillna("").map(lambda v: v.split("|")[0])
        return pd.DataFrame({"SYMBOL": symbol.values}, index=ids)
    return values, annotation


def genelab_protein_tables(samples):
    """(log2 values, annotation function) from Proteome Discoverer protein tables. The table (file)
    and the column of each sample are in manifest/model-samples.tsv; the tables of the TMT plexes of
    a study are joined on the protein accession. Master proteins only; a value of zero or below is
    missing. Gene symbol: the first gene symbol of the table, else the gene name of the protein
    description (GN=), else the gene of the UniProt accession."""
    values, described = [], []
    for file, of_file in samples.groupby("file", sort=False):
        table = pd.read_csv(DOWNLOADS / file, sep="\t", dtype=str, keep_default_na=False, quoting=0)
        if "Master" in table.columns:
            table = table[table["Master"] == "IsMasterProtein"]
        table = table.drop_duplicates("Accession").set_index("Accession")
        numbers = {s: pd.to_numeric(table[c].replace({"": np.nan}), errors="coerce").astype(float)
                   for s, c in zip(of_file["sample"], of_file["column"])}
        values.append(pd.DataFrame({s: np.log2(v.where(v > 0)) for s, v in numbers.items()}, index=table.index))
        described.append(table[[c for c in ("Description", "Gene Symbol") if c in table.columns]])
    values = pd.concat(values, axis=1)
    described = pd.concat(described)
    described = described[~described.index.duplicated()]

    def annotation(ids):
        d = described.reindex(ids).fillna("")
        symbol = (d["Gene Symbol"].map(lambda v: v.strip().split(";")[0].strip()) if "Gene Symbol" in d
                  else pd.Series("", index=d.index))
        in_description = d["Description"].str.extract(r"\bGN=(\S+)")[0].fillna("")
        symbol = symbol.where(symbol != "", in_description)
        leading = pd.Series([re.sub(r"-\d+$", "", fa.uniprot_accession(i)) for i in ids], index=ids)
        missing = symbol == ""
        by_accession = fa.bioconductor("org.Mm.eg.db", "UNIPROT", list(leading[missing]))["SYMBOL"]
        symbol[missing] = leading[missing].map(by_accession).fillna("").map(lambda v: v.split("|")[0])
        return pd.DataFrame({"SYMBOL": symbol.values, "Description": d["Description"].values}, index=ids)
    return values, annotation


def median_centred(values):
    """Proteins with at least two values, each sample centred on its median over the proteins
    quantified in every sample (over those quantified in at least 70% of the samples when fewer
    than 200 proteins are complete). The mean of the medians is added back, which keeps the scale."""
    values = values[values.notna().sum(axis=1) >= 2]
    reference = values[values.notna().all(axis=1)]
    if len(reference) < 200:
        reference = values[values.notna().mean(axis=1) >= 0.7]
    medians = reference.median(axis=0)
    return values - medians + medians.mean()


STUDY_FILES = {
    "OSD-32": osd_32, "OSD-88": illumina_mouse_v2, "OSD-89": illumina_mouse_v2, "OSD-107": illumina_mouse_v2,
    "OSD-114": osd_114, "OSD-118": osd_118, "OSD-144": osd_144, "OSD-174": osd_174, "OSD-175": osd_175,
    "OSD-283": nimblegen_series_matrix, "OSD-297": nimblegen_series_matrix, "OSD-973": osd_973,
    "OSD-974": osd_974, "OSD-941": osd_941, "OSD-956": osd_956, "OSD-715": osd_715,
}
CONTROL_SPOTS = r"^(GE_BrightCorner|DarkCorner)"


# ----------------------------------------------------------------------------- GeneLab files
ANNOTATION_COLUMNS = ["ProbesetID", "ENSEMBL", "TAIR", "SYMBOL", "GENENAME", "REFSEQ", "ENTREZID", "STRING_id",
                      "GOSLIM_IDS", "count_ENSEMBL_mappings"]


def genelab_probe_sets(folder, samples):
    """(values per probe set, annotation rows) from the GeneLab normalised probe-set expression
    table. The annotation keeps one row per probe set and Ensembl gene, as the GeneLab table."""
    path = next(p for p in sorted(folder.glob("*.csv")) if re.search(r"normalized.expression.probeset", p.name, re.I))
    rows, per_probe_set = sf.genelab_probe_sets(path)
    return per_probe_set[list(samples)], rows[[c for c in ANNOTATION_COLUMNS if c in rows.columns]]


def genelab_rsem(folder, counts_table, samples, organism, own_table_first):
    """(counts, lengths, annotation, identifier column) from the GeneLab RSEM results. Genes are in
    the order of the GeneLab table of unnormalised counts. SYMBOL and ENTREZID come from the
    GeneLab tables of the organism listed in manifest/gene-annotation-tables.tsv; with
    `own_table_first`, the GeneLab differential expression table of the study itself is used for
    the genes it holds."""
    order = pd.read_csv(folder / counts_table, usecols=[0], index_col=0).index
    counts, lengths = sf.rsem_gene_results(folder, samples)
    id_column = "TAIR" if organism == "Arabidopsis thaliana" else "ENSEMBL"
    listed = pd.read_csv(MANIFEST / "gene-annotation-tables.tsv", sep="\t", dtype=str)
    listed = listed[listed.organism == organism]
    genes = fa.genelab_gene_table([DOWNLOADS / a / f for a, f in zip(listed.accession, listed.file)], id_column)
    own = [p for p in folder.glob("*differential_expression_GLbulkRNAseq.csv") if "rRNArm" not in p.name]
    if own and own_table_first:
        table = pd.read_csv(own[0], usecols=[id_column, "SYMBOL", "ENTREZID"], dtype=str, keep_default_na=False)
        genes = pd.concat([table.drop_duplicates(id_column).set_index(id_column), genes])
        genes = genes[~genes.index.duplicated(keep="first")]
    return counts.reindex(order), lengths.reindex(order), genes.reindex(order), id_column


# ----------------------------------------------------------------------------- writing
def write_numbers(table, path, id_column):
    values = table.to_numpy(dtype=float)
    with open(path, "w") as fh:
        fh.write("\t".join([id_column] + [str(c) for c in table.columns]) + "\n")
        for name, row in zip(table.index, values):
            fh.write(str(name) + "\t" + "\t".join("NA" if v != v else f"{v:.15g}" for v in row) + "\n")


def write_annotation(table, path, id_column):
    table = table.replace({"\t": " "}, regex=True)
    table.index.name = id_column
    table.to_csv(path, sep="\t", na_rep="NA")


def prepare(table, samples, comparisons):
    accession, organism, source = table.accession, table.organism, table.source
    folder = DOWNLOADS / accession
    out = OUT / table.table
    out.mkdir(parents=True, exist_ok=True)
    lengths = None
    names = list(samples["sample"])
    if source == "GeneLab RSEM counts":
        summed = samples["summed_columns"].ne("").any()
        parts = {s: (c.split(";") if c else [s]) for s, c in zip(names, samples["summed_columns"])}
        values, lengths, annotation, id_column = genelab_rsem(
            folder, table.counts_table, [c for columns in parts.values() for c in columns], organism,
            table.gene_symbols.startswith("GeneLab table of the study"))
        if summed:   # technical replicates of one library: counts summed, lengths averaged
            lengths = pd.DataFrame({s: lengths[c].mean(axis=1) for s, c in parts.items()})
            values = pd.DataFrame({s: values[c].sum(axis=1) for s, c in parts.items()})
        annotation = annotation[["SYMBOL", "ENTREZID"]]
    elif source == "GeneLab probe-set expression":
        values, annotation = genelab_probe_sets(folder, names)
        id_column = "ProbesetID"
    else:
        values, annotate = (genelab_protein_tables(samples) if source == "GeneLab protein tables"
                            else STUDY_FILES[accession](folder, organism))
        if samples["summed_columns"].ne("").any():   # sequencing lanes of one library: counts summed
            values = pd.DataFrame({s: values[c.split(";") if c else [s]].sum(axis=1)
                                   for s, c in zip(names, samples["summed_columns"])})
        values = values[names]
        values = values[~values.index.astype(str).str.match(CONTROL_SPOTS)]
        values = values[np.isfinite(values.to_numpy(dtype=float)).any(axis=1)]
        if "protein" in table.model:
            values = median_centred(values)
        annotation = annotate(list(values.index))
        id_column = table.id_column
    write_numbers(values[names], out / "values.tsv", id_column)
    if lengths is not None:
        write_numbers(lengths[names], out / "lengths.tsv", id_column)
    if source == "GeneLab probe-set expression":
        annotation = annotation[["ProbesetID"] + [c for c in annotation.columns if c != "ProbesetID"]]
        annotation.to_csv(out / "annotation.tsv", sep="\t", index=False, na_rep="NA")
    else:
        write_annotation(annotation, out / "annotation.tsv", id_column)
    keep = [c for c in samples.columns if c not in ("table", "summed_columns", "file", "column") and samples[c].ne("").any()]
    samples[keep].to_csv(out / "samples.tsv", sep="\t", index=False)
    comparisons[["group_a", "group_b"]].to_csv(out / "comparisons.tsv", sep="\t", index=False)
    print(f"{table.table}: {len(values)} features, {len(names)} samples, {len(comparisons)} comparisons", flush=True)


def main(wanted):
    tables = pd.read_csv(MANIFEST / "computed-tables.tsv", sep="\t", dtype=str, keep_default_na=False)
    samples = pd.read_csv(MANIFEST / "model-samples.tsv", sep="\t", dtype=str, keep_default_na=False)
    comparisons = pd.concat([pd.read_csv(MANIFEST / f, sep="\t", dtype=str, keep_default_na=False)
                             for f in ("comparisons.tsv", "protein-comparisons.tsv")]).drop_duplicates("comparison_id")
    for table in tables.itertuples(index=False):
        if wanted and table.table not in wanted:
            continue
        mine = comparisons[comparisons.de_table == f"differential-expression/{table.table}.csv"]
        prepare(table, samples[samples.table == table.table].reset_index(drop=True), mine)


if __name__ == "__main__":
    main(sys.argv[1:])
