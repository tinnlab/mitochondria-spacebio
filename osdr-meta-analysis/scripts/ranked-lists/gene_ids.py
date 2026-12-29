"""Gene identifiers: HGNC, UniProt identifier mapping, orthology to human, and resolution of the
identifier columns of a differential expression table to one gene.

Reference files (see reference/README.md for sources and versions), under work/reference/:
  hgnc/hgnc_complete_set.txt
  orthology/hcop/                 HCOP human-mouse, human-fruitfly, human-C. elegans, human-chimpanzee
  orthology/ensembl-pan-compara/  Arabidopsis homologies
  orthology/panther/              RefGenomeOrthologs
  orthology/oma/                  OMA pairwise orthologs, Arabidopsis-human
  orthology/uniprot/              UniProt idmapping for the five species

An ortholog pair is accepted when at least two sources support it (HCOP sources for mouse, fly and
worm; Ensembl pan-compara, PANTHER and OMA for Arabidopsis). Mouse mitochondrial genes (mt-) are
accepted with one source.
"""
import glob
import gzip
import json
import re
from collections import defaultdict
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
REFERENCE = ROOT / "work" / "reference"
HGNC = REFERENCE / "hgnc" / "hgnc_complete_set.txt"
ORTH = REFERENCE / "orthology"

SYMBOL_NA = {"", "NA", "N/A", "na", "#N/A", "NULL", "null"}   # "nan" is a fly gene: keep it
HCOP_MIN_SOURCES = 2
PLANT_MIN_SOURCES = 2
AGI_RE = re.compile(r"^AT[1-5CM]G\d{5}$", re.I)
ENS_RE = re.compile(r"^(ENS[A-Z]*G\d+|FBgn\d+|WBGene\d+)(\.\d+)?$")
ORG = {"Homo sapiens": "human", "Mus musculus": "mouse",
       "Drosophila melanogaster": "fly", "Caenorhabditis elegans": "worm",
       "Arabidopsis thaliana": "plant"}
UNIPROT_FILE = {"human": "HUMAN_9606", "mouse": "MOUSE_10090", "fly": "DROME_7227",
                "worm": "CAEEL_6239", "plant": "ARATH_3702"}
HCOP_FILE = {"mouse": "human_mouse_hcop_fifteen_column.txt.gz",
             "fly": "human_fruitfly_hcop_fifteen_column.txt.gz",
             "worm": "human_c.elegans_hcop_fifteen_column.txt.gz"}
ID_COLS = ("ENSEMBL", "TAIR", "Accession", "Protein IDs", "Protein Id", "Protein Group")


def split_multi(v, seps="|;,"):
    out = [v]
    for s in seps:
        out = [y for x in out for y in x.split(s)]
    return [x.strip() for x in out if x.strip() and x.strip() not in SYMBOL_NA]


# HGNC
class Hgnc:
    def __init__(self):
        h = pd.read_csv(HGNC, sep="\t", dtype=str, keep_default_na=False, low_memory=False)
        h = h[h.status == "Approved"]
        self.sym = dict(zip(h.hgnc_id, h.symbol))
        self.by_sym = dict(zip(h.symbol, h.hgnc_id))
        self.by_ens, self.by_entrez, self.by_uniprot = {}, defaultdict(set), defaultdict(set)
        for hid, e, z, u in zip(h.hgnc_id, h.ensembl_gene_id, h.entrez_id, h.uniprot_ids):
            if e:
                self.by_ens[e] = hid
            if z:
                self.by_entrez[z].add(hid)
            for a in split_multi(u):
                self.by_uniprot[a].add(hid)
        prev = defaultdict(set)
        for hid, ps in zip(h.hgnc_id, h.prev_symbol):
            for p in split_multi(ps):
                prev[p].add(hid)
        # prev_symbol used only when it points to exactly one gene and is not itself approved
        self.by_prev = {p: next(iter(s)) for p, s in prev.items() if len(s) == 1 and p not in self.by_sym}
        self.n_prev_ambiguous = sum(1 for p, s in prev.items() if len(s) > 1)

    def from_symbol(self, s):
        if s in self.by_sym:
            return self.by_sym[s], "symbol"
        if s in self.by_prev:
            return self.by_prev[s], "prev_symbol"
        return None, None


# UniProt idmapping: accession / entry name -> organism gene IDs; gene names -> gene IDs
def load_uniprot(org):
    fp = ORTH / "uniprot" / f"{UNIPROT_FILE[org]}_idmapping.dat.gz"
    gene_type = {"human": "HGNC", "mouse": "Ensembl", "fly": "FlyBase", "worm": "WormBase",
                 "plant": "TAIR"}[org]
    acc2gene, name2acc = defaultdict(set), {}
    names = defaultdict(set)   # Gene_Name / Gene_ORFName / Gene_OrderedLocusName -> accessions
    with gzip.open(fp, "rt") as f:
        for line in f:
            a, t, v = line.rstrip("\n").split("\t")
            a0 = a.split("-")[0]
            if t == gene_type or (org == "plant" and t == "Araport"):
                if org == "mouse":   # UniProt mouse xrefs also carry Mus pahari (ENSMPUG) genes
                    v = v.split(".")[0] if v.startswith("ENSMUSG") else None
                if org == "plant":
                    v = v.upper() if AGI_RE.match(v) else None
                if v:
                    acc2gene[a0].add(v)
            elif t == "UniProtKB-ID":
                name2acc[v] = a0
            elif t in ("Gene_Name", "Gene_ORFName", "Gene_OrderedLocusName"):
                names[v].add(a0)
    return acc2gene, name2acc, names


# Orthology: native gene id -> {hgnc_id: set(sources)}
class Orthology:
    def __init__(self, org, hg):
        self.org, self.hg = org, hg
        self.pairs = defaultdict(lambda: defaultdict(set))
        self.entrez2gene, self.sym2gene = defaultdict(set), defaultdict(set)
        self.known, self.gsym = set(), {}
        self.acc2gene, self.name2acc, self.names = load_uniprot(org)
        getattr(self, "_load_" + ("hcop" if org in HCOP_FILE else org))()
        # Gene names from UniProt as an extra symbol route (unique gene only), native genes only
        if org != "human":
            for n, accs in self.names.items():
                gs = set().union(*(self.acc2gene.get(a, set()) for a in accs))
                if n not in self.sym2gene and len(gs) == 1:
                    self.sym2gene[n] = gs
        for accs in self.acc2gene.values():
            self.known |= accs
        self.known |= set(self.pairs)
        self.accepted = {}
        self.rev = defaultdict(set)      # HGNC id -> all supported organism genes (for GMTs)
        for g, d in self.pairs.items():
            thr = PLANT_MIN_SOURCES if org == "plant" else HCOP_MIN_SOURCES
            ok = {h: len(s) for h, s in d.items()
                  if len(s) >= thr or (org == "mouse" and self.gsym.get(g, "").startswith("mt-")
                                       and self.hg.sym.get(h, "").startswith("MT-"))}
            for h in ok:
                self.rev[h].add(g)
            if ok:
                best = max(ok.values())
                self.accepted[g] = sorted(h for h, n in ok.items() if n == best)

    def _load_human(self):
        pass

    def _load_hcop(self):
        with gzip.open(ORTH / "hcop" / HCOP_FILE[self.org], "rt") as f:
            next(f)
            for line in f:
                c = line.rstrip("\n").split("\t")
                hids = [x for x in c[2].split(",") if x.startswith("HGNC:")]
                if not hids:
                    hids = [self.hg.by_ens[e] for e in c[1].split(",") if e in self.hg.by_ens]
                genes = [x for x in c[8].split(",") if x != "-"]
                if not genes and self.org != "mouse":
                    genes = [x for x in c[9].split(",") if x != "-"]
                src = {s for s in c[14].split(",") if s}
                for g in genes:
                    self.known.add(g)
                    for z in c[7].split(","):
                        if z != "-":
                            self.entrez2gene[z].add(g)
                    if c[11] != "-":
                        self.sym2gene[c[11]].add(g)
                        self.gsym[g] = c[11]
                    for h in hids:
                        if h in self.hg.sym:
                            self.pairs[g][h] |= src

    def _load_plant(self):
        hg = self.hg
        # 1. Ensembl pan-compara (Ensembl Genomes, Compara 116). Human is not in the pan-compara
        #    species set of release 116; chimpanzee is. Arabidopsis -> chimp orthologs are bridged to
        #    human through HCOP human-chimpanzee pairs that Ensembl asserts and that are 1:1.
        c2h, h2c = defaultdict(set), defaultdict(set)
        with gzip.open(ORTH / "hcop" / "human_chimpanzee_hcop_fifteen_column.txt.gz", "rt") as f:
            next(f)
            for line in f:
                c = line.rstrip("\n").split("\t")
                if "Ensembl" not in c[14].split(","):
                    continue
                for h in c[2].split(","):
                    for g in c[8].split(","):
                        if h in hg.sym and g.startswith("ENSPTRG"):
                            c2h[g].add(h)
                            h2c[h].add(g)
        bridge = {g: next(iter(hs)) for g, hs in c2h.items()
                  if len(hs) == 1 and len(h2c[next(iter(hs))]) == 1}
        with gzip.open(ORTH / "ensembl-pan-compara" / "Compara.116.protein_default.homologies.tsv.gz", "rt") as f:
            hdr = next(f).rstrip("\n").split("\t")
            i = {k: n for n, k in enumerate(hdr)}
            for line in f:
                c = line.rstrip("\n").split("\t")
                if c[i["homology_species"]] != "pan_troglodytes" or not c[i["homology_type"]].startswith("ortholog"):
                    continue
                g, e = c[i["gene_stable_id"]].upper(), c[i["homology_gene_stable_id"]]
                if AGI_RE.match(g) and e in bridge:
                    self.pairs[g][bridge[e]].add("EnsemblPanCompara")
        # 2. PANTHER 19.0 RefGenomeOrthologs (ARATH <-> HUMAN; Arabidopsis via UniProtKB -> TAIR)
        with open(ORTH / "panther" / "RefGenomeOrthologs") as f:
            for line in f:
                c = line.split("\t")
                if len(c) < 3:
                    continue
                a, b = c[0], c[1]
                if a.startswith("ARATH") and b.startswith("HUMAN"):
                    a, b = b, a
                if not (a.startswith("HUMAN|") and b.startswith("ARATH|")):
                    continue
                m = re.search(r"HGNC=(\d+)", a)
                u = re.search(r"UniProtKB=([A-Z0-9]+)", b)
                if not (m and u):
                    continue
                h = "HGNC:" + m.group(1)
                for g in self.acc2gene.get(u.group(1), ()):
                    if h in hg.sym:
                        self.pairs[g][h].add("PANTHER")
        # 3. OMA pairwise orthologs ARATH-HUMAN (All.May2026, REST /api/pairs/)
        hum_acc2hgnc, hum_name2acc, _ = load_uniprot("human")
        for fp in sorted(glob.glob(str(ORTH / "oma" / "page_*.json"))):
            for x in json.load(open(fp)):
                e1, e2 = x["entry_1"], x["entry_2"]
                if e1["species"]["code"] == "HUMAN":
                    e1, e2 = e2, e1
                ua = self.name2acc.get(e1["canonicalid"], e1["canonicalid"])
                ha = hum_name2acc.get(e2["canonicalid"], e2["canonicalid"])
                hs = hum_acc2hgnc.get(ha, set()) | hg.by_uniprot.get(ha, set())
                for g in self.acc2gene.get(ua, ()):
                    for h in hs:
                        if h in hg.sym:
                            self.pairs[g][h].add("OMA")


# Row resolution: DE table row -> (native gene key, [hgnc ids], method)
class Resolver:
    def __init__(self, org, orth):
        self.org, self.o, self.hg = org, orth, orth.hg
        self.cache = {}

    def native_from_ids(self, ids):
        """IDs from the gene-ID columns -> set of native gene keys (or HGNC ids for human)."""
        out = set()
        for v in ids:
            v = v.strip()
            m = ENS_RE.match(v)
            if m:
                g = m.group(1)
                if self.org == "human":
                    if g in self.hg.by_ens:
                        out.add(self.hg.by_ens[g])
                else:
                    out.add(g)
            elif self.org == "plant" and AGI_RE.match(v):
                out.add(v.upper())          # AGI locus code: case canonicalisation of an ID
            else:                           # UniProt accession or tr|ACC|NAME
                acc = v.split("|")[1] if v.count("|") == 2 else v
                acc = acc.split("-")[0]
                if self.org == "human":
                    out |= self.hg.by_uniprot.get(acc, set()) | self.o.acc2gene.get(acc, set())
                else:
                    out |= self.o.acc2gene.get(acc, set())
        return out

    def native_from_entrez(self, zs):
        out = set()
        for z in zs:
            z = z.split(".")[0]
            out |= (self.hg.by_entrez.get(z, set()) if self.org == "human" else self.o.entrez2gene.get(z, set()))
        return out

    def native_from_symbol(self, s):
        if self.org == "human":
            h, how = self.hg.from_symbol(s)
            return ({h} if h else set()), how
        if self.org == "plant" and AGI_RE.match(s):
            return {s.upper()}, "symbol_agi"
        g = self.o.sym2gene.get(s, set())
        return g, ("symbol" if g else None)

    def targets(self, natives):
        if self.org == "human":
            return sorted(natives)
        t = set()
        for g in natives:
            t |= set(self.o.accepted.get(g, ()))
        return sorted(t)

    def resolve(self, ids, entrez, symbol):
        key = (ids, entrez, symbol)
        if key in self.cache:
            return self.cache[key]
        res = self._resolve(ids, entrez, symbol)
        self.cache[key] = res
        return res

    def _resolve(self, ids, entrez, symbol):
        tried = []
        for how, nat in (("id", self.native_from_ids(split_multi(ids, "|;")) if ids else set()),
                         ("entrez", self.native_from_entrez(split_multi(entrez, "|;,")) if entrez else set())):
            if not nat:
                continue
            tried.append(how)
            tg = self.targets(nat)
            if self.org != "human" and not tg and not (nat & self.o.known):
                continue                         # ID unknown to every resource: try next route
            if len(nat) == 1:
                g = next(iter(nat))
                return g, tg, how
            if len(tg) == 1:                     # several native IDs, one human gene
                return "|".join(sorted(nat)), tg, how + "_multi_same_target"
            if tg:
                return "|".join(sorted(nat)), [], how + "_ambiguous"
        # symbol fallback (pipe-joined symbols split; kept only if they agree)
        syms = split_multi(symbol, "|") if symbol else []
        nat, hows = set(), set()
        for s in syms:
            g, h = self.native_from_symbol(s)
            if g:
                nat |= g
                hows.add(h)
        if not nat:
            return None, [], "unresolved"
        how = "symbol_prev" if "prev_symbol" in hows else "symbol"
        tg = self.targets(nat)
        if len(nat) == 1:
            return next(iter(nat)), tg, how
        if len(tg) == 1:
            return "|".join(sorted(nat)), tg, how + "_multi_same_target"
        return "|".join(sorted(nat)), [], how + "_ambiguous"


