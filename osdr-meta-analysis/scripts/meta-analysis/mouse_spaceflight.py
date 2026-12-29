"""Meta-analysis of the mouse spaceflight comparisons by tissue and collection timing.

Unit: a study (OSD accession) in one tissue at one collection timing (in flight or after return).
Gene sets: collections custom, curated and mitocarta. Modules: groups of custom and curated gene sets
(manifest/gene-set-groups.tsv, analysis "modules").

Steps
  1. Comparisons of a study are combined per gene set (sample-size weights).
  2. Studies are combined per tissue and timing (random effects). Adjusted p: Benjamini-Hochberg
     over the gene sets of the collection within the tissue and timing.
  3. Module value: the gene sets of the module combined (random-effects weights); the table also
     counts the gene sets of the module at adjusted p <= 0.05.
  4. The same per condition: studies of one tissue and timing with the same strain, sex, flight
     duration class and days after return.
  5. Study-level module values, their combination over all tissues (all studies, by timing, by
     radiosensitivity tier) and, within each tier, by timing, strain, sex and flight duration.
  6. Spearman correlation and least-squares line of the study-level module values against the
     recorded dose, per tier (at least four studies with a dose).

Output: work/meta-analysis/mouse-spaceflight/*.tsv
Usage: python mouse_spaceflight.py
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
import inputs  # noqa: E402
import meta_analysis as ma  # noqa: E402

OUT = "mouse-spaceflight/"
DURATION_CLASSES = ["≤24 d", "25-41 d", ">41 d"]
TIER_NAMES = {"S1": "low", "S2": "intermediate", "S3": "high and very high"}


def duration_class(days):
    cls = pd.cut(days, [0, 24, 41, 1e9], labels=DURATION_CLASSES).astype(object)
    return cls.where(days.notna(), "n.r.")


def gene_sets(fr, keys):
    """Studies combined per gene set within each unit given by keys."""
    study = ma.within(fr, keys + ["collection", "pathway", "accession"])
    cells = ma.across(study, keys + ["collection", "pathway"]).rename(columns={"n": "n_studies"})
    n_comp = study.groupby(keys + ["collection", "pathway"]).n.sum().rename("n_comparisons").reset_index()
    cells = cells.merge(n_comp, on=keys + ["collection", "pathway"])
    cells["fdr"] = cells.groupby(keys + ["collection"]).p.transform(ma.bh)
    return cells


def modules(cells, members, keys):
    c = cells.merge(members, on=["collection", "pathway"])
    m = ma.within(c.rename(columns={"score": "NES", "p": "pval"}), keys + ["module"], weight="re")
    m = m.rename(columns={"NES": "score", "pval": "p_module", "n": "n_sets"})
    m = m.merge(c.groupby(keys + ["module"]).n_studies.max().reset_index(), on=keys + ["module"])
    sig = c[c.fdr <= inputs.FDR].groupby(keys + ["module"]).agg(
        n_sets_significant=("pathway", "nunique"), n_higher=("score", lambda s: int((s > 0).sum())),
        n_lower=("score", lambda s: int((s < 0).sum()))).reset_index()
    m = m.merge(sig, on=keys + ["module"], how="left").fillna({"n_sets_significant": 0, "n_higher": 0, "n_lower": 0})
    return m.astype({"n_sets_significant": int, "n_higher": int, "n_lower": int})


def main():
    meta = inputs.mouse_spaceflight()
    meta["duration_class"] = duration_class(meta.duration_days)
    after_return = meta.days_after_return_label.fillna("").astype(str).replace("", "n.r.")
    meta["condition"] = meta.strain + "|" + meta.sex + "|" + meta.duration_class + "|" + after_return
    members = inputs.gene_set_groups("modules").rename(columns={"group": "module", "gene_set": "pathway"})[
        ["module", "collection", "pathway"]]
    fr = inputs.fgsea(["custom", "curated", "mitocarta"]).merge(
        meta[["comparison_id", "tissue", "tier", "timing", "condition"]], on="comparison_id")

    # 1-3: tissue and timing
    cells = gene_sets(fr, ["tier", "tissue", "timing"])
    inputs.write(cells, OUT + "gene-sets-by-tissue-timing.tsv")
    inputs.write(modules(cells, members, ["tier", "tissue", "timing"]), OUT + "modules-by-tissue-timing.tsv")

    # 4: conditions
    in_modules = fr[fr.collection.isin(["custom", "curated"])]
    by_condition = gene_sets(in_modules, ["tier", "tissue", "timing", "condition"])
    inputs.write(by_condition, OUT + "gene-sets-by-condition.tsv")
    inputs.write(modules(by_condition, members, ["tier", "tissue", "timing", "condition"]), OUT + "modules-by-condition.tsv")
    rows = []
    for (tier, tissue, timing, cond), g in meta.groupby(["tier", "tissue", "timing", "condition"]):
        strain, sex, duration, after = cond.split("|")
        dose = g.dose_mGy.dropna()
        rows.append(dict(tier=tier, tissue=tissue, timing=timing, condition=cond, strain=strain, sex=sex,
                         duration_class=duration, days_after_return=after, n_studies=g.accession.nunique(),
                         dose_min_mGy=dose.min() if len(dose) else np.nan, dose_max_mGy=dose.max() if len(dose) else np.nan,
                         accessions=";".join(sorted(g.accession.unique()))))
    inputs.write(pd.DataFrame(rows), OUT + "conditions.tsv")

    # 5: study level
    unit = ["accession", "tier", "tissue", "timing"]
    member_results = in_modules.merge(members, on=["collection", "pathway"])
    study_sets = ma.within(member_results, unit + ["collection", "module", "pathway"])
    study_sets["fdr"] = study_sets.groupby(unit + ["collection"]).pval.transform(ma.bh)
    study_meta = meta.groupby(unit).agg(
        mission=("mission", "first"), strain=("strain", lambda s: s.iloc[0] if s.nunique() == 1 else "mixed"),
        sex=("sex", lambda s: s.iloc[0] if s.nunique() == 1 else "both"),
        duration_days=("duration_days", "median"), dose_mGy=("dose_mGy", "median")).reset_index()
    inputs.write(study_sets.merge(study_meta, on=unit, how="left"), OUT + "study-gene-sets.tsv")
    study_modules = ma.within(study_sets, unit + ["module"], weight="re")
    study_modules = study_modules.merge(study_meta, on=unit, how="left")
    inputs.write(study_modules, OUT + "study-modules.tsv")

    groups = [("all", study_modules), ("in-flight", study_modules[study_modules.timing == "in-flight"]),
              ("return", study_modules[study_modules.timing == "return"])]
    groups += [(f"tier {t}", study_modules[study_modules.tier == t]) for t in TIER_NAMES]
    whole = pd.concat([ma.across(sel, ["module"]).assign(group=name) for name, sel in groups], ignore_index=True)
    whole = whole.rename(columns={"n": "n_studies"})
    whole["fdr"] = ma.bh(whole.p)
    inputs.write(whole[["group", "module", "score", "se", "p", "fdr", "n_studies", "tau2", "lo", "hi"]],
                 OUT + "modules-all-tissues.tsv")

    study_modules["duration_class"] = duration_class(study_modules.duration_days)
    recorded = lambda s: sorted(x for x in s.unique() if x not in ("mixed", "not recorded", "other"))
    factors = []
    for tier in TIER_NAMES:
        sub = study_modules[study_modules.tier == tier]
        levels = [("timing", "timing", ["in-flight", "return"]), ("strain", "strain", recorded(sub.strain)),
                  ("sex", "sex", ["F", "M"]), ("duration", "duration_class", DURATION_CLASSES)]
        rows = [ma.across(sub[sub[col] == level], ["module"]).assign(tier=tier, factor=factor, level=level)
                for factor, col, lv in levels for level in lv if (sub[col] == level).any()]
        t = pd.concat(rows, ignore_index=True).rename(columns={"n": "n_studies"})
        t["fdr"] = ma.bh(t.p)
        factors.append(t)
    factors = pd.concat(factors, ignore_index=True)
    inputs.write(factors[["tier", "factor", "level", "module", "score", "se", "p", "fdr", "n_studies", "lo", "hi"]],
                 OUT + "modules-by-factor.tsv")

    # 6: dose
    rows = []
    for tier in TIER_NAMES:
        for module, d in study_modules[(study_modules.tier == tier) & study_modules.dose_mGy.notna()].groupby("module"):
            if len(d) < 4:
                continue
            rho, p = stats.spearmanr(d.dose_mGy, d.NES)
            slope, intercept = np.polyfit(d.dose_mGy, d.NES, 1)
            rows.append(dict(tier=tier, module=module, n_studies=len(d), spearman_rho=rho, spearman_p=p,
                             slope_per_mGy=slope, intercept=intercept))
    inputs.write(pd.DataFrame(rows), OUT + "study-modules-dose.tsv")


if __name__ == "__main__":
    main()
