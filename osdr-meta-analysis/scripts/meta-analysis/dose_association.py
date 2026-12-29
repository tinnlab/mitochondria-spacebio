"""Association of pathway NES with the absorbed dose in the mouse spaceflight comparisons.

Unit: comparison with a dose recorded in the GeneLab metadata. Series: comparisons collected in
flight, after return, and all. Pathways: manifest/gene-set-groups.tsv, analysis "dose association".
No dose is imputed. Gene sets of every size are used.

  Pearson correlation of NES with dose, with a 95% confidence interval from the Fisher
  transformation, and the Spearman correlation: at least 5 comparisons.
  Adjusted effect: linear mixed model, restricted maximum likelihood,
      z(NES) ~ z(dose) + z(flight duration) + z(age) + sex + strain + (1 | tissue) + (1 | mission),
  strain as C57BL/6 against the other strains; the coefficient of z(dose) is a standardised effect.
  It needs at least 8 comparisons with duration, age, sex and strain recorded. A term without
  variation is dropped. The partial correlation of NES and dose given the same fixed terms is
  reported with it.
  Adjusted p: Benjamini-Hochberg within pathway group and series.

Output: work/meta-analysis/mouse-spaceflight/dose-association.tsv
Usage: python dose_association.py
"""
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
import inputs  # noqa: E402
import meta_analysis as ma  # noqa: E402

MIN_CORRELATION, MIN_MODEL = 5, 8


def standardise(x):
    x = np.asarray(x, float)
    return (x - x.mean()) / x.std(ddof=1)


def mixed_model(d):
    d = d.copy()
    d["z_nes"], d["z_dose"] = standardise(d.NES), standardise(d.dose_mGy)
    d["z_duration"], d["z_age"] = standardise(d.duration_days), standardise(d.age_weeks)
    d["male"] = (d.sex == "M").astype(float)
    d["other_strain"] = (d.strain != "C57BL/6").astype(float)
    fixed = ["z_dose", "z_duration", "z_age"] + [c for c in ("male", "other_strain") if d[c].std() > 0]
    d["all"] = 1
    model = smf.mixedlm("z_nes ~ " + " + ".join(fixed), d, groups="all", re_formula="0",
                        vc_formula={"tissue": "0 + C(tissue)", "mission": "0 + C(mission)"})
    fit = None
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        for method in (["lbfgs"], ["powell"], ["nm"], ["bfgs"]):   # the first optimiser that converges
            try:
                candidate = model.fit(reml=True, method=method, maxiter=2000)
            except Exception:
                continue
            fit = candidate
            if candidate.converged:
                break
        if fit is None:
            return dict(model_note="failed")
    note = "converged" if fit.converged else "not converged"
    if any("boundary" in str(w.message).lower() or "singular" in str(w.message).lower() for w in caught):
        note += "; variance on boundary"
    ci = fit.conf_int().loc["z_dose"]
    return dict(model_effect=fit.params["z_dose"], model_lo=ci[0], model_hi=ci[1], model_p=fit.pvalues["z_dose"],
                model_note=note, variance_tissue=fit.vcomp[0], variance_mission=fit.vcomp[1])


def partial_correlation(d):
    x = d[["duration_days", "age_weeks"]].copy()
    x["male"] = (d.sex == "M").astype(float)
    x["other"] = (d.strain != "C57BL/6").astype(float)
    x = sm.add_constant(x.loc[:, x.std() > 0])
    r, _ = stats.pearsonr(sm.OLS(d.dose_mGy.values, x).fit().resid, sm.OLS(d.NES.values, x).fit().resid)
    dof = len(d) - x.shape[1] - 1
    t = r * np.sqrt(dof / (1 - r ** 2)) if dof > 0 and abs(r) < 1 else np.nan
    return r, 2 * stats.t.sf(abs(t), dof) if dof > 0 else np.nan


def main():
    meta = inputs.mouse_spaceflight()
    meta = meta[meta.dose_mGy.notna()]
    series = {"in-flight": meta[meta.timing == "in-flight"], "return": meta[meta.timing == "return"], "all": meta}
    pathways = inputs.gene_set_groups("dose association")
    fr = inputs.fgsea(["custom", "mitocarta"], largest_set=None)
    rows = []
    for g in pathways.itertuples():
        nes = fr[(fr.collection == g.collection) & (fr.pathway == g.gene_set)][["comparison_id", "NES"]]
        for name, comparisons in series.items():
            d = comparisons.merge(nes, on="comparison_id")
            row = dict(group=g.group, pathway=g.label, gene_set=g.gene_set, series=name, n=len(d),
                       n_studies=d.accession.nunique(), n_tissues=d.tissue.nunique(), n_missions=d.mission.nunique(),
                       dose_min_mGy=d.dose_mGy.min() if len(d) else np.nan, dose_max_mGy=d.dose_mGy.max() if len(d) else np.nan)
            if len(d) >= MIN_CORRELATION and d.dose_mGy.std() > 0 and d.NES.std() > 0:
                row["pearson_r"], row["pearson_p"] = stats.pearsonr(d.dose_mGy, d.NES)
                row["spearman_rho"], row["spearman_p"] = stats.spearmanr(d.dose_mGy, d.NES)
            complete = d.dropna(subset=["duration_days", "age_weeks"])
            complete = complete[(complete.sex != "not recorded") & (complete.strain != "not recorded")]
            row["n_model"] = len(complete)
            if len(complete) >= MIN_MODEL and complete.dose_mGy.std() > 0:
                try:
                    row.update(mixed_model(complete))
                    row["partial_r"], row["partial_p"] = partial_correlation(complete)
                except Exception as e:
                    row["model_note"] = f"failed: {type(e).__name__}"
            else:
                row["model_note"] = f"not estimable (n = {len(complete)}, fewer than {MIN_MODEL})"
            rows.append(row)
    out = pd.DataFrame(rows)
    z = np.arctanh(out.pearson_r.clip(-0.999999, 0.999999))
    se = 1 / np.sqrt((out.n - 3).clip(lower=1))
    out["pearson_lo"], out["pearson_hi"] = np.tanh(z - 1.96 * se), np.tanh(z + 1.96 * se)
    out["pearson_fdr"] = out.groupby(["group", "series"]).pearson_p.transform(ma.bh)
    out["model_fdr"] = out.groupby(["group", "series"]).model_p.transform(ma.bh)
    inputs.write(out, "mouse-spaceflight/dose-association.tsv")


if __name__ == "__main__":
    main()
