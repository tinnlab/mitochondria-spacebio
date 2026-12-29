"""Combination of fgsea results across comparisons, gene sets and studies.

Each result is a normalised enrichment score (NES) with a two-sided p value. Its standard error is
derived from the two: SE = |NES| / z, with z the normal quantile of p / 2, and is not allowed below
SE_FLOOR, because a score close to zero would otherwise get a standard error close to zero.

  across(table, keys)   independent results (studies): random-effects mean with the between-study
                        variance estimated by restricted maximum likelihood; standard error, p value
                        and 95% confidence interval by the Hartung-Knapp method (t distribution,
                        k - 1 degrees of freedom). A single result is returned as it is.
  within(table, keys)   results that are not independent: comparisons of one study, which share
                        control samples (weight="n": weights are the sample sizes in column N), or
                        gene sets of one module, which share genes (weight="re": random-effects
                        weights as in across). The p value comes from the mean signed z, which stays
                        valid when the results are positively correlated.
  bh(p)                 Benjamini-Hochberg adjusted p values; missing values stay missing.

Input tables have the columns NES and pval; within(weight="n") also needs N.
"""
import numpy as np
import pandas as pd
from scipy import stats
from scipy.stats import norm, t as tdist

SE_FLOOR = 0.2


def standard_error(nes, p):
    z = norm.isf(np.clip(np.asarray(p, float), 1e-300, 1) / 2)
    with np.errstate(divide="ignore", invalid="ignore"):
        se = np.abs(np.asarray(nes, float)) / z
    se = np.where(z > 0, se, np.inf)
    return np.maximum(se, SE_FLOOR)


def between_study_variance(y, v):
    """Restricted maximum likelihood estimate: the largest likelihood on a grid from 0 to 100, refined once."""
    ok = np.isfinite(v)
    y, v = y[ok], v[ok]
    if len(y) < 2:
        return 0.0

    def log_likelihood(t2):
        w = 1 / (v + t2)
        mu = np.sum(w * y) / np.sum(w)
        return -0.5 * (np.sum(np.log(v + t2)) + np.log(np.sum(w)) + np.sum(w * (y - mu) ** 2))

    grid = np.concatenate([[0.0], np.logspace(-4, 2, 121)])
    i = int(np.argmax([log_likelihood(g) for g in grid]))
    fine = np.linspace(grid[max(i - 1, 0)], grid[min(i + 1, len(grid) - 1)], 101)
    return float(fine[int(np.argmax([log_likelihood(g) for g in fine]))])


def random_effects(y, v):
    """Estimate, Hartung-Knapp variance, degrees of freedom and between-study variance."""
    tau2 = between_study_variance(y, v)
    w = 1 / (v + tau2)
    w = np.where(np.isfinite(w), w, 0.0)
    if w.sum() == 0:
        return np.nan, np.nan, 0, tau2
    mu = np.sum(w * y) / w.sum()
    k = int((w > 0).sum())
    q = np.sum(w * (y - mu) ** 2) / (k - 1) if k > 1 else np.nan
    variance = max(q, 1e-12) / w.sum() if k > 1 else 1 / w.sum()
    return mu, variance, k - 1, tau2


def across(table, keys, nes="NES", p="pval"):
    rows = []
    for key, g in table[table[nes].notna() & table[p].notna()].groupby(keys):
        y = g[nes].values.astype(float)
        pv = g[p].values.astype(float)
        if len(y) == 1:
            rows.append((*np.atleast_1d(key), y[0], np.nan, pv[0], 1, 0.0))
            continue
        mu, variance, df, tau2 = random_effects(y, standard_error(y, pv) ** 2)
        se = np.sqrt(variance) if np.isfinite(variance) else np.nan
        pval = 2 * tdist.sf(abs(mu / se), df) if (df > 0 and se > 0) else np.nan
        rows.append((*np.atleast_1d(key), mu, se, pval, len(y), tau2))
    out = pd.DataFrame(rows, columns=list(keys) + ["score", "se", "p", "n", "tau2"])
    out["df"] = (out.n - 1).clip(lower=1)
    q = tdist.ppf(0.975, out.df)
    out["lo"] = out.score - q * out.se
    out["hi"] = out.score + q * out.se
    return out


def within(table, keys, nes="NES", p="pval", weight="n"):
    d = table[table[nes].notna() & table[p].notna()].copy()
    d["_z"] = np.sign(d[nes]) * norm.isf(d[p].clip(1e-300, 1) / 2)
    rows = []
    for key, g in d.groupby(keys):
        y = g[nes].values.astype(float)
        if len(y) == 1:
            estimate = y[0]
        elif weight == "n":
            w = g["N"].values.astype(float)
            w = np.where(np.isfinite(w) & (w > 0), w, np.nan)
            estimate = np.nansum(w * y) / np.nansum(w) if np.isfinite(w).any() else np.nan
        else:
            estimate = random_effects(y, standard_error(y, g[p].values) ** 2)[0]
        z = g["_z"].mean()
        rows.append((*np.atleast_1d(key), estimate, z, 2 * norm.sf(abs(z)), len(y)))
    return pd.DataFrame(rows, columns=list(keys) + ["NES", "z", "pval", "n"])


def bh(p):
    p = pd.Series(p)
    v = p.values.astype(float)
    out = np.full(len(v), np.nan)
    ok = np.isfinite(v)
    if ok.any():
        out[ok] = stats.false_discovery_control(v[ok], method="bh")
    return pd.Series(out, index=p.index)
