"""Module 6 statistics. Exact/permutation helpers (from an earlier internal version of this code, unchanged) followed
by study-agnostic analysis functions. Group labels, contrasts
and covariates come from the configuration; nothing about any particular study is hard-coded."""
import functools
import itertools
import math

import numpy as np
from scipy import stats as sps
from scipy.stats import contingency


def bh(p):
    """Benjamini-Hochberg q-values; NaN p stay NaN and do not count towards m."""
    p = np.asarray(p, float)
    q = np.full(p.shape, np.nan)
    ok = ~np.isnan(p)
    if not ok.any():
        return q
    pv = p[ok]
    n = len(pv)
    o = np.argsort(pv, kind="mergesort")
    qq = pv[o] * n / np.arange(1, n + 1)
    qq = np.minimum.accumulate(qq[::-1])[::-1]
    out = np.empty(n)
    out[o] = np.minimum(qq, 1.0)
    q[ok] = out
    return q


def _wilson(x, n, z):
    if n == 0:
        return (np.nan, np.nan)
    p = x / n
    den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return (max(0.0, c - h), min(1.0, c + h))


def wilson_ci(x, n, level=0.95):
    return _wilson(x, n, sps.norm.ppf(0.5 + level / 2))


def newcombe_diff_ci(x1, n1, x2, n2, level=0.95):
    """Newcombe (1998) hybrid score CI for p1 - p2."""
    if n1 == 0 or n2 == 0:
        return (np.nan, np.nan)
    z = sps.norm.ppf(0.5 + level / 2)
    p1, p2 = x1 / n1, x2 / n2
    l1, u1 = _wilson(x1, n1, z)
    l2, u2 = _wilson(x2, n2, z)
    d = p1 - p2
    lo = d - math.sqrt((p1 - l1) ** 2 + (u2 - p2) ** 2)
    hi = d + math.sqrt((u1 - p1) ** 2 + (p2 - l2) ** 2)
    return (max(-1.0, lo), min(1.0, hi))


@functools.lru_cache(maxsize=None)
def fisher_p(a, b, c, d):
    """Two-sided exact p for [[a,b],[c,d]] (a = case detected, b = case not detected, c/d controls)."""
    if (a + b) == 0 or (c + d) == 0 or (a + c) == 0 or (b + d) == 0:
        return 1.0
    return float(sps.fisher_exact([[a, b], [c, d]])[1])


@functools.lru_cache(maxsize=None)
def fisher_or_ci(a, b, c, d, level=0.95):
    """Conditional MLE odds ratio with exact CI (scipy); NaN when undefined (zero margin)."""
    if (a + b) == 0 or (c + d) == 0 or (a + c) == 0 or (b + d) == 0:
        return (np.nan, np.nan, np.nan)
    try:
        r = contingency.odds_ratio([[a, b], [c, d]], kind="conditional")
        ci = r.confidence_interval(confidence_level=level)
        return float(r.statistic), float(ci.low), float(ci.high)
    except Exception:
        return (np.nan, np.nan, np.nan)


def cmh_exact(strata, level=0.95):
    return _cmh_exact(tuple(tuple(int(x) for x in t) for t in strata), level)


@functools.lru_cache(maxsize=None)
def _hyper_pmf(lo, hi, N, k, n1):
    return sps.hypergeom.pmf(np.arange(lo, hi + 1), N, k, n1)


@functools.lru_cache(maxsize=None)
def _cmh_exact(strata, level=0.95):
    """Exact conditional stratified test of no group-detection association (Mantel-Haenszel numerator).
    strata: iterable of (a, n_case, n_ctrl, k): a = detected cases, k = detected in the stratum.
    Conditional on each stratum's margins a is hypergeometric; the null of sum(a) is the convolution of the
    hypergeometric pmfs. Two-sided p = probability of all outcomes no more probable than the observed one.
    The Mantel-Haenszel common OR uses the Robins-Breslow-Greenland CI (a descriptive interval).
    Returns dict(p, obs, expected, n_informative, or_mh, or_lo, or_hi)."""
    pmf = np.array([1.0])
    offset = 0
    obs = 0
    exp = 0.0
    n_inf = 0
    R = S = 0.0
    sPR = sPS_QR = sQS = 0.0
    items = []
    for a, n1, n0, k in strata:
        N = n1 + n0
        if n1 == 0 or n0 == 0:
            continue
        lo, hi = max(0, k - n0), min(k, n1)
        obs += a
        exp += n1 * k / N
        offset += lo
        if hi > lo:
            n_inf += 1
            pmf = np.convolve(pmf, _hyper_pmf(lo, hi, N, k, n1))
        b_, c_, d_ = n1 - a, k - a, n0 - (k - a)
        items.append((a, b_, c_, d_, N))
    if n_inf == 0:
        return dict(p=1.0, obs=obs, expected=exp, n_informative=0, or_mh=np.nan, or_lo=np.nan, or_hi=np.nan)
    idx = obs - offset
    pobs = pmf[idx]
    p = float(pmf[pmf <= pobs * (1 + 1e-7)].sum())
    p = min(1.0, p)
    for a, b_, c_, d_, N in items:
        r, s = a * d_ / N, b_ * c_ / N
        P, Q = (a + d_) / N, (b_ + c_) / N
        R += r
        S += s
        sPR += P * r
        sPS_QR += P * s + Q * r
        sQS += Q * s
    or_mh = or_lo = or_hi = np.nan
    if R > 0 and S > 0:
        or_mh = R / S
        var = sPR / (2 * R * R) + sPS_QR / (2 * R * S) + sQS / (2 * S * S)
        z = sps.norm.ppf(0.5 + level / 2)
        or_lo, or_hi = math.exp(math.log(or_mh) - z * math.sqrt(var)), math.exp(math.log(or_mh) + z * math.sqrt(var))
    return dict(p=p, obs=obs, expected=exp, n_informative=n_inf, or_mh=or_mh, or_lo=or_lo, or_hi=or_hi)


def median_diff(x, y):
    return float(np.median(x) - np.median(y))


def hodges_lehmann(x, y):
    return float(np.median(np.subtract.outer(np.asarray(x, float), np.asarray(y, float))))


def perm_test_median_diff(x, y, rng, max_exact=20000, n_mc=10000):
    """Two-sample permutation test on the difference of medians (two-sided). Exact enumeration when
    C(n1+n2, n1) <= max_exact, otherwise Monte Carlo (seeded). Returns (stat, p, method)."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    n1, n = len(x), len(x) + len(y)
    z = np.concatenate([x, y])
    obs = float(np.median(x) - np.median(y))
    tol = 1e-12 + 1e-9 * abs(obs)
    if math.comb(n, n1) <= max_exact:
        idx = np.array(list(itertools.combinations(range(n), n1)))
        C = len(idx)
        M = np.zeros((C, n), bool)
        M[np.arange(C)[:, None], idx] = True
        a = np.median(z[idx], axis=1)
        b = np.nanmedian(np.where(M, np.nan, z[None, :]), axis=1)
        return obs, float(np.mean(np.abs(a - b) >= abs(obs) - tol)), "exact"
    P = rng.permuted(np.tile(z, (n_mc, 1)), axis=1)
    d = np.median(P[:, :n1], axis=1) - np.median(P[:, n1:], axis=1)
    return obs, float((np.sum(np.abs(d) >= abs(obs) - tol) + 1) / (n_mc + 1)), "monte_carlo"


def stratified_perm_median_diff(x, y, bx, by, rng, n_mc=10000):
    """Block-adjusted permutation test: values are centred on the median of their block (both groups pooled) and
    group labels are permuted WITHIN blocks. Statistic: difference of medians of the centred values."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    z = np.concatenate([x, y])
    b = np.concatenate([np.asarray(bx), np.asarray(by)])
    lab = np.concatenate([np.ones(len(x), bool), np.zeros(len(y), bool)])
    zc = z.copy()
    groups = []
    for blk in np.unique(b):
        m = b == blk
        zc[m] = z[m] - np.median(z[m])
        groups.append(np.where(m)[0])
    obs = float(np.median(zc[lab]) - np.median(zc[~lab]))
    tol = 1e-12 + 1e-9 * abs(obs)
    L = np.tile(lab, (n_mc, 1))
    for idx in groups:
        L[:, idx] = rng.permuted(L[:, idx], axis=1)
    Z = np.tile(zc, (n_mc, 1))
    d = np.nanmedian(np.where(L, Z, np.nan), axis=1) - np.nanmedian(np.where(~L, Z, np.nan), axis=1)
    return obs, float((np.sum(np.abs(d) >= abs(obs) - tol) + 1) / (n_mc + 1)), "monte_carlo_stratified"


def bootstrap_ci(x, y, rng, fn=None, B=2000, level=0.95):
    """Percentile bootstrap CI of the difference of medians (default) or of fn(x, y)."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    ix = rng.integers(0, len(x), size=(B, len(x)))
    iy = rng.integers(0, len(y), size=(B, len(y)))
    if fn is None:
        vals = np.median(x[ix], axis=1) - np.median(y[iy], axis=1)
    else:
        vals = np.array([fn(x[a], y[b]) for a, b in zip(ix, iy)])
    a = (1 - level) / 2 * 100
    return tuple(np.percentile(vals, [a, 100 - a]))


def perm_chi2_crosstab(rows, cols, rng, n_mc=5000):
    """Monte-Carlo permutation chi-square for association between two categorical vectors (e.g. group x block),
    plus Cramer's V. Returns dict(chi2, p, cramers_v, n)."""
    rows = np.asarray(rows)
    cols = np.asarray(cols)
    ur, ri = np.unique(rows, return_inverse=True)
    uc, ci = np.unique(cols, return_inverse=True)

    def chi2(r):
        t = np.zeros((len(ur), len(uc)))
        np.add.at(t, (r, ci), 1)
        e = t.sum(1, keepdims=True) * t.sum(0, keepdims=True) / t.sum()
        with np.errstate(divide="ignore", invalid="ignore"):
            v = np.where(e > 0, (t - e) ** 2 / e, 0.0)
        return v.sum()

    obs = chi2(ri)
    cnt = 0
    for _ in range(n_mc):
        cnt += chi2(rng.permutation(ri)) >= obs - 1e-9
    n = len(rows)
    k = min(len(ur), len(uc)) - 1
    v = math.sqrt(obs / (n * k)) if k > 0 and n > 0 else np.nan
    return dict(chi2=float(obs), p=(cnt + 1) / (n_mc + 1), cramers_v=float(v), n=int(n))


def ols_perm_fl(y, g, covars, blocks, rng, n_perm=5000):
    """OLS coefficient of g adjusted for covariates (columns in `covars`, intercept added) with a
    Freedman-Lane permutation p-value (reduced-model residuals permuted within blocks) and a classical t CI.
    Returns dict(beta, se, ci_lo, ci_hi, p_perm, df, n)."""
    y = np.asarray(y, float)
    g = np.asarray(g, float)
    n = len(y)
    X = np.column_stack([np.ones(n)] + [np.asarray(c, float) for c in covars]) if covars else np.ones((n, 1))
    Xf = np.column_stack([X, g])
    df = n - Xf.shape[1]
    if df <= 0 or np.linalg.matrix_rank(Xf) < Xf.shape[1]:
        return dict(beta=np.nan, se=np.nan, ci_lo=np.nan, ci_hi=np.nan, p_perm=np.nan, df=df, n=n)
    beta, *_ = np.linalg.lstsq(Xf, y, rcond=None)
    res = y - Xf @ beta
    s2 = res @ res / df
    cov = s2 * np.linalg.inv(Xf.T @ Xf)
    se = math.sqrt(cov[-1, -1]) if cov[-1, -1] > 0 else 0.0
    if se == 0.0 or not np.isfinite(se):  # constant outcome: no estimable coefficient
        return dict(beta=float(beta[-1]), se=np.nan, ci_lo=np.nan, ci_hi=np.nan, p_perm=np.nan, df=int(df), n=int(n))
    t = sps.t.ppf(0.975, df)
    # reduced model
    Hx = X @ np.linalg.pinv(X)
    Mx = np.eye(n) - Hx
    gr = Mx @ g
    gg = gr @ gr
    fit_red = Hx @ y
    res_red = y - fit_red
    t_obs = beta[-1] / se
    blk = np.asarray(blocks)
    R = np.tile(res_red, (n_perm, 1))
    for b in np.unique(blk):
        idx = np.where(blk == b)[0]
        R[:, idx] = rng.permuted(R[:, idx], axis=1)
    Ys = fit_red[None, :] + R
    b1 = Ys @ gr / gg
    MY = Ys @ Mx
    rss = np.sum(MY * MY, axis=1) - b1 * b1 * gg
    s2s = np.maximum(rss, 1e-300) / df
    ts = b1 / np.sqrt(s2s / gg)
    cnt = int(np.sum(np.abs(ts) >= abs(t_obs) - 1e-9))
    return dict(beta=float(beta[-1]), se=float(se), ci_lo=float(beta[-1] - t * se), ci_hi=float(beta[-1] + t * se),
                p_perm=(cnt + 1) / (n_perm + 1), df=int(df), n=int(n))


# ================================================================== study-agnostic analysis functions
import pandas as pd  # noqa: E402


def cliffs_delta(x, y):
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    if len(x) == 0 or len(y) == 0:
        return np.nan
    d = np.sign(np.subtract.outer(x, y))
    return float(d.mean())


def contrasts_from_config(meta, cfg):
    """List of (name, case_labels, control_labels). Empty when the metadata carry no group labels."""
    st = cfg["stats"]
    gcol = st.get("group_column", "group")
    if gcol not in meta.columns:
        return []
    labels = sorted(x for x in meta.loc[~meta.is_blank, gcol].unique() if x)
    if len(labels) < 2:
        return []
    c = st.get("contrasts", "all_pairs")
    if c == "all_pairs":
        out = []
        for i in range(len(labels)):
            for j in range(i + 1, len(labels)):
                out.append((f"{labels[j]}_vs_{labels[i]}", [labels[j]], [labels[i]]))
        return out
    return [(x["name"], list(x["case"]), list(x["control"])) for x in c]


def welch(x, y, level=0.95):
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    if len(x) < 2 or len(y) < 2:
        return dict(diff=np.nan, ci_lo=np.nan, ci_hi=np.nan, p_welch=np.nan)
    d = x.mean() - y.mean()
    vx, vy = x.var(ddof=1) / len(x), y.var(ddof=1) / len(y)
    se = math.sqrt(vx + vy)
    if se == 0:
        return dict(diff=float(d), ci_lo=np.nan, ci_hi=np.nan, p_welch=np.nan)
    df = (vx + vy) ** 2 / (vx ** 2 / (len(x) - 1) + vy ** 2 / (len(y) - 1))
    t = sps.t.ppf(0.5 + level / 2, df)
    p = 2 * sps.t.sf(abs(d / se), df)
    return dict(diff=float(d), ci_lo=float(d - t * se), ci_hi=float(d + t * se), p_welch=float(p))


def mann_whitney_p(x, y):
    """Two-sided Mann-Whitney p. NaN when either arm is empty or all values are tied (test undefined; scipy
    versions disagree on this degenerate case)."""
    if len(x) == 0 or len(y) == 0:
        return np.nan
    if np.unique(np.concatenate([np.asarray(x, float), np.asarray(y, float)])).size == 1:
        return np.nan
    try:
        return float(sps.mannwhitneyu(x, y, alternative="two-sided").pvalue)
    except ValueError:
        return np.nan


def ols_adjusted(y, g, covars, level=0.95):
    """Classical OLS coefficient for indicator g with covariates (intercept added). Returns dict."""
    y = np.asarray(y, float)
    n = len(y)
    X = np.column_stack([np.ones(n)] + [np.asarray(c, float) for c in covars] + [np.asarray(g, float)])
    df = n - X.shape[1]
    if df <= 0 or np.linalg.matrix_rank(X) < X.shape[1]:
        return dict(beta=np.nan, ci_lo=np.nan, ci_hi=np.nan, p=np.nan, df=df)
    b, *_ = np.linalg.lstsq(X, y, rcond=None)
    res = y - X @ b
    s2 = res @ res / df
    cov = s2 * np.linalg.inv(X.T @ X)
    se = math.sqrt(cov[-1, -1]) if cov[-1, -1] > 0 else np.nan
    if not se == se or se == 0:
        return dict(beta=float(b[-1]), ci_lo=np.nan, ci_hi=np.nan, p=np.nan, df=df)
    t = sps.t.ppf(0.5 + level / 2, df)
    return dict(beta=float(b[-1]), ci_lo=float(b[-1] - t * se), ci_hi=float(b[-1] + t * se),
                p=float(2 * sps.t.sf(abs(b[-1] / se), df)), df=int(df))


def _covariate_columns(sub, names, depth_col="n_precursors"):
    cols, used = [], []
    for c in names:
        if c == "depth":
            cols.append(np.log2(sub[depth_col].astype(float).clip(lower=1)).values)
            used.append("log2_depth")
        elif c == "block":
            if sub["block"].nunique() > 1:
                for lv in sorted(sub["block"].unique())[1:]:
                    cols.append((sub["block"] == lv).astype(float).values)
                used.append("block")
        elif c in sub.columns:
            v = pd.to_numeric(sub[c], errors="coerce")
            if v.notna().all():
                cols.append(v.values.astype(float))
                used.append(c)
    return cols, used


def signal_fraction_tests(qc, cfg, rng, fraction_col="bacterial_signal_fraction", label="all bacterial-assigned"):
    """Run-level log2 relative bacterial signal fraction compared between groups.
    Zero-signal acquisitions are KEPT by default (pseudocount = half the smallest positive fraction) and the number
    of zero-signal runs is reported; a sensitivity row excluding them is added."""
    st = cfg["stats"]
    gcol = st.get("group_column", "group")
    s = qc[(qc.acquisition_state == "MEASURED") & (~qc.is_blank)].copy()
    s = s[s[fraction_col].notna()]   # undefined fraction (no quantified identification at all in the run) is not zero
    meta_like = s.rename(columns={gcol: "group"}) if gcol != "group" else s
    ctr = contrasts_from_config(meta_like.assign(is_blank=False), cfg)
    pos = s[fraction_col][s[fraction_col] > 0]
    pc = float(pos.min() / 2) if len(pos) else np.nan
    rows = []
    for policy in ("keep_zero_with_pseudocount", "exclude_zero"):
        d = s.copy()
        if policy == "exclude_zero":
            d = d[d[fraction_col] > 0]
        d["y"] = np.log2(d[fraction_col].where(d[fraction_col] > 0, pc))
        for name, case, ctrl in ctr:
            a = d[d[gcol].isin(case)]
            b = d[d[gcol].isin(ctrl)]
            w = welch(a.y, b.y, st.get("ci_level", 0.95))
            r = dict(outcome=f"log2 {fraction_col}", feature_set=label, zero_policy=policy, contrast=name,
                     n_case=len(a), n_control=len(b),
                     n_zero_case=int((a[fraction_col] == 0).sum()), n_zero_control=int((b[fraction_col] == 0).sum()),
                     pseudocount=pc if policy.startswith("keep") else np.nan,
                     median_diff_log2=median_diff(a.y, b.y) if len(a) and len(b) else np.nan,
                     mean_diff_log2=w["diff"], ci_lo=w["ci_lo"], ci_hi=w["ci_hi"], p_welch=w["p_welch"],
                     p_mann_whitney=mann_whitney_p(a.y, b.y), hodges_lehmann=hodges_lehmann(a.y, b.y) if len(a) and len(b) else np.nan,
                     cliffs_delta=cliffs_delta(a.y, b.y))
            sub = pd.concat([a, b])
            g = sub[gcol].isin(case).astype(float).values
            covs, used = _covariate_columns(sub, st.get("covariates", []), st.get("depth_measure", "n_precursors"))
            if used:
                o = ols_adjusted(sub.y.values, g, covs, st.get("ci_level", 0.95))
                r.update(adjusted_for="+".join(used), adj_beta=o["beta"], adj_ci_lo=o["ci_lo"], adj_ci_hi=o["ci_hi"], adj_p=o["p"])
            else:
                r.update(adjusted_for="", adj_beta=np.nan, adj_ci_lo=np.nan, adj_ci_hi=np.nan, adj_p=np.nan)
            rows.append(r)
    T = pd.DataFrame(rows)
    if len(T):
        T["q_bh_welch"] = np.nan
        for pol in T.zero_policy.unique():
            m = T.zero_policy == pol
            T.loc[m, "q_bh_welch"] = bh(T.loc[m, "p_welch"].values)
    return T


def feature_tests(rows_bact, qc, cfg, quantity="pg_quantity"):
    """Per bacterial protein group and contrast: detection (Fisher exact, Newcombe CI of the difference in detection
    proportion) and conditional abundance among detected runs (log2; Welch, Mann-Whitney, Hodges-Lehmann, Cliff's
    delta) with BH correction within each test family."""
    st = cfg["stats"]
    gcol = st.get("group_column", "group")
    mind = int(st.get("min_detected_per_group", 3))
    s = qc[(qc.acquisition_state == "MEASURED") & (~qc.is_blank)]
    ctr = contrasts_from_config(s.rename(columns={gcol: "group"}).assign(is_blank=False) if gcol != "group" else s.assign(is_blank=False), cfg)
    if not ctr or rows_bact.empty:
        return pd.DataFrame()
    gmap = s.set_index("run")[gcol].to_dict()
    qcol = quantity if rows_bact[quantity].notna().any() else "precursor_quantity"
    agg = "max" if qcol == "pg_quantity" else "sum"
    Q = rows_bact[rows_bact.run.isin(gmap)].groupby(["protein_group", "run"])[qcol].agg(agg).reset_index()
    out = []
    for name, case, ctrl in ctr:
        rc = [r for r, g in gmap.items() if g in case]
        rk = [r for r, g in gmap.items() if g in ctrl]
        for pg, g in Q.groupby("protein_group"):
            dv = g.set_index("run")[qcol]
            a_det = [r for r in rc if r in dv.index]
            b_det = [r for r in rk if r in dv.index]
            a, b = len(a_det), len(b_det)
            p_det = fisher_p(a, len(rc) - a, b, len(rk) - b)
            lo, hi = newcombe_diff_ci(a, len(rc), b, len(rk))
            r = dict(protein_group=pg, contrast=name, n_case=len(rc), n_control=len(rk), detected_case=a, detected_control=b,
                     detection_diff=(a / len(rc) - b / len(rk)) if len(rc) and len(rk) else np.nan,
                     detection_diff_ci_lo=lo, detection_diff_ci_hi=hi, p_detection_fisher=p_det)
            x = np.log2(dv.loc[a_det].clip(lower=1e-300)) if a_det else np.array([])
            y = np.log2(dv.loc[b_det].clip(lower=1e-300)) if b_det else np.array([])
            if a >= mind and b >= mind:
                w = welch(x, y)
                r.update(cond_abundance_tested=True, cond_mean_diff_log2=w["diff"], cond_ci_lo=w["ci_lo"], cond_ci_hi=w["ci_hi"],
                         p_cond_welch=w["p_welch"], p_cond_mann_whitney=mann_whitney_p(x, y), cond_hodges_lehmann=hodges_lehmann(x, y),
                         cond_cliffs_delta=cliffs_delta(x, y))
            else:
                r.update(cond_abundance_tested=False, cond_mean_diff_log2=np.nan, cond_ci_lo=np.nan, cond_ci_hi=np.nan,
                         p_cond_welch=np.nan, p_cond_mann_whitney=np.nan, cond_hodges_lehmann=np.nan, cond_cliffs_delta=np.nan)
            out.append(r)
    T = pd.DataFrame(out)
    T["q_detection_bh"] = np.nan
    T["q_cond_welch_bh"] = np.nan
    for c in T.contrast.unique():
        m = T.contrast == c
        T.loc[m, "q_detection_bh"] = bh(T.loc[m, "p_detection_fisher"].values)
        T.loc[m, "q_cond_welch_bh"] = bh(T.loc[m, "p_cond_welch"].values)
    return T
