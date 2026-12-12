"""Statistics: BH, effect sizes, zero-signal policy, covariate adjustment, configurable / absent group labels."""
import numpy as np
import pandas as pd

from bactrace import stats as ST


def test_bh_known_values():
    q = ST.bh([0.01, 0.04, 0.03, np.nan])
    assert np.allclose(q[:3], [0.03, 0.04, 0.04]) and np.isnan(q[3])


def test_cliffs_delta_and_hl():
    assert ST.cliffs_delta([3, 4], [1, 2]) == 1.0
    assert ST.cliffs_delta([1], [1]) == 0.0
    assert ST.hodges_lehmann([3, 4], [1, 2]) == 2.0


def test_welch_matches_scipy():
    from scipy.stats import ttest_ind
    x, y = [1.0, 2.0, 3.5, 4.0], [0.5, 0.7, 1.1, 2.0, 0.2]
    assert np.isclose(ST.welch(x, y)["p_welch"], ttest_ind(x, y, equal_var=False).pvalue)


def test_ols_adjusted_recovers_effect():
    rng = np.random.default_rng(1)
    n = 60
    depth = rng.normal(0, 1, n)
    g = np.r_[np.zeros(30), np.ones(30)]
    y = 0.5 * g + 2 * depth + rng.normal(0, 0.1, n)
    o = ST.ols_adjusted(y, g, [depth])
    assert abs(o["beta"] - 0.5) < 0.1 and o["p"] < 1e-6


def test_no_groups_no_contrasts(cfg):
    meta = pd.DataFrame(dict(run=["a", "b"], group=["", ""], is_blank=[False, False]))
    assert ST.contrasts_from_config(meta, cfg) == []


def test_configured_contrasts(cfg):
    cfg["stats"]["contrasts"] = [dict(name="T_vs_C", case=["T1", "T2"], control=["C"])]
    meta = pd.DataFrame(dict(run=list("abc"), group=["T1", "T2", "C"], is_blank=False))
    assert ST.contrasts_from_config(meta, cfg) == [("T_vs_C", ["T1", "T2"], ["C"])]


def test_example_stats(example_run):
    out, s, G = example_run
    assert s["stats"]["performed"] and s["stats"]["contrasts"] == ["B_vs_A"]
    T = pd.read_csv(out / "tables" / "stats_signal_fraction.tsv", sep="\t")
    k = T[(T.feature_set == "all bacterial-assigned") & (T.zero_policy == "keep_zero_with_pseudocount")].iloc[0]
    e = T[(T.feature_set == "all bacterial-assigned") & (T.zero_policy == "exclude_zero")].iloc[0]
    assert k.n_control == 5 and e.n_control == 4 and k.n_zero_control == 1     # zero-signal run kept by default
    assert k.mean_diff_log2 > 0 and k.adjusted_for == "log2_depth"
    F = pd.read_csv(out / "tables" / "stats_protein_groups.tsv", sep="\t")
    assert {"p_detection_fisher", "q_detection_bh", "cond_cliffs_delta"} <= set(F.columns)


def test_mann_whitney_all_ties_is_nan():
    assert np.isnan(ST.mann_whitney_p([1.0, 1.0], [1.0, 1.0, 1.0]))
    assert np.isnan(ST.mann_whitney_p([], [1.0]))
    assert 0 < ST.mann_whitney_p([1.0, 2.0, 3.0], [4.0, 5.0, 6.0]) < 1
