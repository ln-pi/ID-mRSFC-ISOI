"""Panel D: signed cross-Run animal heterogeneity and independent diagnostics.

The sampling unit is the animal, not a Run or an unordered pair of animals.
The cross-Run U statistic targets reproducible between-animal variation if
Run errors are independent conditional on animal. Stable nuisance variation can
also contribute; neither a positive estimate nor its interval establishes
longitudinal persistence, biology, or an onset week.
"""
from dataclasses import dataclass
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import t

from plugins.function.geometry.crossval import crossvalidated
from srcs.utils.storage import save_table


GROUPS = ("Aseries", "Nseries")
CONTRAST = "N_minus_A"
COHORTS = ("available_paired", "fixed_window")
WEEK_COLUMNS = (
    "cohort", "series", "week", "estimate", "low", "high", "n", "n_pairs", "n_A", "n_N", "n_pairs_A",
    "n_pairs_N", "leave_low", "leave_high", "jackknife_variance", "df", "level", "interval_type", "status", "reason",
    "ordinary_dispersion", "ordinary_dispersion_run_1", "ordinary_dispersion_run_2", "run_rms", "n_edges", "weighting",
)
LEAVE_COLUMNS = (
    "cohort", "series", "week", "removed_series", "removed_mouse", "estimate", "n", "n_pairs", "n_A", "n_N",
    "n_pairs_A", "n_pairs_N", "status",
)
AUDIT_COLUMNS = (
    "cohort", "series", "week", "mouse", "included", "reason", "run_rms", "run_1", "run_2", "run_1_valid",
    "run_2_valid", "run_1_reason", "run_2_reason", "incomplete_fixed_weeks",
)


@dataclass
class _Sample:
    mice: list
    estimate: float
    leave: np.ndarray
    variance: float
    ordinary: tuple
    run_rms: float

    @property
    def n(self):
        return len(self.mice)


def _pairs(n):
    return n * (n - 1) // 2


def _pair_mean(matrix):
    n = len(matrix)
    return float(matrix[np.triu_indices(n, k=1)].mean()) if n >= 2 else np.nan


def _ordinary_dispersion(array):
    # Mean squared Euclidean distance of unique pairs, divided by edge count.
    i, j = np.triu_indices(len(array), k=1)
    return float(np.mean(np.square(array[i] - array[j]))) if len(i) else np.nan


def _sample(mice, values, minimum):
    n = len(mice)
    run1, run2 = values[:, 0, :], values[:, 1, :]
    rms = float(np.sqrt(np.mean(np.square(run1 - run2), axis=1)).mean()) if n else np.nan
    ordinary = (_ordinary_dispersion(run1), _ordinary_dispersion(run2))
    estimate, variance = np.nan, np.nan
    leave = np.full(n, np.nan)
    if n >= max(2, minimum):
        matrix, _ = crossvalidated(run1, run2, mode="identity")
        estimate = _pair_mean(matrix)
        if n >= 3:
            for i in range(n):
                remaining = np.arange(n) != i
                # A deletion removes all pairs touching this animal. The n−1
                # estimate may use two animals even when the full-sample floor is higher.
                leave[i] = _pair_mean(matrix[np.ix_(remaining, remaining)])
            variance = (n - 1) / n * float(np.square(leave - leave.mean()).sum())
    return _Sample(mice, estimate, leave, variance, ordinary, rms)


def _range(values):
    return (float(values.min()), float(values.max())) if len(values) and np.isfinite(values).all() else (np.nan, np.nan)


def _interval(estimate, leave, variance, df, level, interval, reason=""):
    lower, upper = _range(leave)
    result = dict(low=np.nan, high=np.nan, leave_low=lower, leave_high=upper,
                  jackknife_variance=variance, df=np.nan, level=np.nan, interval_type="not_available",
                  status="ok" if np.isfinite(estimate) else "insufficient_n", reason=reason)
    if np.isfinite(estimate) and not reason and np.isfinite(variance) and variance > 0 and np.isfinite(df) and df > 0:
        half_width = t.ppf((1.0 + level) / 2.0, df) * np.sqrt(variance)
        if np.isfinite(half_width):
            result.update(low=estimate - half_width, high=estimate + half_width,
                          df=df, level=level, interval_type=interval)
            return result
    if np.isfinite(lower):
        result["interval_type"] = "leave_one_range_not_ci"
    if not result["reason"]:
        result["reason"] = "degenerate_or_unavailable_jackknife_variance"
    return result


def _group_week(group, jack_min, level):
    reason = ("insufficient_mice_for_estimate" if not np.isfinite(group.estimate) else
              "below_jackknife_mouse_threshold" if group.n < jack_min else "")
    return dict(estimate=group.estimate, n=group.n, n_pairs=_pairs(group.n),
                ordinary_dispersion=float(np.mean(group.ordinary)), ordinary_dispersion_run_1=group.ordinary[0],
                ordinary_dispersion_run_2=group.ordinary[1], run_rms=group.run_rms,
                **_interval(group.estimate, group.leave, group.variance, group.n - 1,
                            level, "pointwise_jackknife_t", reason))


def _contrast_week(a, n, jack_min, level):
    estimate = n.estimate - a.estimate
    complete = (a.n >= 3 and n.n >= 3 and np.isfinite(a.leave).all() and np.isfinite(n.leave).all())
    leave = np.concatenate((n.estimate - a.leave, n.leave - a.estimate)) if complete else np.array([])
    variance = a.variance + n.variance
    # Use ratios to the total variance to avoid squaring large/small estimates.
    df = np.nan
    if np.isfinite(variance) and variance > 0:
        df = 1 / ((a.variance / variance) ** 2 / (a.n - 1) + (n.variance / variance) ** 2 / (n.n - 1))
    reason = ("insufficient_mice_for_estimate_in_one_or_both_groups" if not np.isfinite(estimate) else
              "below_jackknife_mouse_threshold_in_one_or_both_groups" if min(a.n, n.n) < jack_min else "")
    return dict(estimate=estimate, n_A=a.n, n_N=n.n, n_pairs_A=_pairs(a.n), n_pairs_N=_pairs(n.n),
                ordinary_dispersion=float(np.mean(n.ordinary) - np.mean(a.ordinary)),
                ordinary_dispersion_run_1=n.ordinary[0] - a.ordinary[0],
                ordinary_dispersion_run_2=n.ordinary[1] - a.ordinary[1], run_rms=n.run_rms - a.run_rms,
                **_interval(estimate, leave, variance, df, level, "pointwise_welch_satterthwaite_jackknife_t", reason))


def _leave_rows(cohort, week, a, n):
    for index, group in enumerate((a, n)):
        series = GROUPS[index]
        n_after = group.n - 1
        for mouse, estimate in zip(group.mice, group.leave):
            yield dict(cohort=cohort, series=series, week=week, removed_series=series, removed_mouse=mouse,
                       estimate=estimate, n=n_after, n_pairs=_pairs(n_after),
                       status="ok" if np.isfinite(estimate) else "unavailable_after_deletion")
            count_a, count_n = (n_after, n.n) if index == 0 else (a.n, n_after)
            contrast = n.estimate - estimate if index == 0 else estimate - a.estimate
            yield dict(cohort=cohort, series=CONTRAST, week=week, removed_series=series, removed_mouse=mouse,
                       estimate=contrast, n_A=count_a, n_N=count_n, n_pairs_A=_pairs(count_a), n_pairs_N=_pairs(count_n),
                       status="ok" if np.isfinite(contrast) else "unavailable_after_deletion")


def _selections(store, scope):
    mice = sorted(store.mice)
    mouse_indices = [store.mice.index(mouse) for mouse in mice]
    run_indices = [store.runs.index(run) for run in scope["runs"]]
    values = np.take(np.take(store.F_z, mouse_indices, axis=0), run_indices, axis=2)
    recorded = np.take(np.take(store.valid_record, mouse_indices, axis=0), run_indices, axis=2)
    reasons = np.take(np.take(store.invalid_reason, mouse_indices, axis=0), run_indices, axis=2)
    finite = np.isfinite(values).all(axis=-1)
    available = recorded & finite
    paired = available.all(axis=-1)
    fixed_ix = [store.weeks.index(week) for week in scope["fixed_weeks"]]
    fixed = paired[:, fixed_ix]
    return mice, values, available, paired, fixed, np.where(
        available, "", np.where(recorded, "nonfinite_edge_vector", np.where(reasons != "", reasons, "invalid_run")))


def _select_week(group, store, selections, scope, cohort, week):
    mice, values, available, paired, fixed, reasons = selections
    w = store.weeks.index(week)
    complete = fixed.all(axis=1)
    use = paired[:, w] & (complete if cohort == "fixed_window" else True)
    matched = [mouse for mouse, included in zip(mice, use) if included]
    sample = _sample(matched, values[use, w], scope["min_mice"])
    rows = []
    for i, mouse in enumerate(mice):
        missing = [key for key, found in zip(scope["fixed_weeks"], fixed[i]) if not found]
        reason = ("current_requires_both_runs" if not paired[i, w] else
                  "incomplete_fixed_window" if cohort == "fixed_window" and missing else "included")
        rms = float(np.sqrt(np.mean(np.square(values[i, w, 0] - values[i, w, 1])))) if use[i] else np.nan
        rows.append(dict(cohort=cohort, series=group, week=week, mouse=mouse, included=bool(use[i]),
                         reason=reason, run_rms=rms, run_1=scope["runs"][0], run_2=scope["runs"][1],
                         run_1_valid=bool(available[i, w, 0]), run_2_valid=bool(available[i, w, 1]),
                         run_1_reason=reasons[i, w, 0], run_2_reason=reasons[i, w, 1],
                         incomplete_fixed_weeks=json.dumps(missing)))
    return sample, rows


def compute_d(stores, analysis, destination):
    """Write Panel D CSV products from already validated EdgeStores; return panel status."""
    cfg = analysis.get("heterogeneity", {})
    if not cfg.get("enabled", False):
        return {"status": "disabled", "reason": "analysis.heterogeneity.enabled is false or unset"}
    scope = analysis["scope"]
    if cfg["weighting"] != "identity":
        raise ValueError("Panel D supports only identity weighting")
    jack_min = cfg["min_jackknife_mice"]
    if type(jack_min) is not int or jack_min < 4:
        raise ValueError("Panel D min_jackknife_mice must be an integer >= 4")
    level = analysis["inference"]["level"]
    prepared = {group: _selections(stores[group], scope) for group in GROUPS}
    n_edges = stores[GROUPS[0]].F_z.shape[-1]
    reports, departures, audit = [], [], []
    for cohort in COHORTS:
        for week in scope["weeks"]:
            context = dict(cohort=cohort, week=week, n_edges=n_edges, weighting="identity")
            samples = []
            for group in GROUPS:
                sample, rows = _select_week(group, stores[group], prepared[group], scope, cohort, week)
                samples.append(sample)
                reports.append(dict(**context, series=group, **_group_week(sample, jack_min, level)))
                audit.extend(rows)
            reports.append(dict(**context, series=CONTRAST, **_contrast_week(*samples, jack_min, level)))
            departures.extend(_leave_rows(cohort, week, *samples))
    destination = Path(destination)
    for name, table, columns in (("heterogeneity_week", reports, WEEK_COLUMNS),
                                 ("heterogeneity_leave_mouse", departures, LEAVE_COLUMNS),
                                 ("run_repeatability", audit, AUDIT_COLUMNS)):
        save_table(destination / f"{name}.csv", pd.DataFrame(table, columns=columns), index=False)
    ok = any(row["status"] == "ok" and row["series"] in GROUPS for row in reports)
    return dict(
        status="ok" if ok else "insufficient_n",
        reason="" if ok else "no group-week met the minimum mouse count with both Runs",
        eligible_cohorts=list(COHORTS), weighting="identity", n_edges=n_edges,
        min_estimate_mice=max(2, scope["min_mice"]), min_jackknife_mice=jack_min, level=level,
        estimator="mean over unique animal pairs of the signed Run1 and Run2 difference-vector dot product / n_edges",
        assumptions="Conditionally independent Run errors and independent animals. Stable nuisance is not excluded; "
                    "not a cross-week persistence or causal test.",
        interval_method="Pointwise whole-animal delete-one jackknife t, approximate. N minus A uses independent "
                        "group variance sum and Welch–Satterthwaite degrees of freedom; one animal at a time "
                        "from either group for contrast leave-one range. Leave-one ranges are not confidence intervals.",
        units={"estimate": "Fisher-z squared", "ordinary_dispersion": "Fisher-z squared", "run_rms": "Fisher-z"},
        diagnostics={"ordinary_dispersion": "Mean unique-pair squared Euclidean distance per edge, averaged over the two Runs.",
                     "run_rms": "Within-animal RMS between Runs, averaged across eligible animals."},
    )
