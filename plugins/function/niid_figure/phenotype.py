"""Nseries endpoint association against a frozen late-window PC1 feature.

The source must be independently measured and investigator confirmed. There is
no longitudinal phenotype model, between-group association, endpoint selection
based on observed values, or fallback from a requested covariate design.
"""
from collections import Counter, defaultdict
from collections.abc import Mapping
import csv
import json
from pathlib import Path
import re

import numpy as np
import pandas as pd

from srcs.utils.storage import save_json, save_table


SERIES = "Nseries"
FEATURE = "late_pc1_change"
FEATURE_UNITS = "PC1 score"
COLUMN_KEYS = {"series", "mouse", "week", "value", "unit"}
COVARIATES = ("age", "batch")
MATCH_FIELDS = (
    "series", "mouse", "feature_value", "phenotype_value", "included", "reason", "measurement_week",
    "measurement_position", "target_week_offset", "feature_plot", "phenotype_plot", "age", "batch",
)
ASSOCIATION_FIELDS = (
    "series", "cohort", "feature", "feature_units", "phenotype_units", "endpoint_name", "direction", "kind",
    "source", "version", "target_week", "estimate", "low", "high", "n", "status", "reason", "method",
    "interval_level", "valid_repeats", "invalid_repeats", "covariates", "interval_status",
)


def _text(value):
    return isinstance(value, str) and bool(value) and value.strip() == value


def _finite_number(value):
    try:
        number = float(value)
    except (ValueError, TypeError, OverflowError):
        return None
    return number if np.isfinite(number) else None


def _validate(config):
    if (config.get("kind") != "endpoint" or config.get("format") != "csv" or config.get("series") != SERIES
            or config.get("feature") != FEATURE):
        raise ValueError("H supports only a CSV endpoint for Nseries versus late_pc1_change; longitudinal mode is unsupported")
    for key in ("source", "version", "units", "week"):
        if not _text(config.get(key)):
            raise ValueError(f"analysis.phenotype.{key} must be a nonempty string")
    if config.get("direction") not in ("higher_worse", "higher_better", "unsigned"):
        raise ValueError("Invalid phenotype direction")
    if config.get("cohort") not in ("available_paired", "fixed_window"):
        raise ValueError("Invalid phenotype cohort")
    if type(config.get("min_mice")) is not int or config["min_mice"] < 5:
        raise ValueError("Endpoint association requires min_mice >= 5")
    if type(config.get("independent_confirmed")) is not bool:
        raise ValueError("analysis.phenotype.independent_confirmed must be a boolean")
    tolerance = config.get("tolerance_weeks", 0)
    if type(tolerance) not in (int, float) or _finite_number(tolerance) is None or tolerance < 0:
        raise ValueError("Phenotype tolerance_weeks must be finite and nonnegative")
    columns, covariates = config.get("columns"), config.get("covariates", {})
    if not isinstance(columns, Mapping) or set(columns) != COLUMN_KEYS:
        raise ValueError(f"Endpoint columns must map exactly {sorted(COLUMN_KEYS)}")
    if not isinstance(covariates, Mapping) or not set(covariates) <= set(COVARIATES):
        raise ValueError("Endpoint supports only continuous age and categorical batch covariates")
    fields = [*columns.values(), *covariates.values()]
    if any(not _text(field) for field in fields) or len(fields) != len(set(fields)):
        raise ValueError("Endpoint columns and configured covariates must use distinct nonempty CSV fields")
    return columns, covariates, float(tolerance)


def _week_resolver(week_positions):
    """Allow out-of-axis numeric NNw only if the complete saved axis uses that scale."""
    if not isinstance(week_positions, Mapping) or not week_positions:
        raise ValueError("H requires the verified numerical FC week axis")
    labels = {}
    for label, position in week_positions.items():
        number = _finite_number(position)
        if not _text(label) or type(position) not in (int, float) or number is None:
            raise ValueError("Invalid verified FC week axis")
        labels[label] = number

    def numeric(label):
        return _finite_number(label[:-1]) if isinstance(label, str) and re.fullmatch(r"[0-9]+w", label) else None

    standard = all(numeric(label) == position for label, position in labels.items())
    return lambda label: labels[label] if label in labels else numeric(label) if standard else None, standard


def _feature_values(destination, mice, cohort, late):
    """Match C's aggregation: first take the late mean of paired weeks in each mouse."""
    frame = pd.read_csv(destination / "pc1_mouse_change.csv", dtype=str, keep_default_na=False)
    fields = {"cohort", "series", "mouse", "week", "change"}
    if not fields <= set(frame):
        raise ValueError("Saved C mouse table does not declare its feature axes")
    candidates = frame[(frame.cohort == cohort) & (frame.series == SERIES) & frame.week.isin(late)]
    if candidates.duplicated(["mouse", "week"]).any() or not set(candidates.mouse) <= set(mice):
        raise ValueError("Saved C mouse table has duplicate or unknown Nseries identities")
    rows = {key: {row.week: _finite_number(row.change) for row in block.itertuples(index=False)}
            for key, block in candidates.groupby("mouse", sort=False)}
    features = {}
    for mouse in mice:
        values = [rows.get(mouse, {}).get(week) for week in late]
        if all(value is not None for value in values):
            features[mouse] = float(np.mean(values))
    return features


def _source_records(source, columns, covariates, mice, position, target, tolerance, latest, units):
    """Do not choose a nearest measurement: require exactly one eligible time candidate."""
    by_mouse, identities, source_audit = defaultdict(list), defaultdict(list), []
    compatible = set(mice)
    with source.open("r", encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, strict=True)
        fields = reader.fieldnames
        required = set(columns.values()) | set(covariates.values())
        if (not fields or len(fields) != len(set(fields)) or any(not _text(name) for name in fields)
                or not required <= set(fields)):
            raise ValueError("invalid_or_missing_endpoint_csv_columns")
        for row in reader:
            record = {"line": reader.line_num}
            source_audit.append(record)
            if None in row or any(row[name] is None for name in required):
                record["reason"] = "malformed_csv_row"
                continue
            series, mouse, week = (row[columns[key]] for key in ("series", "mouse", "week"))
            record.update(series=series, mouse=mouse, week=week)
            if not _text(series) or not _text(mouse) or not _text(week):
                record["reason"] = "invalid_or_missing_id_or_week"
                continue
            if series != SERIES:
                record["reason"] = "outside_Nseries"
                continue
            when = position(week)
            record["measurement_position"] = when
            # Detect conflicting raw keys even when a row uses an unsupported time label.
            identities[(mouse, "label" if when is None else "position", week if when is None else when)].append(record)
            if mouse not in compatible:
                record["reason"] = "mouse_not_in_saved_Nseries"
            elif when is None:
                record["reason"] = "unknown_measurement_week"
            elif when < latest:
                record["reason"] = "endpoint_predates_late_window_completion"
            elif abs(when - target) > tolerance:
                record["reason"] = "outside_endpoint_tolerance"
            else:
                value = _finite_number(row[columns["value"]])
                age = _finite_number(row[covariates["age"]]) if "age" in covariates else None
                batch = row[covariates["batch"]] if "batch" in covariates else None
                reason = ("phenotype_units_mismatch" if row[columns["unit"]] != units else
                          "missing_or_nonfinite_phenotype" if value is None else
                          "missing_or_invalid_age" if "age" in covariates and (age is None or age < 0) else
                          "missing_or_invalid_batch" if "batch" in covariates and not _text(batch) else "eligible_time")
                record["reason"] = reason
                by_mouse[mouse].append((record, value, age, batch))
    duplicates = [group for group in identities.values() if len(group) > 1]
    for group in duplicates:
        for record in group:
            record["reason"] = "duplicate_or_conflicting_endpoint_key"
    return by_mouse, source_audit, duplicates


def _match(mice, features, by_mouse, source_audit, target):
    status_by_mouse = defaultdict(list)
    for row in source_audit:
        if row.get("series") == SERIES:
            status_by_mouse[row.get("mouse")].append(row["reason"])
    matches = []
    for mouse in mice:
        record = dict(series=SERIES, mouse=mouse, feature_value=features.get(mouse), included=False)
        candidates = by_mouse.get(mouse, [])
        if len(candidates) > 1:
            reason = "ambiguous_endpoint_candidates"
            for candidate, _, _, _ in candidates:
                candidate["reason"] = reason
        elif not candidates:
            reasons = set(status_by_mouse[mouse])
            reason = (next(iter(reasons)) if len(reasons) == 1 else
                      "no_eligible_endpoint_measurement" if reasons else "no_endpoint_measurement")
        else:
            endpoint, value, age, batch = candidates[0]
            reason = endpoint["reason"]
            record.update(measurement_week=endpoint["week"], measurement_position=endpoint["measurement_position"],
                          target_week_offset=endpoint["measurement_position"] - target,
                          phenotype_value=None if reason == "phenotype_units_mismatch" else value, age=age, batch=batch)
            if reason == "eligible_time":
                reason = "included" if mouse in features else "incomplete_paired_late_fc_feature"
                endpoint["reason"] = reason
        record.update(included=reason == "included", reason=reason)
        matches.append(record)
    return matches


def _design(age, batch, covariates, levels, count):
    columns = [np.ones(count)]
    if "age" in covariates:
        if not np.ptp(age) > 0:
            return None
        centered = age - age.mean()
        scale = np.linalg.norm(centered)
        if not 0 < scale < np.inf:
            return None
        columns.append(centered * (np.sqrt(count) / scale))
    if "batch" in covariates:
        if len(levels) < 2 or set(batch) != set(levels):
            return None
        columns.extend((batch == level).astype(float) for level in levels[1:])
    matrix = np.column_stack(columns)
    singular = np.linalg.svd(matrix, compute_uv=False)
    if len(singular) != matrix.shape[1] or singular[-1] <= singular[0] * 1e-8:
        return None
    return matrix


def _statistics(xy, age, batch, covariates, levels):
    if not np.all(np.ptp(xy, axis=0) > 0):
        return None, None, "constant_feature_or_phenotype"
    if covariates:
        design = _design(age, batch, covariates, levels, len(xy))
        if design is None:
            return None, None, "confounded_or_rank_deficient_covariates"
        if len(xy) < design.shape[1] + 3:
            return None, None, "insufficient_residual_degrees_of_freedom"
        points = xy - design @ np.linalg.lstsq(design, xy, rcond=None)[0]
    else:
        points = xy
    centered = points - points.mean(axis=0)
    norms = np.linalg.norm(centered, axis=0)
    original = np.linalg.norm(xy - xy.mean(axis=0), axis=0)
    if np.any(norms <= original * 1e-12) or not np.isfinite(norms).all():
        return None, None, "constant_or_covariate_explained_residual"
    unit = centered / norms
    estimate = float(np.clip(unit[:, 0] @ unit[:, 1], -1, 1))
    return estimate, points, ""


def _association(matches, cfg, inference, covariates):
    selected = [row for row in matches if row["included"]]
    n = len(selected)
    summary = dict(series=SERIES, cohort=cfg["cohort"], feature=FEATURE, feature_units=FEATURE_UNITS,
                   phenotype_units=cfg["units"], endpoint_name=cfg["columns"]["value"], direction=cfg["direction"],
                   kind="endpoint", source=cfg["source"], version=cfg["version"], target_week=cfg["week"], n=n,
                   method="partial_pearson" if covariates else "pearson", interval_level=inference["level"],
                   valid_repeats=0, invalid_repeats=0, covariates=json.dumps(list(covariates)),
                   interval_status="not_attempted")
    if n < cfg["min_mice"]:
        return dict(summary, status="insufficient_n", reason="too_few_matched_mice")
    xy = np.asarray([[row["feature_value"], row["phenotype_value"]] for row in selected], dtype=float)
    age = np.asarray([row["age"] for row in selected], dtype=float) if "age" in covariates else None
    batch = np.asarray([row["batch"] for row in selected]) if "batch" in covariates else None
    sizes = Counter(batch) if batch is not None else {}
    if sizes and min(sizes.values()) < 2:
        return dict(summary, status="unavailable", reason="singleton_batch_cannot_support_adjustment")
    levels = sorted(sizes)
    estimate, points, reason = _statistics(xy, age, batch, covariates, levels)
    if estimate is None:
        return dict(summary, status="unavailable", reason=reason)
    for row, (x, y) in zip(selected, points):
        row.update(feature_plot=x, phenotype_plot=y)
    rng = np.random.default_rng(inference["seed"])
    estimates = []
    # Redo both regressions in each mouse bootstrap, using the original category support.
    distinct_min = 3 + int("age" in covariates) + max(0, len(levels) - 1)
    for draw in rng.integers(0, n, size=(inference["repeats"], n)):
        if len(np.unique(draw)) < distinct_min:
            continue
        value, _, _ = _statistics(xy[draw], age[draw] if age is not None else None,
                                  batch[draw] if batch is not None else None, covariates, levels)
        if value is not None:
            estimates.append(value)
    valid = len(estimates)
    summary.update(status="ok", reason="", estimate=estimate, valid_repeats=valid,
                   invalid_repeats=inference["repeats"] - valid, interval_status="insufficient_bootstrap")
    if valid >= inference["min_valid"]:
        error = (1 - inference["level"]) / 2
        low, high = np.quantile(estimates, [error, 1 - error])
        summary.update(low=low, high=high, interval_status="exploratory_mouse_bootstrap_percentile")
    return summary


def compute_h(stores, analysis, destination, *, assets, week_positions):
    """Publish endpoint audit/matches/association in the caller-owned numerical stage.

    The analysis is conditional on frozen C scores. Numeric NNw outside the
    stored week axis is accepted only on an already verified literal week scale.
    Endpoint week and nonnegative tolerance are in that same scale; a matching
    endpoint still cannot precede completion of the FC late window.
    """
    config = analysis.get("phenotype", {})
    enabled = config.get("enabled", False)
    if type(enabled) is not bool:
        raise ValueError("analysis.phenotype.enabled must be a boolean")
    if not enabled:
        return {"status": "disabled", "reason": "analysis.phenotype.enabled is false"}
    columns, configured_covariates, tolerance = _validate(config)
    covariates = {name: configured_covariates[name] for name in COVARIATES if name in configured_covariates}
    destination = Path(destination)
    destination.mkdir(parents=True, exist_ok=True)
    late = list(analysis["scope"]["late_window"])
    position, numeric_extensions = _week_resolver(week_positions)
    if not late or any(label not in week_positions for label in late):
        raise ValueError("H requires the validated FC late window")
    latest = max(position(label) for label in late)
    target = position(config["week"])
    audit = dict(schema="niid_figure_phenotype_audit", series=SERIES, feature=FEATURE,
                 feature_units=FEATURE_UNITS, cohort=config["cohort"], feature_window=late,
                 reference_week=analysis["scope"]["baseline_week"], late_window_completion_position=latest,
                 target_week=config["week"], target_position=target, tolerance_weeks=tolerance,
                 numeric_week_extensions=numeric_extensions, source=config["source"], version=config["version"],
                 endpoint_name=columns["value"], units=config["units"], direction=config["direction"],
                 independent_confirmed=config["independent_confirmed"], covariates=covariates,
                 matching_policy="one unambiguous endpoint on or after completion; no nearest-choice tie break",
                 longitudinal_supported=False, source_rows=[], mice=[], counts={})

    def finish(status, reason):
        result = dict(status=status, reason=reason, n=audit["counts"].get("included_mice", 0),
                      counts=audit["counts"])
        save_json(destination / "phenotype_audit.json", {**audit, **result})
        return result

    if not config["independent_confirmed"]:
        return finish("unavailable", "independent_endpoint_not_confirmed")
    if target is None:
        return finish("unavailable", "unknown_configured_endpoint_week")
    if target < latest:
        return finish("unavailable", "configured_endpoint_predates_late_window_completion")
    source = assets.get("input")
    if source is None or not Path(source).is_file():
        return finish("missing_input", "independent_endpoint_csv_not_available")
    if SERIES not in stores:
        raise ValueError("H requires the verified Nseries EdgeStore identity")
    mice = sorted(stores[SERIES].mice)
    if len(set(mice)) != len(mice):
        raise ValueError("H requires unique Nseries mice")
    try:
        by_mouse, rows, duplicates = _source_records(Path(source), columns, covariates, mice, position,
                                                     target, tolerance, latest, config["units"])
    except (OSError, UnicodeError, csv.Error, ValueError) as exc:
        audit["source_error"] = (str(exc) if isinstance(exc, ValueError) and str(exc) ==
                                 "invalid_or_missing_endpoint_csv_columns" else type(exc).__name__)
        return finish("unavailable", "invalid_or_unreadable_endpoint_csv")
    audit["source_rows"] = rows
    audit["counts"].update(saved_Nseries_mice=len(mice), input_rows=len(rows), duplicate_keys=len(duplicates))
    if duplicates or any(row["reason"] == "malformed_csv_row" for row in rows):
        audit["source_reason_counts"] = dict(Counter(row["reason"] for row in rows))
        return finish("unavailable", "duplicate_or_conflicting_endpoint_keys" if duplicates else "malformed_endpoint_rows")
    features = _feature_values(destination, mice, config["cohort"], late)
    matches = _match(mice, features, by_mouse, rows, target)
    summary = _association(matches, config, analysis["inference"], covariates)
    audit["mice"] = [{key: row.get(key) for key in ("mouse", "included", "reason", "measurement_week")}
                     for row in matches]
    audit["counts"].update(source_reason_counts=dict(Counter(row["reason"] for row in rows)),
                           mouse_reason_counts=dict(Counter(row["reason"] for row in matches)),
                           complete_late_feature_mice=len(features), included_mice=summary["n"])
    audit["association"] = {key: summary[key] for key in ("method", "interval_status", "valid_repeats", "invalid_repeats")}
    save_table(destination / "phenotype_matches.csv", pd.DataFrame(matches, columns=MATCH_FIELDS), index=False)
    save_table(destination / "phenotype_association.csv", pd.DataFrame([summary], columns=ASSOCIATION_FIELDS), index=False)
    return finish(summary["status"], summary["reason"])
