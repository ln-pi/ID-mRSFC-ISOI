"""Render eligible NIID panels from published numerical products only."""
from collections.abc import Mapping
import json
from math import isfinite
from numbers import Integral, Real
from pathlib import Path

import matplotlib as mpl
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.cm import ScalarMappable
from matplotlib.colors import TwoSlopeNorm, to_rgba
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np
import pandas as pd

from srcs.core.artifacts import write_json
from srcs.utils.visualization import settings as visualization_settings

PANELS = "ABCDEFGH"
AXIS_PANELS = "ABCE"
WIDE_PANELS = "ADFG"
MIN_PANEL_SIZES = {"D": (7.5, 4.9), "F": (8.4, 4.7), "G": (6.5, 4.4), "H": (6.4, 4.0)}
GROUPS = ("Aseries", "Nseries")
SHORT = {"Aseries": "A", "Nseries": "N"}
MARKER = {"Aseries": "o", "Nseries": "^"}
LINE = {"Aseries": "--", "Nseries": "-"}
TITLES = {
    "A": "Shared FC principal-component space",
    "B": "Within-mouse PC1 change",
    "C": "Direct N − A contrast in PC1 change",
    "D": "Cross-Run reproducible between-mouse differences",
    "E": "Within-mouse FC pattern change",
    "F": "Late-window network-organized edge effects",
    "G": "Significant NBS subnetworks on the brain atlas",
    "H": "Independent endpoint association within Nseries",
}
# G reports statistical and spatial availability separately via _g_availability.
UNAVAILABLE = {"disabled", "insufficient_n", "missing_input", "invalid_input", "unavailable"}
_CONTRAST = "N_minus_A"
_CI = {"pointwise_jackknife_t", "pointwise_welch_satterthwaite_jackknife_t"}
_D_COLUMNS = ("estimate", "low", "high", "leave_low", "leave_high", "n", "n_A", "n_N",
              "ordinary_dispersion", "run_rms", "level")
_F_COLUMNS = ("estimate", "low", "high", "n_A", "n_N", "pc1_contribution")
_RAW_EDGES = "F_z"
_SPACES = (_RAW_EDGES, "demeaned_F_z")
_GRAPH_SCHEMA = "niid_figure_graph_geometry"
_MOUSE_SERIES = "Nseries"


def _finite(value, label):
    if isinstance(value, bool) or not isinstance(value, Real) or not isfinite(value):
        raise ValueError(f"{label} must be a finite number")
    return float(value)


def _size(value, label):
    if not isinstance(value, (list, tuple)) or len(value) != 2:
        raise ValueError(f"{label} must contain width and height in inches")
    result = [_finite(number, label) for number in value]
    if min(result) <= 0:
        raise ValueError(f"{label} must be positive")
    return result


def _selection(value, allowed, label):
    if (not isinstance(value, (list, tuple)) or not value
            or any(not isinstance(item, str) or item not in allowed for item in value)
            or len(set(value)) != len(value)):
        raise ValueError(f"{label} must be a nonempty list of unique values from {list(allowed)}")
    return [item for item in allowed if item in value]


def validate_render(render, analysis):
    """Return a serializable, strict, effective presentation configuration."""
    allowed = {
        "panels", "snapshot_weeks", "weeks", "cohort", "formats", "dpi", "figsize", "panel_size",
        "font_family", "font_size", "group_colors", "linewidth", "point_size", "individual_alpha",
        "interval_alpha", "axis_limits", "edge_limit", "edge_colormap", "network_order", "roi_order", "missing_color",
        "graph_width_range", "optional_panel_height",
    }
    if not isinstance(render, Mapping) or any(not isinstance(key, str) for key in render):
        raise ValueError("render must be a mapping with string keys")
    if "graph_max_edges" in render:
        raise ValueError("render.graph_max_edges is retired: remove it; G draws entire significant NBS components")
    if unknown := set(render) - allowed:
        raise ValueError(f"Unknown render keys: {', '.join(sorted(unknown))}")
    scope = analysis["scope"]
    all_weeks = list(scope["weeks"])
    theme = visualization_settings()
    colors = dict(zip(GROUPS, theme["series_colors"]))
    active = AXIS_PANELS + ''.join(panel for key, panel in (("heterogeneity", "D"), ("edges", "F"),
                                                           ("graph", "G"), ("phenotype", "H"))
                                if analysis.get(key, {}).get("enabled", False))
    result = dict(
        panels=[panel for panel in PANELS if panel in active], cohort="available_paired", formats=["pdf", "svg", "png"],
        dpi=theme["defaults"]["render_dpi"], figsize=[10.8, 8.8], panel_size=[4.2, 2.8],
        font_family="DejaVu Sans", font_size=9.0, group_colors=colors, linewidth=1.8,
        point_size=24.0, individual_alpha=0.24, interval_alpha=0.17, axis_limits={},
        edge_limit=None, edge_colormap=theme["colormaps"]["diverging"], network_order=None, roi_order=None,
        missing_color=theme["missing_color"], graph_width_range=[.6, 3.0], optional_panel_height=4.7,
    )
    result.update(render)
    result["panels"] = _selection(result["panels"], PANELS, "render.panels")
    result["weeks"] = _selection(render.get("weeks", all_weeks), all_weeks, "render.weeks")
    default_snaps = [week for week in result["weeks"] if week in {scope['baseline_week'], '09w', '12w'}]
    if not default_snaps:
        weeks = result["weeks"]
        default_snaps = list(dict.fromkeys((weeks[0], weeks[len(weeks) // 2], weeks[-1])))
    result["snapshot_weeks"] = _selection(render.get("snapshot_weeks", default_snaps),
                                          result["weeks"], "render.snapshot_weeks")
    result["formats"] = _selection(result["formats"], ("pdf", "svg", "png"), "render.formats")
    if result["cohort"] not in ("available_paired", "fixed_window"):
        raise ValueError("render.cohort must be available_paired or fixed_window")
    dpi = result["dpi"]
    if isinstance(dpi, bool) or not isinstance(dpi, Integral) or dpi <= 0:
        raise ValueError("render.dpi must be a positive integer")
    result["dpi"] = int(dpi)
    for key in ("figsize", "panel_size"):
        result[key] = _size(result[key], f"render.{key}")
    family = result["font_family"]
    if not isinstance(family, str) or not family.strip():
        raise ValueError("render.font_family must be a nonempty font name")
    result["font_family"] = family.strip()
    for key in ("font_size", "linewidth", "point_size", "individual_alpha", "interval_alpha"):
        number = _finite(result[key], f"render.{key}")
        if (key.endswith("alpha") and not 0 < number <= 1) or (not key.endswith("alpha") and number <= 0):
            raise ValueError(f"render.{key} must be in (0, 1]" if key.endswith("alpha")
                             else f"render.{key} must be positive")
        result[key] = number
    colors = result["group_colors"]
    if not isinstance(colors, Mapping) or set(colors) != set(GROUPS):
        raise ValueError("render.group_colors must map exactly Aseries and Nseries to colors")
    normalized_colors = {}
    for group in GROUPS:
        color = colors[group]
        try:
            if not isinstance(color, str) or to_rgba(color)[-1] != 1:
                raise ValueError("not an opaque color string")
        except ValueError as exc:
            raise ValueError(f"render.group_colors.{group} must be an opaque Matplotlib color string") from exc
        normalized_colors[group] = mpl.colors.to_hex(color)
    result["group_colors"] = normalized_colors
    widths = _size(result["graph_width_range"], "render.graph_width_range")
    if widths[0] > widths[1]:
        raise ValueError("render.graph_width_range must be ordered [minimum, maximum]")
    result["graph_width_range"] = widths
    extra_height = _finite(result["optional_panel_height"], "render.optional_panel_height")
    if extra_height <= 0:
        raise ValueError("render.optional_panel_height must be positive")
    result["optional_panel_height"] = extra_height
    if result["edge_limit"] is not None:
        result["edge_limit"] = _finite(result["edge_limit"], "render.edge_limit")
        if result["edge_limit"] <= 0:
            raise ValueError("render.edge_limit must be strictly positive")
    name = result["edge_colormap"]
    if not isinstance(name, str) or name not in mpl.colormaps:
        raise ValueError("render.edge_colormap must be a registered colormap")
    color = result["missing_color"]
    if not isinstance(color, str) or not mpl.colors.is_color_like(color) or to_rgba(color)[-1] != 1:
        raise ValueError("render.missing_color must be an opaque Matplotlib color string")
    result["missing_color"] = mpl.colors.to_hex(color)
    for key in ("network_order", "roi_order"):
        ids = result[key]
        if ids is not None and (not isinstance(ids, list) or not ids
                                or any(not isinstance(x, str) or not x.strip() for x in ids)
                                or len(set(ids)) != len(ids)):
            raise ValueError(f"render.{key} requires a list of unique nonempty labels")
    limits = result["axis_limits"]
    if not isinstance(limits, Mapping) or set(limits) - set(AXIS_PANELS):
        raise ValueError("render.axis_limits must be a mapping keyed by A, B, C or E")
    normalized_limits = {}
    for panel, axes in limits.items():
        if not isinstance(axes, Mapping) or not axes or set(axes) - ({"x", "y"} if panel == "A" else {"y"}):
            raise ValueError(f"render.axis_limits.{panel} accepts {'x and/or y' if panel == 'A' else 'only y'}")
        normalized_limits[panel] = {}
        for axis, pair in axes.items():
            label = f"render.axis_limits.{panel}.{axis}"
            if not isinstance(pair, (list, tuple)) or len(pair) != 2:
                raise ValueError(f"{label} must be an increasing [min, max] pair")
            start, end = (_finite(value, label) for value in pair)
            if end <= start:
                raise ValueError(f"{label} must be increasing")
            normalized_limits[panel][axis] = [start, end]
    result["axis_limits"] = normalized_limits
    return result


def _json(root, name):
    path = Path(root) / name
    return json.loads(path.read_text(encoding="utf-8")) if path.is_file() else None


def _boolean(frame, key):
    values = frame[key].astype(str).str.casefold()
    if not values.isin(("true", "false", "1", "0")).all():
        raise ValueError(f"Saved {key} values must be true/false or 1/0")
    return values.isin(("true", "1"))


def _table(root, name, required, numbers=(), *, optional=False):
    path = Path(root) / name
    if optional and not path.is_file():
        return None
    labels = required if optional else ("series", "mouse", "week", "cohort", "model", "view")
    frame = pd.read_csv(path, keep_default_na=False, dtype=dict.fromkeys(labels, str),
                        float_precision="round_trip" if name.startswith("nbs_") else None)
    missing_cells = {"": np.nan, "NaN": np.nan, "nan": np.nan}
    required = set(required)
    if optional:
        required.update(numbers)
        missing_cells["NA"] = np.nan
    if missing := required - set(frame.columns):
        raise ValueError(f"{name} is missing columns: {', '.join(sorted(missing))}")
    for key in numbers:
        if key not in frame:
            continue
        try:
            frame[key] = pd.to_numeric(frame[key].replace(missing_cells),
                                       errors="raise")
        except (TypeError, ValueError) as exc:
            raise ValueError(f"{name}.{key} is not numeric") from exc
        if np.isinf(frame[key].to_numpy(dtype=float, na_value=np.nan)).any():
            raise ValueError(f"{name}.{key} contains infinite values")
        if key in ("n", "n_A", "n_N"):
            nonmissing = frame[key].dropna()
            if (nonmissing.lt(0) | nonmissing.ne(np.floor(nonmissing))).any():
                raise ValueError(f"{name}.{key} requires nonnegative integer counts")
    return frame


def _unique(frame, keys, name):
    labels = frame[list(keys)]
    if labels.isna().any(axis=None) or labels.eq("").any(axis=None) or frame.duplicated(subset=list(keys)).any():
        raise ValueError(f"{name} has missing or nonunique labels: {', '.join(keys)}")
    return frame


def _positions(weeks, metadata):
    positions = metadata.get("week_positions")
    if positions is None:
        return dict(zip(weeks, range(len(weeks))))
    if not isinstance(positions, Mapping) or not set(weeks) <= set(positions):
        raise ValueError("pca_model.json week_positions must cover the configured timeline")
    values = [_finite(positions[week], f"pca_model.json week_positions.{week}") for week in weeks]
    if any(current >= following for current, following in zip(values, values[1:])):
        raise ValueError("pca_model.json week_positions must strictly increase in analysis order")
    return dict(zip(weeks, values))


def _aligned(frame, timeline, selected):
    return frame[frame.week.isin(selected)].set_index("week").reindex(timeline)


def _interval(frame, panel, fallback):
    valid = frame.loc[frame.estimate.notna() & frame.low.notna() & frame.high.notna()]
    if valid.empty:
        return None
    if (valid.low > valid.high).any():
        raise ValueError(f"Panel {panel} has reversed interval bounds")
    expected = "pointwise_percentile" if panel == "E" else "pointwise_percentile_conditional_frozen_pca"
    if "interval_type" in valid and set(valid.interval_type) != {expected}:
        raise ValueError(f"Panel {panel} has unexpected saved interval semantics")
    levels = list(valid.interval_level.unique()) if "interval_level" in valid else [fallback]
    if len(levels) != 1 or not 0 < _finite(levels[0], f"Panel {panel} interval level") < 1:
        raise ValueError(f"Panel {panel} requires one valid interval level")
    return dict(type=expected, level=float(levels[0]))


def _numeric_panels(root, options, analysis, metadata):
    scope = analysis["scope"]
    cohort, weeks = options["cohort"], options["weeks"]
    status = (_json(root, "panel_status.json") or {}).get("panels", {})
    values, omitted = {}, {}
    for panel in options["panels"]:
        info = status.get(panel, {})
        if panel != "G" and info.get("status") in UNAVAILABLE:
            omitted[panel] = {"status": info["status"], "reason": info.get("reason") or "Panel unavailable"}
            continue
        if panel in "GH":
            section = "graph" if panel == "G" else "phenotype"
            if not analysis.get(section, {}).get("enabled", False):
                omitted[panel] = {"status": "disabled", "reason": f"analysis.{section} is disabled"}
                continue
            if panel == "G":
                nbs, unavailable = _g_availability(root, options)
                if unavailable is not None:
                    omitted[panel] = unavailable
                    continue
                f_data = values.get("F") or prepare_f(root, options, analysis)
                payload = prepare_g(root, options, analysis, f_data, nbs=nbs)
                if payload is None:
                    omitted[panel] = {"status": "missing_input",
                                      "reason": "Panel G requires the saved edge-demeaned F view"}
            else:
                payload = prepare_h(root, options, analysis)
            if payload is not None:
                values[panel] = payload
        elif panel in "DF":
            section = "heterogeneity" if panel == "D" else "edges"
            if not analysis.get(section, {}).get("enabled", False):
                omitted[panel] = {"status": "disabled", "reason": f"analysis.{section} is disabled"}
                continue
            prepare = prepare_d if panel == "D" else prepare_f
            payload = prepare(root, options, analysis)
            if payload is not None:
                values[panel] = payload
        elif panel == "A":
            name = "pca_scores.csv"
            frame = _table(root, name, ("model", "view", "series", "mouse", "week", "pc1", "pc2"), ("pc1", "pc2"))
            preferred = metadata.get("primary_model", analysis["pca"]["method"])
            frame = frame[(frame.model == preferred) & (frame.view == "mouse_week")
                          & frame.series.isin(GROUPS) & frame.week.isin(options["snapshot_weeks"])]
            frame = _unique(frame, ("series", "mouse", "week"), name)
            audit = root / "cohort_audit.csv"
            if audit.is_file():
                rows = _table(root, audit.name, ("panel", "cohort", "series", "mouse", "week", "included"))
                rows = rows[(rows.panel == "A") & (rows.cohort == cohort) & rows.week.isin(options["snapshot_weeks"])]
                keys = ["series", "mouse", "week"]
                rows = _unique(rows, keys, audit.name)
                rows = rows.loc[_boolean(rows, "included"), keys]
                frame = frame.merge(rows, on=keys, how="inner", validate="one_to_one")
            elif cohort == "fixed_window":
                raise ValueError("Fixed-window PCA snapshots require the saved A cohort audit")
            frame = frame.dropna(subset=["pc1", "pc2"])
            count = frame.groupby(["week", "series"], observed=True).size().unstack(fill_value=0)
            count = count.reindex(columns=GROUPS, fill_value=0)
            enough = count.ge(scope["min_mice"]).all(axis=1)
            if enough.any():
                model = metadata.get("models", {}).get(preferred, {})
                values[panel] = dict(frame=frame[frame.week.isin(count.index[enough])], model=preferred,
                                     model_info=model, interval=None)
        else:
            name = {"B": "pc1_group_week.csv", "C": "pc1_contrast.csv", "E": "pattern_change_week.csv"}[panel]
            counts = ("n_A", "n_N") if panel == "C" else ("n",)
            keys = ("week",) if panel == "C" else ("series", "week")
            numbers = ("estimate", "low", "high", *counts)
            frame = _table(root, name, ("cohort", *keys, *numbers), (*numbers, "interval_level"))
            frame = frame[(frame.cohort == cohort) & frame.week.isin(weeks)]
            if panel != "C":
                frame = frame[frame.series.isin(GROUPS)]
            if panel == "E":
                frame = frame[frame.week != scope["baseline_week"]]
            frame = _unique(frame, keys, name)
            if (frame.estimate.notna() & frame.week.ne(scope["baseline_week"])).any():
                if frame.loc[frame.estimate.notna(), list(counts)].isna().any(axis=None):
                    raise ValueError(f"{name} lacks counts for some stored estimates")
                values[panel] = dict(frame=frame, interval=_interval(frame, panel, analysis["inference"]["level"]))
                if panel == "B":
                    name = "pc1_mouse_change.csv"
                    mice = _table(root, name, ("cohort", "series", "mouse", "week", "change"), ("change",))
                    mice = mice[(mice.cohort == cohort) & mice.series.isin(GROUPS) & mice.week.isin(weeks)]
                    values[panel]["mice"] = _unique(mice, ("series", "mouse", "week"), name)
        if panel not in values:
            omitted.setdefault(panel, dict(status="insufficient_n", reason="No finite data for this view and its displayed weeks"))
    return values, omitted


def _rc(options):
    size = options["font_size"]
    return {
        "font.family": [options["font_family"], "DejaVu Sans"], "font.size": size,
        "axes.titlesize": size, "axes.labelsize": size, "axes.spines.top": False,
        "axes.spines.right": False, "axes.linewidth": 0.7, "xtick.labelsize": size * 0.8,
        "ytick.labelsize": size * 0.85, "legend.fontsize": size * 0.82,
        "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white",
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "path",
    }


def _figure(figsize):
    figure = Figure(figsize=figsize, layout="constrained")
    FigureCanvasAgg(figure)
    return figure


def _legend(options):
    return [Line2D([], [], color=options["group_colors"][group], linestyle=LINE[group],
                   marker=MARKER[group], markersize=options["point_size"] ** 0.5,
                   linewidth=options["linewidth"], label=group) for group in GROUPS]


def _interval_title(interval):
    if interval is None:
        return "No uncertainty intervals shown"
    suffix = " (frozen PCA)" if interval["type"].endswith("frozen_pca") else ""
    return f"Shading and whiskers: {100 * interval['level']:g}% pointwise bootstrap{suffix}"


def _limit(ax, panel, options):
    for axis, bounds in options["axis_limits"].get(panel, {}).items():
        getattr(ax, f"set_{axis}lim")(*bounds)


def _limits(ax):
    return {axis: [float(value) for value in getattr(ax, f"get_{axis}lim")()] for axis in ("x", "y")}


def _snapshots(container, data, context):
    options, metadata = context["options"], data["model_info"]
    frame = data["frame"]
    snapshots = [week for week in options["snapshot_weeks"] if frame.week.eq(week).any()]
    omitted = [week for week in options["snapshot_weeks"] if week not in snapshots]
    axes = container.subplots(1, len(snapshots), sharex=True, sharey=True, squeeze=False)[0]
    variance_ratio = metadata.get("explained_variance_ratio")
    if variance_ratio is not None:
        if len(variance_ratio) != 2 or any(not 0 <= _finite(ratio, "PCA explained variance ratio") <= 1 for ratio in variance_ratio):
            raise ValueError("PCA metadata must contain two valid explained variance ratios")
        pc_label = [f"PC{i} ({ratio:.1%})" for i, ratio in enumerate(variance_ratio, 1)]
    else:
        pc_label = ["PC1", "PC2"]
    sizes = {}
    for ax, week in zip(axes, snapshots):
        sizes[week] = {}
        for group in GROUPS:
            block = frame[(frame.week == week) & (frame.series == group)]
            sizes[week][group] = len(block)
            if block.empty:
                continue
            color = options["group_colors"][group]
            shape = MARKER[group]
            ax.scatter(block.pc1, block.pc2, s=options["point_size"], c=color, marker=shape,
                       alpha=0.58 if group == "Aseries" else 0.83, edgecolors="none", zorder=2)
            center = block[["pc1", "pc2"]].mean()
            ax.scatter(center.pc1, center.pc2, s=options["point_size"] * 2.9, marker=shape,
                       facecolors="white", edgecolors=color, linewidths=1.4, zorder=3)
            ax.scatter(center.pc1, center.pc2, s=options["point_size"] * 0.25, c=color, marker=shape, zorder=4)
        ax.axvline(0, color="#e0e0e0", linewidth=0.7, zorder=0)
        ax.axhline(0, color="#e0e0e0", linewidth=0.7, zorder=0)
        ax.set_title(f"{week}  ·  n: {sizes[week]['Aseries']} A, {sizes[week]['Nseries']} N",
                     wrap=False)
        ax.set_xlabel(pc_label[0])
    axes[0].set_ylabel(pc_label[1])
    axes[-1].legend(handles=_legend(options), loc="best", frameon=False)
    _limit(axes[0], "A", options)
    return dict(limits=_limits(axes[0]), displayed_weeks=snapshots, omitted_weeks=omitted,
                n=sizes, model=data["model"], explained_variance_ratio=variance_ratio,
                near_degenerate=metadata.get("near_degenerate"))


def _band(ax, x, frame, color, alpha):
    low, high = frame.low.to_numpy(dtype=float), frame.high.to_numpy(dtype=float)
    valid = np.isfinite(low) & np.isfinite(high) & frame.estimate.notna().to_numpy()
    if not valid.any():
        return
    ax.fill_between(x, low, high, where=valid, color=color, alpha=alpha, linewidth=0, zorder=1)
    # A singleton interval has no area; show its bounds without bridging adjacent gaps.
    previous, following = np.r_[False, valid[:-1]], np.r_[valid[1:], False]
    singles = valid & ~(previous | following)
    if singles.any():
        ax.vlines(x[singles], low[singles], high[singles], color=color,
                  alpha=max(alpha, 0.5), linewidth=0.9, zorder=2)


def _count(value):
    return "–" if pd.isna(value) else str(int(value))


def _series_lines(ax, frame, context):
    options, timeline, x = context["options"], context["timeline"], context["x"]
    counts = {}
    for group in GROUPS:
        aligned = _aligned(frame[frame.series == group], timeline, options["weeks"])
        color = options["group_colors"][group]
        _band(ax, x, aligned, color, options["interval_alpha"])
        ax.plot(x, aligned.estimate, color=color, linestyle=LINE[group], marker=MARKER[group],
                markersize=options["point_size"] ** 0.5, linewidth=options["linewidth"],
                label=group, alpha=0.84 if group == "Aseries" else 1.0, zorder=4)
        counts[group] = aligned.n
    return counts


def _time_panel(container, panel, data, context):
    ax = container.subplots()
    options, timeline, x = context["options"], context["timeline"], context["x"]
    baseline = context["baseline"]
    if panel == "B":
        for (group, _), frame in data["mice"].groupby(["series", "mouse"], sort=True):
            individual = _aligned(frame, timeline, options["weeks"])
            color = options["group_colors"][group]
            ax.plot(x, individual.change, color=color, linestyle=LINE[group], marker=MARKER[group],
                    markersize=options["point_size"] ** 0.5 * 0.48,
                    linewidth=options["linewidth"] * 0.52,
                    alpha=options["individual_alpha"] * (0.62 if group == "Aseries" else 1), zorder=2)
    if panel == "C":
        aligned = _aligned(data["frame"], timeline, options["weeks"])
        color = context["contrast_color"]
        _band(ax, x, aligned, color, options["interval_alpha"])
        ax.plot(x, aligned.estimate, color=color, linestyle="-", marker="D", markersize=options["point_size"] ** 0.5,
                linewidth=options["linewidth"], zorder=4)
        counts = dict(zip(GROUPS, (aligned.n_A, aligned.n_N)))
    else:
        counts = _series_lines(ax, data["frame"], context)
        ax.legend(handles=_legend(options), loc="best", frameon=False)
    if panel in ("B", "C"):
        ax.axhline(0, color="#787878", linewidth=0.8, zorder=0)
    if baseline in timeline:
        ax.axvline(context["positions"][baseline], color="#a0a0a0", linestyle=":", linewidth=0.9, zorder=0)
    grid_color = "#ededed"
    ax.grid(axis="y", color=grid_color, linewidth=0.65)
    ax.set_axisbelow(True)
    tick = [f"{week}\nA {_count(counts['Aseries'].loc[week])}\nN {_count(counts['Nseries'].loc[week])}"
            for week in timeline]
    ax.set_xticks(x, tick)
    pad = min(np.diff(x)) * 0.33 if len(x) > 1 else 0.5
    ax.set_xlim(x[0] - pad, x[-1] + pad)
    ax.set_xlabel("Post-injection week · n mice (A, N)")
    ax.set_title(_interval_title(data["interval"]), loc="left", fontsize=options["font_size"] * 0.78)
    ax.set_ylabel({"B": "PC1 change vs. reference (score)", "C": "N − A change (PC1 score)",
                   "E": "Pattern distance (1 − r)"}[panel])
    if panel == "E" and ax.get_ylim()[0] < 0:
        ax.set_ylim(bottom=0)
    _limit(ax, panel, options)
    return dict(limits=_limits(ax), displayed_weeks=list(options["weeks"]), interval=data["interval"],
                n={group: {week: None if pd.isna(val) else int(val) for week, val in values.items()}
                   for group, values in counts.items()})


def prepare_d(root, options, analysis):
    """Select the saved within-week reproducible heterogeneity and diagnostic summaries."""
    frame = _table(root, "heterogeneity_week.csv", ("cohort", "series", "week", "interval_type"),
                   _D_COLUMNS, optional=True)
    if frame is None:
        return None
    groups = (*GROUPS, _CONTRAST)
    frame = frame.loc[frame.cohort.eq(options["cohort"]) & frame.week.isin(options["weeks"])
                      & frame.series.isin(groups)].copy()
    if frame.duplicated(["series", "week"]).any():
        raise ValueError("Duplicate heterogeneity estimates for the selected series and week")
    group_frame = frame[frame.series.isin(GROUPS)]
    if not group_frame.estimate.notna().any():
        return None
    for key, table in (("n", group_frame), ("n_A", frame[frame.series.eq(_CONTRAST)]),
                       ("n_N", frame[frame.series.eq(_CONTRAST)])):
        if table.loc[table.estimate.notna(), key].isna().any():
            raise ValueError(f"heterogeneity_week.csv lacks {key} for available estimates")
    for lo, hi in (("low", "high"), ("leave_low", "leave_high")):
        if (frame[lo] > frame[hi]).any():
            raise ValueError(f"Invalid D interval order: {lo}, {hi}")
    stale = ~frame.interval_type.isin(_CI) & (frame.low.notna() | frame.high.notna())
    if stale.any():
        raise ValueError("D confidence bounds require a recognized whole-animal jackknife interval")
    valid = frame.interval_type.isin(_CI)
    if valid.any() and (frame.loc[valid, ["low", "high", "level"]].isna().any(axis=None)
                        or not frame.loc[valid, "level"].between(0, 1, inclusive="neither").all()):
        raise ValueError("D jackknife confidence intervals require both bounds and a level in (0, 1)")
    return {"frame": frame}


def _metric_line(ax, x, y, color, marker, linestyle, options, *, label):
    ax.plot(x, y, color=color, linestyle=linestyle, marker=marker, label=label,
            markersize=options["point_size"] ** .5 * .82, linewidth=options["linewidth"], zorder=4)


def _d_uncertainty(ax, x, row, color, options):
    """CI is shaded (single points use solid whiskers); fallback is dashed and never a CI."""
    low, high = (row[k].to_numpy(dtype=float) for k in ("low", "high"))
    ci = np.isfinite(low) & np.isfinite(high) & row.estimate.notna().to_numpy()
    ax.fill_between(x, low, high, where=ci, alpha=options["interval_alpha"], color=color, zorder=2)
    singleton = ci & ~np.r_[False, ci[:-1]] & ~np.r_[ci[1:], False]
    if singleton.any():
        ax.vlines(x[singleton], low[singleton], high[singleton], color=color, alpha=.65, linewidth=1.25, zorder=3)
    leave_lo, leave_hi = (row[k].to_numpy(dtype=float) for k in ("leave_low", "leave_high"))
    use_range = (~ci & np.isfinite(leave_lo) & np.isfinite(leave_hi)
                 & row.estimate.notna().to_numpy() & row.interval_type.eq("leave_one_range_not_ci").to_numpy())
    if use_range.any():
        ax.vlines(x[use_range], leave_lo[use_range], leave_hi[use_range], color=color,
                  linestyle="--", linewidth=1.05, alpha=.86, zorder=3)
        for endpoint in (leave_lo, leave_hi):
            ax.plot(x[use_range], endpoint[use_range], linestyle="none", marker="_", color=color,
                    markersize=4, alpha=.86, zorder=3)
    return {
        "jackknife_ci_levels": sorted(set(float(level) for level in row.loc[ci, "level"])),
        "ci_weeks": row.index[ci].tolist(), "fallback_leave_one_range_weeks": row.index[use_range].tolist(),
    }


def _counts(values):
    return {week: int(value) if pd.notna(value) else None for week, value in values.items()}


def _d_axis(ax, x, timeline, context, title, unit, *, signed=False, counts=None):
    options = context["options"]
    ax.set_title(title, loc="left", fontsize=options["font_size"] * .92)
    ax.set_ylabel(unit)
    grid_color = "#ededed"
    ax.grid(axis="y", color=grid_color, linewidth=.65)
    ax.set_axisbelow(True)
    if signed:
        ax.axhline(0, color="#787878", linewidth=.8, zorder=0)
    baseline = context.get("baseline")
    if baseline in timeline:
        ax.axvline(x[timeline.index(baseline)], color="#a0a0a0", linestyle=":", linewidth=.9, zorder=0)
    if counts:
        def label(value):
            return "–" if value is None else str(value)
        ticklabels = [f"{week}\n{label(counts[GROUPS[0]][week])}/{label(counts[GROUPS[1]][week])}" for week in timeline]
    else:
        ticklabels = timeline
    ax.set_xticks(x, ticklabels, fontsize=options["font_size"] * (.71 if len(timeline) > 9 else .8))
    pad = min(np.diff(x)) * .35 if len(x) > 1 else .5
    ax.set_xlim(x[0] - pad, x[-1] + pad)
    ax.set_xlabel("Week · n mice (A/N)" if counts else "Post-injection week")
    return _limits(ax)


def draw_d(container, data, context):
    """Draw separated D estimands/diagnostics; failed intervals never look like CIs."""
    options, timeline, x = context["options"], list(context["timeline"]), np.asarray(context["x"])
    aligned = {group: data["frame"][data["frame"].series.eq(group)].set_index("week").reindex(timeline)
               for group in (*GROUPS, _CONTRAST)}
    diagnostics = (
        ("ordinary_dispersion", "Ordinary between-mouse dispersion", "Fisher-z²"),
        ("run_rms", "Same-mouse Run difference (RMS)", "Fisher-z"),
    )
    specs = [("estimate", "Cross-Run mouse heterogeneity", "Fisher-z²")]
    if aligned[_CONTRAST].estimate.notna().any():
        specs.append(("contrast", "Direct N − A heterogeneity", "Fisher-z²"))
    specs.extend(spec for spec in diagnostics if any(aligned[g][spec[0]].notna().any() for g in GROUPS))
    cols = 2 if len(specs) >= 2 else 1
    rows = (len(specs) + cols - 1) // cols
    grid = container.add_gridspec(rows, cols)
    colors = options["group_colors"]
    group_counts = {group: _counts(aligned[group].n) for group in GROUPS}
    axes_meta = {}
    for i, (metric, title, unit) in enumerate(specs):
        row, col = divmod(i, cols)
        slot = grid[row, :] if i == len(specs) - 1 and col == 0 else grid[row, col]
        ax = container.add_subplot(slot)
        uncertainty = {}
        if metric == "contrast":
            block = aligned[_CONTRAST]
            color = context.get("contrast_color", "#38364b")
            _metric_line(ax, x, block.estimate, color, "D", "-", options, label="N − A")
            uncertainty[_CONTRAST] = _d_uncertainty(ax, x, block, color, options)
            counts = dict(zip(GROUPS, map(_counts, (block.n_A, block.n_N))))
        else:
            for group in GROUPS:
                block, color = aligned[group], colors[group]
                _metric_line(ax, x, block[metric], color, MARKER[group], LINE[group], options, label=group)
                if metric == "estimate":
                    uncertainty[group] = _d_uncertainty(ax, x, block, color, options)
            counts = group_counts if metric == "estimate" else None
        if metric == "estimate" or (metric == "contrast" and uncertainty):
            handles, labels = ax.get_legend_handles_labels() if metric == "estimate" else ([], [])
            levels = sorted(set(level for entry in uncertainty.values() for level in entry["jackknife_ci_levels"]))
            if levels:
                handles.append(Patch(facecolor="#666666", edgecolor="#666666", alpha=.35))
                label = f"{100 * levels[0]:g}% jackknife CI" if len(levels) == 1 else "Jackknife CI"
                labels.append(label)
            if any(entry["fallback_leave_one_range_weeks"] for entry in uncertainty.values()):
                handles.append(Line2D([], [], color="#666666", linestyle="--", linewidth=1.15))
                labels.append("Leave-one range (not CI)")
            if handles:
                ax.legend(handles, labels, ncols=2 if len(labels) > 2 else 1, frameon=False,
                          labelspacing=.23, handlelength=1.45, fontsize=options["font_size"] * .73, loc="best")
        limits = _d_axis(ax, x, timeline, context, title, unit,
                         signed=metric in {"estimate", "contrast"}, counts=counts)
        axes_meta[metric] = {"units": unit, "limits": limits, "uncertainty": uncertainty,
                            "n": counts if counts is not None else group_counts}
    return {"displayed_weeks": list(options["weeks"]), "cohort": options["cohort"], "axes": axes_meta,
            "uncertainty_note": "Pointwise whole-mouse jackknife CI or dashed leave-one range (not a CI).",
            "zero_reference": [metric for metric in ("estimate", "contrast") if metric in axes_meta]}


def _exact_order(order, allowed, label):
    if order is None:
        return None
    if (not isinstance(order, (list, tuple)) or any(not isinstance(v, str) for v in order)
            or len(order) != len(allowed) or set(order) != set(allowed)):
        raise ValueError(f"render.{label} must contain each of {allowed} exactly once")
    return list(order)


def _f_layout(root, options):
    pca = _json(root, "pca_model.json") or {}
    identity = _json(root, "numerical_identity.json") or {}
    saved = pca.get("roi_labels")
    if (not isinstance(saved, list) or len(saved) < 2 or any(not isinstance(v, str) or not v for v in saved)
            or len(saved) != len(set(saved))):
        raise ValueError("Panel F requires unique ROI labels from the saved PCA edge basis")
    mapping = identity.get("identity", {}).get("network_mapping", {})
    if not isinstance(mapping, dict) or any(not isinstance(mapping.get(v), str) or not mapping[v] for v in saved):
        raise ValueError("Panel F requires the verified ROI-to-network mapping in numerical_identity.json")
    networks = list(dict.fromkeys(mapping[roi] for roi in saved))
    network_order = _exact_order(options.get("network_order"), networks, "network_order")
    roi_order = _exact_order(options.get("roi_order"), saved, "roi_order")
    if network_order and roi_order is None:
        roi_order = [roi for net in network_order for roi in saved if mapping[roi] == net]
    if roi_order is None:
        roi_order = saved.copy()
    blocks = []
    for i, roi in enumerate(roi_order):
        network = mapping[roi]
        if blocks and blocks[-1]["network"] == network:
            blocks[-1]["stop"] = i + 1
        else:
            blocks.append({"network": network, "start": i, "stop": i + 1})
    if network_order and [block["network"] for block in blocks] != network_order:
        raise ValueError("render.roi_order does not conform to the requested network_order with contiguous network blocks")
    aliases = {"Motor": "Motor", "Somatosensory": "SS", "Visual": "Visual", "DefaultMode": "DM"}
    for index, network in enumerate(dict.fromkeys(block["network"] for block in blocks), start=1):
        short = aliases.get(network, network if len(network) <= 6 else f"Net{index}")
        for block in blocks:
            if block["network"] == network:
                block["label"] = short
    return saved, roi_order, blocks


def prepare_f(root, options, analysis):
    """Load raw/demeaned estimates for the late window, preserve the saved edge basis."""
    frame = _table(root, "edge_contrast.csv", ("cohort", "window", "edge_space", "roi_i", "roi_j"),
                   _F_COLUMNS, optional=True)
    if frame is None:
        return None
    frame = frame[frame.cohort.eq(options["cohort"]) & frame.window.eq("late") & frame.edge_space.isin(_SPACES)]
    if not frame.loc[frame.edge_space.eq(_RAW_EDGES), "estimate"].notna().any():
        return None
    saved, ordered, blocks = _f_layout(root, options)
    display_map = {roi: i for i, roi in enumerate(ordered)}
    saved_map = {roi: i for i, roi in enumerate(saved)}
    arrays, counts = {}, {}
    for edge_space in _SPACES:
        subset = frame[frame.edge_space.eq(edge_space)]
        matrix = np.full((len(ordered), len(ordered)), np.nan, dtype=float)
        visited = set()
        edge_n = []
        for edge in subset.itertuples(index=False):
            ri, rj = edge.roi_i, edge.roi_j
            if ri not in saved_map or rj not in saved_map or saved_map[ri] >= saved_map[rj]:
                raise ValueError(f"Panel F received an edge outside the canonical upper triangle: {ri!r}, {rj!r}")
            i, j = display_map[ri], display_map[rj]
            if (i, j) in visited:
                raise ValueError(f"Duplicate {edge_space} estimate for ROI edge {ri!r}, {rj!r}")
            visited.add((i, j))
            if np.isfinite(edge.estimate):
                if pd.isna(edge.n_A) or pd.isna(edge.n_N):
                    raise ValueError("Finite F estimates require both recorded group counts")
                matrix[i, j] = matrix[j, i] = edge.estimate
                edge_n.append((int(edge.n_A), int(edge.n_N)))
        if edge_n:
            arrays[edge_space] = matrix
            counts[edge_space] = dict(n_finite=len(edge_n), n_total=len(ordered) * (len(ordered) - 1) // 2,
                                      n_A_range=[min(v[0] for v in edge_n), max(v[0] for v in edge_n)],
                                      n_N_range=[min(v[1] for v in edge_n), max(v[1] for v in edge_n)])
    limit = options.get("edge_limit")
    peak = max(float(np.nanmax(np.abs(matrix))) for matrix in arrays.values())
    auto = limit is None
    # A zero-only matrix remains neutral; supply a small positive range for a valid normalization.
    limit = (peak or 1e-6) if auto else float(limit)
    if not np.isfinite(limit) or limit <= 0:
        raise ValueError("render.edge_limit must be a finite positive symmetric bound")
    return {"arrays": arrays, "roi_order": ordered, "network_blocks": blocks, "counts": counts,
            "vmax": limit, "scale_policy": "auto_all_displayed_estimates" if auto else "fixed_symmetric",
            "window": "late", "weeks": analysis["scope"]["late_window"], "peak": peak}


def _f_ticks(ax, data, options):
    ordered, blocks = data["roi_order"], data["network_blocks"]
    fs = options["font_size"]
    ax.set_xticks(range(len(ordered)), ordered, rotation=65, ha="right", fontsize=fs * .65)
    ax.set_yticks(range(len(ordered)), ordered, fontsize=fs * .66)
    ax.tick_params(length=0)
    for block in blocks[1:]:
        divider = block["start"] - .5
        ax.axvline(divider, color="#333333", linewidth=.88)
        ax.axhline(divider, color="#333333", linewidth=.88)
    top = ax.secondary_xaxis("top")
    top.set_xticks([(b["start"] + b["stop"] - 1) / 2 for b in blocks], [b["label"] for b in blocks],
                   fontsize=fs * .73)
    top.tick_params(length=0, pad=3)
    top.spines["top"].set_visible(False)


def draw_f(container, data, context):
    """Draw the same signed, symmetric effect scaling across all shown F spaces."""
    options, arrays = context["options"], data["arrays"]
    color_map = options.get("edge_colormap", "RdBu_r")
    missing = options.get("missing_color", "#d9d9d9")
    cmap = mpl.colormaps[color_map].with_extremes(bad=missing)
    vmax = data["vmax"]
    norm = TwoSlopeNorm(vmin=-vmax, vcenter=0, vmax=vmax)
    axes = container.subplots(1, len(arrays), squeeze=False)[0]
    metadata = {}
    under = over = False
    windows = data["weeks"]
    window_caption = windows[0] if len(windows) == 1 else f"{windows[0]}–{windows[-1]}"
    for ax, (space, matrix) in zip(axes, arrays.items()):
        image = ax.imshow(np.ma.masked_invalid(matrix), interpolation="nearest", origin="upper", cmap=cmap, norm=norm)
        _f_ticks(ax, data, options)
        counts = data["counts"][space]
        def show(bounds):
            return str(bounds[0]) if bounds[0] == bounds[1] else f"{bounds[0]}–{bounds[1]}"
        name = "Raw F_z" if space == _RAW_EDGES else "Edge-mean removed"
        ax.set_title(f"{name} · {window_caption} · n A/N {show(counts['n_A_range'])}/{show(counts['n_N_range'])}",
                     pad=17, fontsize=options["font_size"] * .92)
        upper = matrix[np.triu_indices(matrix.shape[0], k=1)]
        below, above = int((upper < -vmax).sum()), int((upper > vmax).sum())
        under, over = under or below > 0, over or above > 0
        metadata[space] = {**counts, "clipped_negative": below, "clipped_positive": above}
    extend = "both" if under and over else "min" if under else "max" if over else "neither"
    bar = container.colorbar(image, ax=list(axes), shrink=.88, pad=.04, extend=extend, ticks=[-vmax, 0, vmax])
    bar.set_label("Signed N − A window change (Fisher-z)")
    return {"cohort": options["cohort"], "window": data["window"], "window_weeks": list(windows),
            "roi_order": data["roi_order"], "network_blocks": data["network_blocks"], "edge_spaces": metadata,
            "colormap": color_map, "missing_color": missing, "masked_diagonal": True, "units": "Fisher-z",
            "limits": {"vmin": -vmax, "center": 0, "vmax": vmax}, "scale_policy": data["scale_policy"],
            "max_abs_observed": data["peak"], "colorbar_extend": extend, "contrast": _CONTRAST}


def _graph_geometry(data, roi_order):
    if not isinstance(data, dict) or data.get("schema") != _GRAPH_SCHEMA or data.get("reviewed") is not True:
        raise ValueError("G requires the verified and reviewed spatial geometry schema")
    direction = data.get("orientation", {})
    if (not isinstance(direction, dict) or direction.get("left") not in ("left", "right")
            or direction.get("anterior") not in ("up", "down")):
        raise ValueError("G requires the verified lateral and anterior orientation")
    if any(not isinstance(data.get(k), str) or not data[k].strip() for k in ("frame", "source", "version")):
        raise ValueError("G requires recorded geometry source, frame and version")
    raw_nodes = data.get("nodes")
    if not isinstance(raw_nodes, list) or any(not isinstance(node, dict) for node in raw_nodes):
        raise ValueError("G requires saved ordered ROI coordinate records")
    ids = [node.get("roi_id") for node in raw_nodes]
    if (any(not isinstance(key, str) for key in ids) or len(ids) != len(set(ids))
            or set(ids) != set(roi_order)):
        raise ValueError("G geometry ROI labels differ from the verified F edge basis")
    try:
        points = np.array([(node["x"], node["y"]) for node in raw_nodes], dtype=float)
        outline = np.asarray(data["outline"], dtype=float)
        midline = float(data["midline_x"])
    except (KeyError, TypeError, ValueError) as exc:
        raise ValueError("G has invalid published geometry coordinates") from exc
    if (not np.isfinite(points).all() or not np.isfinite(outline).all() or not np.isfinite(midline)
            or outline.ndim != 2 or outline.shape[1:] != (2,) or len(outline) < 4
            or not np.array_equal(outline[0], outline[-1]) or np.ptp(outline, axis=0).min() <= 0):
        raise ValueError("G requires a finite contour closed in the verified coordinate frame")
    if not outline[:, 0].min() < midline < outline[:, 0].max():
        raise ValueError("G midline lies outside the verified contour's lateral range")
    nodes = dict(zip(ids, points.tolist()))
    source = {key: data.get(key) for key in ("frame", "version", "source", "reviewed", "asset_sha256")}
    return nodes, outline, midline, direction, source


def _g_availability(root, options):
    nbs = _json(root, "nbs_status.json")
    if nbs is None:
        return None, {"status": "legacy_bundle", "reason": "No NBS results in this bundle; recompute from mouse data to render G"}
    if nbs.get("cohort") != options["cohort"]:
        return nbs, {"status": "cohort_mismatch", "reason": "The saved NBS cohort differs from the displayed cohort"}
    if nbs.get("status") != "ok":
        return nbs, {"status": nbs.get("status") or "unavailable",
                     "reason": nbs.get("reason") or "No significant NBS components are available for display"}
    if nbs.get("render_status") != "ok":
        return nbs, {"status": nbs.get("render_status") or "unavailable",
                     "reason": nbs.get("render_reason") or "Reviewed geometry is unavailable for the significant NBS components"}
    return nbs, None


def prepare_g(root, options, analysis, f_data, *, nbs=None):
    """Validate and project complete saved NBS components, with no edge-wise inference or re-ranking."""
    space = "demeaned_F_z"
    if not analysis.get("graph", {}).get("enabled", False) or f_data is None or space not in f_data["arrays"]:
        return None
    if nbs is None:
        nbs, unavailable = _g_availability(root, options)
        if unavailable is not None:
            return None
    t0, alpha = (_finite(nbs.get(key), f"nbs_status.json.{key}") for key in ("t0", "alpha"))
    if t0 <= 0 or not 0 < alpha < 1:
        raise ValueError("G requires a positive saved NBS t0 and alpha in (0, 1)")
    comp = _table(root, "nbs_components.csv", ("component_id", "direction"), ("n_nodes", "extent", "p_fwer"), optional=True)
    frame = _table(root, "nbs_component_edges.csv", ("component_id", "roi_i", "roi_j"), ("edge", "t", "estimate"), optional=True)
    geometry = _json(root, "graph_geometry.json")
    if comp is None or frame is None or geometry is None:
        raise ValueError("G NBS render status is ok but components, component edges, or geometry are missing")
    _unique(comp, ("component_id",), "nbs_components.csv")
    _unique(frame, ("component_id", "edge"), "nbs_component_edges.csv")
    if (not comp.direction.isin(("positive", "negative")).all()
            or not comp.component_id.str.fullmatch(r"[1-9][0-9]*").all()
            or not (comp.p_fwer.gt(0) & comp.p_fwer.le(1)).all()
            or not comp.n_nodes.ge(2).all() or not comp.extent.ge(1).all()
            or not comp.n_nodes.eq(np.floor(comp.n_nodes)).all() or not comp.extent.eq(np.floor(comp.extent)).all()
            or set(frame.component_id) - set(comp.component_id)
            or frame.edge.duplicated().any()):
        raise ValueError("G saved NBS component metadata or component edge IDs are inconsistent")
    nodes, outline, midline, orientation, source = _graph_geometry(geometry, f_data["roi_order"])
    mask_meta = geometry.get("mask")
    if not isinstance(mask_meta, dict):
        raise ValueError("G geometry lacks the validated chamber mask metadata")
    with np.load(root / "graph_mask.npz", allow_pickle=False) as stored:
        if not {"mask", "frame", "version", "sha256"} <= set(stored.files):
            raise ValueError("G chamber mask bundle is incomplete")
        chamber = stored["mask"]
        if (str(stored["frame"].item()) != mask_meta.get("frame") or mask_meta.get("frame") != geometry.get("frame")
                or str(stored["version"].item()) != mask_meta.get("version") or mask_meta.get("version") != geometry.get("version")
                or str(stored["sha256"].item()) != mask_meta.get("sha256")
                or mask_meta.get("sha256") != source.get("asset_sha256", {}).get("mask")
                or chamber.dtype.kind != "b" or chamber.shape != (mask_meta.get("height"), mask_meta.get("width"))
                or not chamber.any() or int(chamber.sum()) != mask_meta.get("chamber_pixels")):
            raise ValueError("G chamber mask bundle disagrees with the verified geometry")
    basis = (_json(root, "pca_model.json") or {}).get("roi_labels")
    if not isinstance(basis, list) or basis != list(nodes):
        raise ValueError("G geometry order differs from the canonical saved PCA/F edge basis")
    expected_pairs = [(left, right) for i, left in enumerate(basis) for right in basis[i + 1:]]
    lookup = {name: i for i, name in enumerate(f_data["roi_order"])}
    matrix = f_data["arrays"][space]
    width_min, width_max = options["graph_width_range"]
    bound = f_data["vmax"]
    cmap = mpl.colormaps[options["edge_colormap"]]
    norm = TwoSlopeNorm(vmin=-bound, vcenter=0, vmax=bound)
    components = []
    for c in comp.loc[comp.p_fwer.le(alpha)].itertuples(index=False):
        rows = frame.loc[frame.component_id.eq(c.component_id)].sort_values("edge")
        if len(rows) != c.extent:
            raise ValueError(f"G NBS component {c.component_id!r} is incomplete: expected {c.extent} edges, found {len(rows)}")
        sign = 1 if c.direction == "positive" else -1
        if (not rows.edge.between(0, len(expected_pairs) - 1).all() or not rows.edge.eq(np.floor(rows.edge)).all()
                or not rows.t.mul(sign).gt(t0).all() or not rows.estimate.mul(sign).gt(0).all()):
            raise ValueError(f"G NBS component {c.component_id!r} has invalid edge IDs, signs or t values")
        edges = []
        adjacent = {}
        for row in rows.itertuples(index=False):
            index = int(row.edge)
            if expected_pairs[index] != (row.roi_i, row.roi_j):
                raise ValueError(f"G edge {index} does not match the verified ordered ROI basis")
            in_f = matrix[lookup[row.roi_i], lookup[row.roi_j]]
            if not np.isfinite(in_f) or not np.isclose(in_f, row.estimate, rtol=1e-12, atol=1e-14):
                raise ValueError(f"G edge {index} value does not match the published F {space} estimate")
            adjacent.setdefault(row.roi_i, set()).add(row.roi_j)
            adjacent.setdefault(row.roi_j, set()).add(row.roi_i)
            value = float(in_f)
            weight = min(abs(value) / bound, 1)
            edges.append(dict(component_id=int(c.component_id), edge=index, roi_i=row.roi_i, roi_j=row.roi_j,
                              t=float(row.t), estimate=value, rgba=list(map(float, cmap(norm(value)))),
                              width=float(width_min + (width_max - width_min) * weight), clamped=abs(value) > bound,
                              linestyle="solid" if sign == 1 else "dashed"))
        seen, pending = set(), [next(iter(adjacent))]
        while pending:
            node = pending.pop()
            if node not in seen:
                seen.add(node)
                pending.extend(adjacent[node] - seen)
        if len(seen) != c.n_nodes or len(seen) != len(adjacent):
            raise ValueError(f"G NBS component {c.component_id!r} does not match its connected node count")
        components.append(dict(component_id=int(c.component_id), direction=c.direction, n_nodes=int(c.n_nodes),
                               extent=int(c.extent), p_fwer=float(c.p_fwer), edges=edges))
    if not components:
        raise ValueError("G NBS status is ok but no saved component meets its alpha")
    return dict(nodes=nodes, outline=outline, midline=midline, orientation=orientation, asset=source,
                mask=chamber, mask_meta=mask_meta,
                bound=bound, colormap=options["edge_colormap"], scale_policy=f_data["scale_policy"],
                window=f_data["window"], weeks=f_data["weeks"], edge_space=space, components=components,
                t0=t0, alpha=alpha, width_range=[float(width_min), float(width_max)])


def _directions(ax, orientation, font_size):
    # Compass is expressed in the canonical post-registration plot frame
    # (x right, y up); direction provenance remains in the manifest.
    center = (.89, .13)
    horizontal = {"L": .83, "R": .95} if orientation["left"] == "left" else {"L": .95, "R": .83}
    vertical = {"A": .23, "P": .03} if orientation["anterior"] == "up" else {"A": .03, "P": .23}
    positions = {key: (value, center[1]) for key, value in horizontal.items()}
    positions.update({key: (center[0], value) for key, value in vertical.items()})
    for key, point in positions.items():
        tip = tuple(origin + .68 * (end - origin) for origin, end in zip(center, point))
        ax.annotate("", xy=tip, xytext=center, xycoords="axes fraction",
                    arrowprops=dict(arrowstyle="->", color="#333333", lw=.8), zorder=5)
        ax.text(*point, key, transform=ax.transAxes, va="center", ha="center", zorder=6,
                fontsize=font_size * .7, color="#333333")
    return {key: list(value) for key, value in positions.items()}


def _draw_g_view(ax, data, edges, options):
    """Draw whole significant components over the reviewed brain atlas background."""
    ax.set_title(f"Brain atlas · NBS |t| > {data['t0']:g} · component FWER α = {data['alpha']:g}",
                 fontsize=options["font_size"])
    chamber = data["mask"]
    rgba = np.zeros((*chamber.shape, 4))
    rgba[chamber] = (.945, .955, .965, 1.)
    ax.imshow(rgba, origin="upper", extent=[0, chamber.shape[1], 0, chamber.shape[0]],
              interpolation="nearest", zorder=0)
    outline, nodes = data["outline"], data["nodes"]
    ax.plot(*outline.T, color="#353535", linewidth=1)
    ax.axvline(data["midline"], linestyle=":", color="#a0a0a0", linewidth=.75, zorder=0)
    for row in reversed(edges):
        pair = np.asarray((nodes[row["roi_i"]], nodes[row["roi_j"]]))
        ax.plot(*pair.T, color=row["rgba"], linewidth=row["width"], linestyle=row["linestyle"], zorder=2)
    points = np.asarray(list(nodes.values()))
    ax.scatter(*points.T, marker="o", s=options["point_size"] * .65, facecolor="white", edgecolor="#343434",
               linewidth=.8, zorder=3)
    for label, point in nodes.items():
        # Label outwards from the midline using point offsets (not a second frame).
        sign = 1 if point[0] >= data["midline"] else -1
        ax.annotate(label, point, xytext=(sign * 4, 3), textcoords="offset points", va="bottom",
                    ha="left" if sign > 0 else "right", color="#202020", fontsize=options["font_size"] * .68,
                    bbox=dict(boxstyle="square,pad=0.06", facecolor="white", linewidth=0, alpha=.75), zorder=4)
    ax.set_xlim(outline[:, 0].min() - 4, outline[:, 0].max() + 4)
    ax.set_ylim(outline[:, 1].min() - 4, outline[:, 1].max() + 4)
    ax.set_aspect("equal", adjustable="box")
    ax.set_axis_off()
    markers = _directions(ax, data["orientation"], options["font_size"])
    legend = [Line2D([], [], color="#333333", linestyle="solid" if c["direction"] == "positive" else "dashed",
                     label=(f"{c['component_id']} · {c['direction'].capitalize()} N − A\n"
                            f"{c['extent']} edges · {c['n_nodes']} ROIs · FWER p = {c['p_fwer']:.4g}"))
              for c in data["components"]]
    ax.legend(handles=legend, loc="center left", bbox_to_anchor=(1.02, .5), frameon=False,
              fontsize=options["font_size"] * .78)
    return markers


def draw_g(container, data, context):
    """Draw a single edge-demeaned view, preserving every edge of each significant component."""
    options = context["options"]
    ax = container.subplots()
    components = data["components"]
    displayed = [edge for component in components for edge in component["edges"]]
    markers = _draw_g_view(ax, data, displayed, options)
    bound = data["bound"]
    norm = TwoSlopeNorm(vmin=-bound, vcenter=0, vmax=bound)
    under = any(row["estimate"] < -bound for row in displayed)
    over = any(row["estimate"] > bound for row in displayed)
    extend = "both" if under and over else "min" if under else "max" if over else "neither"
    bar = container.colorbar(ScalarMappable(norm=norm, cmap=data["colormap"]), ax=ax, orientation="horizontal",
                             shrink=.48, extend=extend, ticks=[-bound, 0., bound], pad=.06, aspect=32)
    bar.set_label("Signed N − A window change, relative to the all-edge mean (Fisher-z)")
    return dict(cohort=options["cohort"], window=data["window"], window_weeks=data["weeks"],
                edge_space=data["edge_space"], t0=data["t0"], alpha=data["alpha"],
                components=[dict(component_id=component["component_id"], direction=component["direction"],
                                 n_nodes=component["n_nodes"], extent=component["extent"], p_fwer=component["p_fwer"],
                                 edges=[row["edge"] for row in component["edges"]]) for component in components],
                edges=[dict(row) for row in displayed], asset=data["asset"], mask=data["mask_meta"],
                orientation=dict(**data["orientation"], markers_axes_fraction=markers, midline_x=data["midline"],
                                 plot_x_positive="right", plot_y_positive="up"),
                colormap=data["colormap"], scale_policy=data["scale_policy"], scale_source="full_displayed_F_basis",
                limits=dict(vmin=-bound, center=0., vmax=bound), colorbar_extend=extend,
                rule="all edges of every NBS component with p_FWER <= alpha; no cap or re-ranking",
                width_range_points=data["width_range"], width_rule="min + (max - min) * min(abs(effect) / F.vmax, 1)",
                color_rule="F TwoSlopeNorm with identical registered colormap under/over colors",
                sign_style={"positive": "solid", "negative": "dashed"})


def prepare_h(root, options, analysis):
    """Read the saved one-row association and the exact plotted mouse coordinates."""
    if not analysis.get("phenotype", {}).get("enabled", False):
        return None
    meta = ("series", "cohort", "feature", "feature_units", "phenotype_units", "kind", "source", "version", "direction",
            "target_week", "method", "status", "interval_status", "covariates")
    frame = _table(root, "phenotype_association.csv", meta,
                   ("n", "estimate", "low", "high", "interval_level", "valid_repeats", "invalid_repeats"), optional=True)
    if frame is None or frame.empty:
        return None
    if len(frame) != 1 or frame.iloc[0]["series"] != _MOUSE_SERIES:
        raise ValueError("H requires exactly one prespecified association within Nseries")
    row = frame.iloc[0]
    if row["status"] != "ok":
        return None
    table = _table(root, "phenotype_matches.csv", ("series", "mouse", "included"),
                   ("feature_plot", "phenotype_plot"), optional=True)
    if table is None:
        raise ValueError("H association is available but phenotype matches are missing")
    points = table.loc[_boolean(table, "included"), ["series", "mouse", "feature_plot", "phenotype_plot"]]
    minimum = analysis["phenotype"].get("min_mice", 5)
    if (not points.series.eq(_MOUSE_SERIES).all() or points.mouse.str.strip().eq("").any()
            or points.mouse.duplicated().any() or len(points) != row["n"] or len(points) < minimum
            or points[["feature_plot", "phenotype_plot"]].isna().any(axis=None)):
        raise ValueError("H requires the exact finite plotted N mouse sample of the saved association")
    if row["method"] not in ("pearson", "partial_pearson") or not -1 <= row["estimate"] <= 1:
        raise ValueError("H requires a stored Pearson/partial Pearson coefficient")
    covariates = json.loads(row["covariates"])
    if (not isinstance(covariates, list) or any(not isinstance(value, str) or not value for value in covariates)
            or len(set(covariates)) != len(covariates) or bool(covariates) != (row["method"] == "partial_pearson")):
        raise ValueError("H stored method and covariates are inconsistent")
    low, high, level = (row[k] for k in ("low", "high", "interval_level"))
    with_interval = row["interval_status"] == "exploratory_mouse_bootstrap_percentile"
    if (with_interval and not (-1 <= low <= high <= 1 and 0 < level < 1)) or (
            not with_interval and (row["interval_status"] != "insufficient_bootstrap" or np.isfinite([low, high]).any())):
        raise ValueError("H saved exploratory interval status, bounds or level are invalid")
    unit_keys = ("feature_units", "phenotype_units")
    if any(not row[key].strip() for key in unit_keys):
        raise ValueError("H requires units for both saved coordinates")
    label = row.get("endpoint_name", "") or "Independent phenotype"
    values = {key: row[key] for key in meta if key != "covariates"}
    values.update(estimate=float(row["estimate"]), n=int(row["n"]), covariates=covariates,
                  valid_repeats=int(row["valid_repeats"]) if np.isfinite(row["valid_repeats"]) else None,
                  invalid_repeats=int(row["invalid_repeats"]) if np.isfinite(row["invalid_repeats"]) else None,
                  low=float(low) if np.isfinite(low) else None, high=float(high) if np.isfinite(high) else None,
                  interval_level=float(level) if np.isfinite(level) else None, phenotype_name=label)
    return dict(points=points, association=values, point_space="covariate_residuals" if covariates else "raw")


def draw_h(container, data, context):
    """Plot N mouse coordinates without a fitted regression line or validation claim."""
    ax = container.subplots()
    options, points, meta = context["options"], data["points"], data["association"]
    marker = MARKER[_MOUSE_SERIES]
    color = options["group_colors"][_MOUSE_SERIES]
    ax.scatter(points.feature_plot, points.phenotype_plot, marker=marker, color=color,
               s=options["point_size"], linewidth=.55, edgecolors="#292929", alpha=.88, zorder=3)
    feature = ("Late-window PC1 change" if meta["feature"] == "late_pc1_change" else meta["feature"])
    residuals = " residual" if data["point_space"] == "covariate_residuals" else ""
    ax.set_xlabel(f"{feature}{residuals} ({meta['feature_units']})")
    ax.set_ylabel(f"{meta['phenotype_name']}{residuals} ({meta['phenotype_units']})")
    method = "Partial Pearson" if residuals else "Pearson"
    label = f"{method} r = {meta['estimate']:.2f} · Nseries n = {meta['n']}"
    if meta["low"] is not None:
        label += f"\n{100 * meta['interval_level']:g}% exploratory interval [{meta['low']:.2f}, {meta['high']:.2f}]"
    else:
        label += "\nExploratory interval unavailable"
    label += f"\nSaved cohort: {meta['cohort'].replace('_', ' ')} · target {meta['target_week']}"
    ax.set_title(label, loc="left", fontsize=options["font_size"] * .90)
    ax.grid(axis="both", color="#ededed", linewidth=.65)
    ax.set_axisbelow(True)
    ax.margins(x=.1, y=.13)
    return dict(association=meta, point_space=data["point_space"], units={"x": meta["feature_units"], "y": meta["phenotype_units"]},
                n=meta["n"], one_point_per_mouse=True, regression_line=False, color=color, marker=marker, limits=_limits(ax))


def _panel(container, panel, data, context):
    container.suptitle(f"{panel}   {TITLES[panel]}", x=0.01, ha="left", fontweight="bold",
                      fontsize=context["options"]["font_size"] * 1.12)
    if panel == "A":
        return _snapshots(container, data, context)
    if panel in "GH":
        return (draw_g if panel == "G" else draw_h)(container, data, context)
    if panel in "DF":
        draw = draw_d if panel == "D" else draw_f
        return draw(container, data, context)
    return _time_panel(container, panel, data, context)


def _save(figure, destination, stem, options):
    for ext in options["formats"]:
        figure.savefig(destination / f"{stem}.{ext}", format=ext, dpi=options["dpi"])
    figure.clear()


def _captions(destination, context, drawn, omitted):
    options, baseline = context["options"], context["baseline"]
    descriptions = {
        "A": "One point per mouse and week, scored on the saved common PCA of double-Run mean Fisher-z FC. "
             "Larger open group symbols with a central dot mark the plotted group centroids. "
             "Snapshot axes share their scales; no PCA is fitted in rendering. Explained variance is not a group-effect percentage.",
        "B": f"Individual and group PC1 score changes from the {baseline} post-injection reference. "
             "Individual lines use the same frozen axis as the main PCA. Reference-week zeros are structural, not separate evidence.",
        "C": "Direct Nseries minus Aseries difference in mean within-mouse PC1 change; not a contrast of p-values. "
             "The sign is defined by the frozen PC1 orientation, not by an interpretation of FC strengthening or weakening.",
        "D": "Within-group mean cross-Run products of unique animal-pair differences; negative estimates are retained. "
             "This targets reproducible between-animal variation under independent Run errors, not across-week persistence. "
             "Ordinary dispersion and within-mouse Run RMS are separate diagnostics. Uncertainty uses whole-animal deletion; "
             "small-sample deletion ranges are sensitivity summaries, not confidence intervals.",
        "E": f"Within-mouse FC pattern distance from {baseline}: calculate 1 − Pearson r on the Fisher-z edge vectors "
             "within each Run before averaging the Run distances. The reference self-comparison is excluded.",
        "F": "Direct N − A difference in signed Fisher-z change from the reference; weeks are averaged within each animal first. "
             "A positive cell can mean more positive or less negative FC; it is not evidence of excitation. "
             "The raw and per-acquisition edge-demeaned estimates share one zero-centered color scale. No edge tests are shown.",
        "G": "Exploratory Network-Based Statistic on the same animal-level, edge-demeaned 03w change used by F. "
             "Each mouse contributes one complete 91-edge change vector; positive (t > t0) and negative (t < −t0) "
             "components are formed separately and share a joint permutation maximum. Only components passing the "
             "configured component-wise FWER alpha are drawn in full on the reviewed brain atlas; the chamber mask "
             "is a background and cropping guide, not a comparison. Color is the N − A change relative to each "
             "acquisition's all-edge mean, not raw correlation sign or strengthening/weakening. "
             "No single-edge corrected p-value is reported.",
        "H": "Exploratory mouse-level association with an independently measured endpoint in Nseries only. "
             "The saved endpoint and FC feature selection govern the roster; this plot is not external validation of disease specificity.",
    }
    study = context["scope"]
    lines = ["# NIID longitudinal FC figure", "",
             f"Aseries and Nseries, {study['atlas']} / {study['branch']}, with cohort `{options['cohort']}`.", ""]
    for panel in drawn:
        notes = descriptions[panel]
        interval = drawn[panel].get("interval")
        if panel == "A":
            model = drawn[panel]
            if model["near_degenerate"]:
                notes += " The leading components are near-degenerate; interpret the PC1–PC2 subspace rather than PC1 alone."
            if model["omitted_weeks"]:
                notes += " Requested snapshots lacking sufficient mice in both groups: " + ", ".join(model["omitted_weeks"]) + "."
        elif panel in "BCE":
            notes += " " + _interval_title(interval) + "."
        elif panel == "G":
            note = drawn[panel]
            notes += (f" NBS t0 = {note['t0']:g}; alpha = {note['alpha']:g}; "
                      f"{len(note['components'])} component(s) drawn on the brain atlas.")
            notes += " Edge-mean removed effects are relative to each acquisition’s all-edge mean, not GSR."
        lines.extend((f"**{panel}. {TITLES[panel]}.** {notes}", ""))
    if omitted:
        lines.extend(("## Omitted requested panels", ""))
        lines.extend(f"- **{panel}** — `{info['status']}`: {info['reason']}" for panel, info in omitted.items())
        lines.append("")
    lines.extend(("Counts are mice, not Run measurements. A dash in a count row denotes an unavailable value. "
                  "Gaps are not imputed or connected. Bootstrap intervals are exploratory and pointwise, not simultaneous "
                  "bands or tests. PCA intervals condition on the frozen fitted axis.", ""))
    (destination / "caption.md").write_text("\n".join(lines), encoding="utf-8")
    method = [
        "# Rendering methods", "", "The inputs are saved numerical tables; no FC, PCA, bootstrap, or contrast is refitted during rendering.",
        "", f"The plotted roster uses `{options['cohort']}`. PCA snapshots use the A-panel double-Run roster; "
        "the B, C and E trajectories require the same mouse's reference and follow-up measurements. "
        "Available-paired rosters may vary by week. The fixed-window roster, if selected, is the configured complete-window "
        "sensitivity cohort.",
        "", f"The reference ({baseline}) is post-injection, not pre-disease. Missing data or unselected follow-up weeks leave a break. "
        "Physical time positions come from the saved numerical axis when available. Counts on axes are the exact stored sample "
        "sizes (PCA snapshot counts are the plotted mouse-week points).", "",
        "B/C/E bands use the stored bootstrap endpoints; a standalone valid interval is drawn as a whisker. "
        "D uses stored jackknife intervals where supported; dashed leave-one ranges are not confidence intervals. "
        "F uses one zero-centered scale for both raw and edge-demeaned late-window effects. G inherits that scale for "
        "the complete significant NBS components; G component extents and p-values come from the verified permutation "
        "audit, not a render-time fit. "
        "No significance stars, automatic change point or interpolation is rendered.", "",
    ]
    (destination / "methods.md").write_text("\n".join(method), encoding="utf-8")


def render(numeric: Path, destination: Path, paper: dict):
    """Write combined and single-panel figures, text and render metadata (no index)."""
    numeric, destination = Path(numeric), Path(destination)
    analysis = paper["analysis"]
    options = validate_render(paper["render"], analysis)
    scope = analysis["scope"]
    metadata = _json(numeric, "pca_model.json") or {}
    positions = _positions(scope["weeks"], metadata)
    # Keep nonselected interior weeks on the real timeline so line and band paths break there.
    weeks, selected = list(scope["weeks"]), options["weeks"]
    timeline = weeks[weeks.index(selected[0]):weeks.index(selected[-1]) + 1]
    context = dict(options=options, scope=scope, timeline=timeline, positions=positions, baseline=scope["baseline_week"],
                   x=np.asarray([positions[week] for week in timeline]), contrast_color="#38364b")
    panels, omitted = _numeric_panels(numeric, options, analysis, metadata)
    destination.mkdir(parents=True, exist_ok=True)
    drawn = {}
    with mpl.rc_context(_rc(options)):
        if panels:
            width, height = options["figsize"]
            if panels.keys() & {"G", "H"} and panels.keys() - {"G", "H"}:
                height += options["optional_panel_height"]
            figure = _figure((width, height))
            rows = []
            for panel in panels:
                if (panel not in WIDE_PANELS and rows and len(rows[-1]) == 1
                        and rows[-1][0] not in WIDE_PANELS):
                    rows[-1].append(panel)
                else:
                    rows.append([panel])
            heights = [{"A": 1.05, "D": 1.65, "F": 1.65, "G": 1.65, "H": 1.65}.get(row[0], 1) for row in rows]
            grid = figure.add_gridspec(len(rows), 2, height_ratios=heights)
            for i, row in enumerate(rows):
                for j, panel in enumerate(row):
                    slot = grid[i, :] if len(row) == 1 else grid[i, j]
                    drawn[panel] = _panel(figure.add_subfigure(slot), panel, panels[panel], context)
            _save(figure, destination, "main_figure", options)
            for panel, data in panels.items():
                width, height = options["panel_size"]
                if panel == "A":
                    width *= len(drawn["A"]["displayed_weeks"])
                if panel in MIN_PANEL_SIZES:
                    min_width, min_height = MIN_PANEL_SIZES[panel]
                    width, height = max(width, min_width), max(height, min_height)
                figure = _figure((width, height))
                _panel(figure, panel, data, context)
                _save(figure, destination, f"panel_{panel}", options)
    _captions(destination, context, drawn, omitted)
    write_json(destination / "color_scales.json", dict(
        colors=dict(groups=options["group_colors"], contrast=context["contrast_color"],
                    missing=options["missing_color"]),
        markers=MARKER, linestyles=LINE, panel_order=list(drawn), panels=drawn, omitted_panels=omitted,
        cohort=options["cohort"], timeline=[dict(week=week, position=positions[week]) for week in timeline],
        formats=options["formats"], font_embedding=dict(pdf="TrueType", svg="paths"),
    ))
