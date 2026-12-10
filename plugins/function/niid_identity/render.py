"""Draw saved NIID identity results without fitting, matching, or reranking."""
from __future__ import annotations

import csv
import json
from pathlib import Path

import matplotlib as mpl
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import numpy as np


PANELS = "ABCDE"
MATCH_KEY = ("series", "match_type", "cohort", "query_week", "reference_week", "query_run", "reference_run")
TITLES = {
    "A": "Within-mouse FC pattern change",
    "B": "Same-week identification · forward Run direction",
    "C": "Follow-up-to-reference score matrices",
    "D": "True-match margin in the matrix examples",
    "E": "Follow-up-to-reference identification over time",
}
DEFAULT_COLORS = ("#2c6389", "#b34a32")
HIT_COLOR, TIE_COLOR, INK = "#16765c", "#a76105", "#202935"


def _key(row):
    return tuple(row[name] for name in MATCH_KEY)


def _read(root, name, required):
    with (root / name).open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        fields = reader.fieldnames or []
        if len(fields) != len(set(fields)) or not set(required) <= set(fields):
            raise ValueError(f"{name} has missing or duplicate columns")
        rows = list(reader)
    if any(None in row or None in row.values() for row in rows):
        raise ValueError(f"{name} contains malformed rows")
    return rows


def _unique(rows, key, name):
    out = {}
    for row in rows:
        k = key(row)
        if k in out:
            raise ValueError(f"Duplicate {name} key: {k!r}")
        out[k] = row
    return out


def _number(row, name):
    value = row[name]
    if value.strip().casefold() in {"", "nan", "na", "null"}:
        return None
    number = float(value)
    if not np.isfinite(number):
        raise ValueError(f"Nonfinite {name}: {value!r}")
    return number


def _count(row, name):
    x = _number(row, name)
    if x is None or x < 0 or int(x) != x:
        raise ValueError(f"Invalid {name}: {row[name]!r}")
    return int(x)


def _boolean(value):
    lowered = value.strip().casefold()
    if lowered in {"", "nan", "na", "none"}:
        return None
    if lowered in {"true", "false", "1", "0"}:
        return lowered in {"true", "1"}
    raise ValueError(f"Invalid saved boolean: {value!r}")


def _ids(value):
    ids = json.loads(value) if isinstance(value, str) and value.strip() else value
    if ids in (None, ""):
        return []
    if not isinstance(ids, list) or any(not isinstance(i, str) or not i for i in ids) or len(set(ids)) != len(ids):
        raise ValueError(f"Expected unique nonempty mouse IDs, found {ids!r}")
    return ids


def _limits_y(ax, low, high):
    ax.set_ylim(low, high)
    ax.tick_params(length=2.5, color="#a8afb8")
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.spines["bottom"].set_color("#b4bbc4")
    ax.grid(axis="y", color="#e9edf0", lw=.7, zorder=0)
    ax.set_axisbelow(True)


def _timeline(ax, weeks):
    ax.set_xticks(range(len(weeks)), weeks)
    ax.set_xlim(-.45, len(weeks) - .55 if len(weeks) > 1 else .55)
    ax.set_xlabel("Post-injection week")


def _rate_label(row):
    return f"{row['hits']}/{row['n']}" if row else "—"


class _RenderData:
    def __init__(self, root, config):
        scope, options = config["analysis"], config["render"]
        self.scope = scope
        self.groups = tuple(scope["groups"])
        self.runs = tuple(scope["runs"])
        self.weeks = tuple(scope["weeks"])
        self.reference = scope["reference_week"]
        if len(self.groups) != 2 or len(self.runs) != 2 or self.reference not in self.weeks:
            raise ValueError("Identity rendering requires two series, two Runs, and a reference on the week axis")
        self.follow = self.weeks[self.weeks.index(self.reference) + 1:]
        self.examples = tuple(options["example_weeks"])
        if not self.follow or not self.examples or len(set(self.examples)) != len(self.examples) or not set(self.examples) <= set(self.follow):
            raise ValueError("Example weeks must be unique observed-axis labels after the reference")
        self.colors = dict(zip(self.groups, DEFAULT_COLORS)) | options.get("colors", {})
        self.cmap = options.get("cmap", "coolwarm")
        self.font = float(options.get("font_size", 9))
        self.options = options
        self.pattern_mouse = _read(root, "pattern_change_mouse.csv", ("series", "mouse", "week", "distance", "reason"))
        _unique(self.pattern_mouse, lambda r: (r["series"], r["mouse"], r["week"]), "pattern_change_mouse.csv")
        self.pattern_week = _unique(_read(root, "pattern_change_week.csv", ("series", "week", "n", "estimate")),
                                    lambda r: (r["series"], r["week"]), "pattern_change_week.csv")
        fields = MATCH_KEY + ("mouse", "rank", "margin", "evaluated", "hit", "top_ids", "n_candidates")
        self.matches = {}
        rows = _unique(_read(root, "matches.csv", fields), lambda r: (*_key(r), r["mouse"]), "matches.csv")
        for row in rows.values():
            self.matches.setdefault(_key(row), {})[row["mouse"]] = row
        summary = _read(root, "weekly_summary.csv", MATCH_KEY + ("hits", "n", "rate"))
        self.weekly = _unique(summary, _key, "weekly_summary.csv")
        self.matrices = {}
        entries = json.loads((root / "matrix_index.json").read_text(encoding="utf-8-sig"))
        if not isinstance(entries, list):
            raise ValueError("matrix_index.json must contain a list of indexed matrices")
        indices = _unique(entries, _key, "matrix_index.json")
        with np.load(root / "matrices.npz", allow_pickle=False) as matrices:
            used = set()
            for series in self.groups:
                for week in self.examples:
                    key = self.cross(series, week)
                    item = indices.get(key)
                    if item is None:
                        continue
                    rows, cols = _ids(item["row_ids"]), _ids(item["column_ids"])
                    name = item["npz_key"]
                    if name in used:
                        raise ValueError(f"Duplicate matrix array key: {name!r}")
                    used.add(name)
                    arr = matrices[name]
                    if (arr.dtype.kind not in "iuf" or arr.ndim != 2 or arr.shape != (len(rows), len(cols))
                            or np.isinf(arr).any() or np.any(np.abs(arr[np.isfinite(arr)]) > 1 + 1e-10)):
                        raise ValueError(f"Invalid Pearson score matrix or axis IDs: {name!r}")
                    self.matrices[key] = (item, rows, cols, arr)

    def same(self, series, week):
        return (series, "same_week", "paired_runs", week, week, *self.runs)

    def cross(self, series, week):
        return (series, "cross_week", "fixed_reference", week, self.reference, "mean_runs", "mean_runs")

    def rates(self, kind, series):
        weeks, make = (self.weeks, self.same) if kind == "same" else (self.follow, self.cross)
        values = []
        for week in weeks:
            row = self.weekly.get(make(series, week))
            if row is None:
                values.append(None)
                continue
            hits, n, rate = _count(row, "hits"), _count(row, "n"), _number(row, "rate")
            if (hits > n or (n == 0 and rate is not None)
                    or (n > 0 and (rate is None or not np.isclose(rate, hits / n)))):
                raise ValueError(f"Inconsistent saved hit count/rate: {series} {week}")
            values.append(dict(week=week, hits=hits, n=n, rate=rate))
        return values


def _pattern(container, d):
    ax, counts = container.subplots(2, 1, sharex=True, gridspec_kw={"height_ratios": [5, 1], "hspace": .04})
    out, plotted = {}, []
    x = np.arange(len(d.follow))
    for series, marker, linestyle in zip(d.groups, ("o", "^"), ("--", "-")):
        mice = {}
        for row in d.pattern_mouse:
            if row["series"] == series and row["week"] in d.follow:
                mice.setdefault(row["mouse"], {})[row["week"]] = _number(row, "distance")
        color = d.colors[series]
        for changes in mice.values():
            y = np.asarray([changes.get(w) for w in d.follow], dtype=float)
            plotted.extend(y[np.isfinite(y)])
            ax.plot(x, y, color=color, alpha=.20, lw=.64, marker=marker, ms=1.55)
        summary = []
        for week in d.follow:
            row = d.pattern_week.get((series, week))
            summary.append(dict(week=week, n=_count(row, "n"), estimate=_number(row, "estimate")) if row else None)
        average = np.asarray([r["estimate"] if r else None for r in summary], dtype=float)
        ax.plot(x, average, color=color, lw=2.15, marker=marker, ls=linestyle, ms=3.8, zorder=3, label=f"{series} mean")
        plotted.extend(average[np.isfinite(average)])
        out[series] = {"mice": sorted(mice), "weekly": summary}
    high = min(2., max(.1, max(plotted, default=0.) * 1.06))
    _limits_y(ax, 0, high)
    ax.set_title(f"Relative to own {d.reference} post-injection reference", loc="left", fontsize=d.font * .84)
    ax.set_ylabel("Pattern distance (1 − r)")
    ax.legend(loc="upper left", ncols=2, frameon=False, fontsize=d.font * .8)
    ax.tick_params(axis="x", labelbottom=False, bottom=False)
    counts.set_xlim(-.45, max(len(d.follow) - .55, .55))
    counts.set_ylim(-.63, 1.6)
    counts.set_xticks(x, d.follow)
    counts.tick_params(axis="both", length=0, pad=2, labelsize=d.font * .75)
    counts.set_yticks([1, 0], [f"{series} n" for series in d.groups])
    for spine in counts.spines.values():
        spine.set_visible(False)
    for i, (tick, series) in enumerate(zip(counts.get_yticklabels(), d.groups)):
        color = d.colors[series]
        tick.set_color(color)
        for position, row in zip(x, out[series]["weekly"]):
            counts.text(position, 1 - i, str(row["n"]) if row else "—", ha="center", va="center",
                        color=color, fontsize=d.font * .75)
    counts.set_xlabel("Post-injection week")
    return {"series": out, "y_limits": [0, high], "gaps_interpolated": False, "overlaid": True}


def _rate_plot(ax, d, kind, series, *, offset=0, count_offset=6):
    records = d.rates(kind, series)
    x = np.arange(len(records)) + offset
    rates = np.asarray([r["rate"] if r else None for r in records], dtype=float)
    ax.plot(x, rates * 100, color=d.colors[series], marker="o", ms=3.5, lw=1.7, label=series)
    for position, record in zip(x, records):
        if record and record["n"]:
            y = record["rate"] * 100
            ax.annotate(_rate_label(record), (position, y), xytext=(0, count_offset), textcoords="offset points",
                        ha="center", va="bottom" if count_offset > 0 else "top", color=d.colors[series],
                        fontsize=d.font * .67, clip_on=False)
        elif record:
            ax.text(position, .055, "0/0", transform=ax.get_xaxis_transform(), ha="center", va="bottom",
                    color=d.colors[series], fontsize=d.font * .67)
    return records


def _same(container, d):
    axes = container.subplots(2, 2, sharex="col", sharey="row", squeeze=False,
                              gridspec_kw={"height_ratios": [1.1, 1]})
    result = {}
    ranks_all = []
    for i, series in enumerate(d.groups):
        top, bottom = axes[:, i]
        top.set_title(series, color=d.colors[series], loc="left", fontweight="bold")
        rates = _rate_plot(top, d, "same", series)
        summary = []
        for x, week in enumerate(d.weeks):
            records = [r for r in d.matches.get(d.same(series, week), {}).values() if _boolean(r["evaluated"]) is True]
            ranks = [dict(mouse=r["mouse"], rank=_number(r, "rank"), hit=_boolean(r["hit"]))
                     for r in sorted(records, key=lambda row: row["mouse"])]
            ranks_all.extend(r["rank"] for r in ranks if r["rank"] is not None)
            offsets = np.linspace(-.24, .24, len(ranks)) if len(ranks) > 1 else [0]
            for dx, row in zip(offsets, ranks):
                if row["rank"] is not None:
                    bottom.scatter(x + dx, row["rank"], s=12, marker="o" if row["hit"] else "x",
                                   color=d.colors[series], alpha=.8, linewidth=.8, zorder=2)
            summary.append(dict(week=week, ranks=ranks))
        result[series] = dict(weekly=rates, ranks=summary)
        _limits_y(top, -4, 110)
        top.set_yticks([0, 25, 50, 75, 100])
        _timeline(bottom, d.weeks)
    max_rank = max(ranks_all, default=1)
    for ax in axes[1, :]:
        _limits_y(ax, max(max_rank + .5, 2), .55)
        ax.set_yticks(sorted({1, *[x for x in (2, 5, 10, 15, 20) if x <= max_rank]}))
    axes[0, 0].set_ylabel("Unique hit rate (%)")
    axes[1, 0].set_ylabel("Saved true-ID rank")
    return {"series": result, "query_run": d.runs[0], "reference_run": d.runs[1], "cohort": "paired_runs"}


def _matrix_overlay(d, series, week):
    key = d.cross(series, week)
    pack = d.matrices.get(key)
    if pack is None:
        return None
    item, rows, cols, array = pack
    by_id = d.matches.get(key, {})
    col_pos = {mouse: x for x, mouse in enumerate(cols)}
    overlay = []
    for y, mouse in enumerate(rows):
        r = by_id.get(mouse)
        evaluated = r is not None and _boolean(r["evaluated"]) is True
        if r is None:
            raise ValueError(f"No saved match for matrix row: {series}/{week}/{mouse}")
        top = _ids(r["top_ids"])
        if set(top) - col_pos.keys():
            raise ValueError(f"Saved winners are absent from example columns: {series}/{week}/{mouse}")
        if evaluated and (not top or mouse not in col_pos):
            raise ValueError(f"Evaluated query lacks its truth or saved winner: {series}/{week}/{mouse}")
        overlay.append(dict(mouse=mouse, row=y, truth_column=col_pos.get(mouse), top_ids=top,
                            top_columns=[col_pos[winner] for winner in top], evaluated=evaluated,
                            hit=_boolean(r["hit"]) if r is not None else None,
                            margin=_number(r, "margin") if r is not None else None))
    return {"matrix_key": item["npz_key"], "row_ids": rows, "column_ids": cols, "markers": overlay}, array


def _matrices(container, d):
    # Manually equal slots ensure the same plotted dimensions regardless of ID labels or matrix shape.
    left_edges = (.16, .57) if len(d.examples) == 2 else (.34,)
    axes = [[container.add_axes([left, bottom, .36, .34]) for left in left_edges] for bottom in (.525, .12)]
    out = {}
    cm = mpl.colormaps[d.cmap].with_extremes(bad="#e7ebef")
    for i, series in enumerate(d.groups):
        out[series] = {}
        for j, week in enumerate(d.examples):
            ax = axes[i][j]
            ax.set_box_aspect(1)
            ax.set_title(f"{series}  {week} → {d.reference}", loc="left", color=d.colors[series],
                         fontweight="bold", fontsize=d.font * .8, pad=2)
            pack = _matrix_overlay(d, series, week)
            if not pack or not pack[1].size:
                ax.text(.5, .5, "No saved matrix", transform=ax.transAxes, ha="center", va="center", color="#536272")
                ax.set_axis_off()
                out[series][week] = None
                continue
            audit, arr = pack
            ax.imshow(np.ma.masked_invalid(arr), vmin=-1, vmax=1, cmap=cm, interpolation="nearest", aspect="auto")
            ax.set_box_aspect(1)
            for m in audit["markers"]:
                y, x = m["row"], m["truth_column"]
                if x is not None:
                    ax.add_patch(Rectangle((x - .39, y - .39), .78, .78, fill=False, lw=.9, ec=HIT_COLOR))
                top = m["top_columns"]
                if len(top) == 1:
                    ax.scatter(top, [y], marker="o", s=8, fc=INK, ec="white", linewidth=.3)
                elif top:
                    ax.scatter(top, [y] * len(top), marker="x", s=13, c=TIE_COLOR, linewidth=.95)
            ax.set_xticks(range(arr.shape[1]), audit["column_ids"], rotation=90)
            ax.set_yticks(range(arr.shape[0]), audit["row_ids"])
            ax.tick_params(axis="both", length=0, pad=1, labelsize=d.font * .61)
            out[series][week] = audit
    legend = [Line2D([], [], marker="s", color=HIT_COLOR, markerfacecolor="none", ls="None", label="True ID cell"),
              Line2D([], [], marker="o", color=INK, ls="None", label="Unique winner"),
              Line2D([], [], marker="x", color=TIE_COLOR, ls="None", label="Tied top")]
    container.legend(handles=legend, loc="upper center", bbox_to_anchor=(.53, .936), ncols=3,
                     fontsize=d.font * .62, frameon=False, handletextpad=.18, columnspacing=.7)
    container.text(.055, .49, "Follow-up query mouse", rotation=90, ha="center", va="center", fontsize=d.font * .75)
    container.text(.53, .066, f"Reference candidate mouse ({d.reference})", ha="center", fontsize=d.font * .75)
    cax = container.add_axes([.32, .039, .42, .012])
    bar = container.colorbar(mpl.cm.ScalarMappable(norm=mpl.colors.Normalize(-1, 1), cmap=cm), cax=cax,
                             orientation="horizontal", ticks=[-1, -.5, 0, .5, 1])
    bar.ax.tick_params(labelsize=d.font * .63, length=1.8, pad=1)
    bar.set_label("Pearson r", fontsize=d.font * .7, labelpad=0)
    return {"series": out, "weeks": list(d.examples), "reference_week": d.reference, "cohort": "fixed_reference",
            "clim": [-1, 1], "truth_marking": "mouse ID, not diagonal", "matrix_box_aspect": 1}


def _margins(container, d, *, stacked=False):
    shape = (2, 1) if stacked else (1, 2)
    axes = container.subplots(*shape, sharey=True, squeeze=False).ravel()
    out, spans = {}, []
    for ax, series in zip(axes, d.groups):
        audits = {}
        ax.set_title(series, color=d.colors[series], loc="left", fontweight="bold")
        ax.axhline(0, color="#75818c", linestyle="--", lw=.9, zorder=1)
        for x, week in enumerate(d.examples):
            pack = _matrix_overlay(d, series, week)
            saved = pack[0]["markers"] if pack else []
            plotted = [m for m in saved if m["evaluated"] and m["margin"] is not None]
            audits[week] = dict(n=len(plotted), points=plotted)
            offsets = np.linspace(-.23, .23, len(plotted)) if len(plotted) > 1 else [0]
            for dx, m in zip(offsets, plotted):
                tied = len(m["top_ids"]) > 1
                marker = "x" if tied else "o"
                color = TIE_COLOR if tied else d.colors[series]
                ax.scatter(x + dx, m["margin"], s=21, color=color, marker=marker,
                           alpha=.85, linewidth=.85, zorder=2)
                spans.append(m["margin"])
        out[series] = audits
        ax.set_xticks(range(len(d.examples)), [f"{w}\nn = {audits[w]['n']}" for w in d.examples])
        ax.set_xlim(-.48, len(d.examples) - .52)
        ax.set_xlabel("Post-injection example week")
    bound = max(.05, max(map(abs, spans), default=0) * 1.18)
    for ax in axes:
        _limits_y(ax, -bound, bound)
        if stacked:
            ax.set_ylabel("True r − highest other r")
    axes[0].set_ylabel("True r − highest other r")
    return {"series": out, "weeks": list(d.examples), "cohort": "fixed_reference", "y_limits": [-bound, bound]}


def _cross(container, d):
    axes = container.subplots(1, 2, sharey=True, squeeze=False)[0]
    out = {}
    for ax, series in zip(axes, d.groups):
        ax.set_title(series, color=d.colors[series], loc="left", fontweight="bold")
        out[series] = {"weekly": _rate_plot(ax, d, "cross", series)}
        _limits_y(ax, -4, 111)
        ax.set_yticks([0, 25, 50, 75, 100])
        _timeline(ax, d.follow)
    axes[0].set_ylabel("Unique hit rate (%)")
    return {"series": out, "cohort": "fixed_reference", "reference_week": d.reference, "chance_line": False}


_DRAW = dict(zip(PANELS, (_pattern, _same, _matrices, _margins, _cross)))


def _panel(container, letter, data, *, stacked_margin=False):
    container.suptitle(f"{letter}   {TITLES[letter]}", x=.016, ha="left", color=INK,
                       fontweight="bold", fontsize=data.font * 1.08)
    if letter == "D":
        return _margins(container, data, stacked=stacked_margin)
    return _DRAW[letter](container, data)


def _figure(size):
    figure = Figure(figsize=size, layout="constrained", facecolor="white")
    FigureCanvasAgg(figure)
    return figure


def _save(figure, destination, stem, options):
    for suffix in options["formats"]:
        figure.savefig(destination / f"{stem}.{suffix}", format=suffix, dpi=options["dpi"], facecolor="white")
    figure.clear()


def _caption(d, panels):
    examples = ", ".join(d.examples)
    descriptions = {
        "A": f"Thin traces are individual mice and thick traces are saved series means, overlaid on one scale relative to each mouse’s {d.reference} post-injection reference. A missing mouse-week breaks its trace; the two colored count rows give the number of available mice in each series.",
        "B": f"Only {d.runs[0]} → {d.runs[1]} is drawn. Labels are unique hits / evaluated queries. Below, dots are unique hits and crosses are other evaluated true-ID ranks; a tied top is not a unique hit.",
        "C": f"Example follow-ups ({examples}) against the {d.reference} fixed same-series reference candidate roster. Rows are follow-up query IDs; columns are reference candidate IDs. The outline is the same mouse ID, the dot a unique top, and crosses a tied top set. Missing correlation cells are gray. Axes have identical physical dimensions regardless of roster size and share Pearson r from −1 to 1.",
        "D": "The same example queries as C, restricted to evaluated mice with an available saved margin. Each point is true-match r minus the highest other-mouse r. A cross indicates a tied top set; the dashed zero line is a margin reference, not a significance threshold.",
        "E": f"Fixed-roster follow-up matching to {d.reference}. Week labels at points give unique hits / evaluated queries, not the full roster size. A missing rate breaks the trajectory. No chance line or significance test is shown.",
    }
    distance = []
    for series in d.groups:
        observed = [r for r in panels["A"]["series"][series]["weekly"] if r and r["estimate"] is not None]
        if observed:
            first, last = observed[0], observed[-1]
            distance.append(f"{series}: {first['estimate']:.3f} at {first['week']} and {last['estimate']:.3f} at {last['week']}")
    if distance:
        descriptions["A"] += " First and last available mean distances: " + "; ".join(distance) + "."
    for letter in "BE":
        groups = []
        for series in d.groups:
            rows = [r for r in panels[letter]["series"][series]["weekly"] if r is not None and r["n"]]
            if rows:
                dates = [rows[0], rows[-1]] if len(rows) > 1 else [rows[0]]
                groups.append(f"{series}: " + ", ".join(f"{r['week']} {_rate_label(r)}" for r in dates))
            else:
                groups.append(f"{series}: no evaluated queries")
        descriptions[letter] += " First and last available counts: " + "; ".join(groups) + "."
    lines = ["# NIID identity figure", "", f"{d.scope['dataset']} · {d.scope['branch']} · {d.scope['atlas']}; "
             f"reference {d.reference} is post-injection, not a pre-injection baseline.", ""]
    for letter in PANELS:
        lines += [f"**{letter}. {TITLES[letter]}.** {descriptions[letter]}", ""]
    return "\n".join(lines)


def _methods(d):
    return f"""# NIID identity figure methods

**Inputs.** Dataset `{d.scope['dataset']}`, branch `{d.scope['branch']}`, atlas `{d.scope['atlas']}`. Pearson correlation compares whole FC edge patterns, not edgewise group tests. The reference at `{d.reference}` is post-injection. All plots read numerical products and do not recompute correlation, ranking, tie status, or hits.

**Within-mouse change (A).** Compute `1 − Pearson r` between a mouse's follow-up and its own same-Run reference pattern within each Run, then average the two distances. The mean shown is the saved mean across available mice. Missing weeks break individual and mean lines.

**Same-week matching (B).** Display only `{d.runs[0]}` as query and `{d.runs[1]}` as reference, within each series and week among paired mice. Use saved ranks and unique top hits. Counts exclude unevaluable queries.

**Reference matching (C–E).** Identify a follow-up mouse within its own series against the fixed `{d.reference}` roster, using the already saved two-Run mean FC pattern for each visit (`mean_runs`). C uses query IDs for rows and candidate IDs for columns; equal IDs mark truth even off diagonal. D uses the same query IDs and displays the saved signed gap to the strongest impostor. E plots hits divided by evaluated queries, not configured mice or all candidates. Weekly-intersection sensitivity results are not drawn. Similarity ties use the saved tolerance (`{d.scope['tie_tolerance']}`); a tied top is not a unique hit even when it contains the true mouse. Counts and rates are descriptive: these comparisons are not pure time effects, significance tests, or estimates of heterogeneity.
"""


def render(numeric: Path, destination: Path, config: dict) -> dict:
    """Export a combined figure, five separate panels, and text; return figure audit metadata."""
    destination = Path(destination)
    data = _RenderData(Path(numeric), config)
    opts = data.options
    destination.mkdir(parents=True, exist_ok=True)
    settings = {"font.family": "DejaVu Sans", "font.size": data.font, "pdf.fonttype": 42,
                "svg.fonttype": "path", "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK,
                "axes.labelsize": data.font * .85, "xtick.labelsize": data.font * .73,
                "ytick.labelsize": data.font * .76}
    with mpl.rc_context(settings):
        figure = _figure(opts["figsize"])
        rows = figure.subfigures(4, 1, height_ratios=[1.05, 1.25, 1.82, .82], hspace=.03)
        left, right = rows[2].subfigures(1, 2, wspace=.03, width_ratios=[1, 1])
        slots = dict(zip(PANELS, (rows[0], rows[1], left, right, rows[3])))
        panels = {k: _panel(sub, k, data, stacked_margin=(k == "D")) for k, sub in slots.items()}
        _save(figure, destination, "main_figure", opts)
        min_h = {"A": 3.8, "B": 4.8, "C": 6.7, "D": 3.5, "E": 3.6}
        for letter in PANELS:
            w, h = opts["panel_size"]
            panel = _figure((max(w, 8.7), max(h, min_h[letter])))
            if letter == "C":
                panel.set_layout_engine("none")  # Matrix slots are explicitly positioned.
            _panel(panel, letter, data)
            _save(panel, destination, f"panel_{letter}", opts)
    (destination / "caption.md").write_text(_caption(data, panels), encoding="utf-8")
    (destination / "methods.md").write_text(_methods(data), encoding="utf-8")
    return {"panel_order": list(PANELS), "panels": panels,
            "main_layout": [["A"], ["B"], ["C", "D"], ["E"]],
            "dataset": data.scope["dataset"], "branch": data.scope["branch"], "atlas": data.scope["atlas"],
            "groups": list(data.groups), "timeline": list(data.weeks), "reference_week": data.reference,
            "example_weeks": list(data.examples), "colors": data.colors, "formats": list(opts["formats"]),
            "font": "DejaVu Sans", "files": [f"{stem}.{ext}" for stem in ["main_figure", *[f"panel_{p}" for p in PANELS]]
                                            for ext in opts["formats"]] + ["caption.md", "methods.md"]}
