"""Validate separate numerical and presentation settings for the NIID figures."""
from math import isfinite
from pathlib import Path

import yaml


class _UniqueLoader(yaml.SafeLoader):
    def construct_mapping(self, node, deep=False):
        result = {}
        for key_node, value_node in node.value:
            key = self.construct_object(key_node, deep=deep)
            if not isinstance(key, str) or key in result:
                raise ValueError(f"Invalid or duplicate paper YAML key: {key!r}")
            result[key] = self.construct_object(value_node, deep=deep)
        return result


def _keys(value, expected, label):
    if not isinstance(value, dict) or set(value) != set(expected):
        unknown = set(value) - set(expected) if isinstance(value, dict) else set()
        missing = set(expected) - set(value) if isinstance(value, dict) else set(expected)
        raise ValueError(f"{label}: unknown keys {sorted(unknown)}, missing keys {sorted(missing)}")


def _ids(values, label, *, optional=False):
    if (not isinstance(values, list) or (not values and not optional)
            or any(not isinstance(value, str) or not value or value.strip() != value for value in values)
            or len(values) != len(set(values))):
        raise ValueError(f"{label} requires a list of unique nonempty labels")
    return values


def _ordered_subset(values, allowed, label, *, optional=False):
    _ids(values, label, optional=optional)
    if values != [value for value in allowed if value in values]:
        raise ValueError(f"{label} must be an ordered subset of the configured weeks")


def _int(value, minimum, label):
    if type(value) is not int or value < minimum:
        raise ValueError(f"{label} requires an integer >= {minimum}")


def _fraction(value, label, *, allow_zero=False):
    if (type(value) not in (int, float) or not isfinite(value)
            or not (0 <= value < 1 if allow_zero else 0 < value < 1)):
        raise ValueError(f"{label} requires a finite fraction below 1 and {'at least' if allow_zero else 'above'} 0")


def validate_analysis(analysis):
    base = {"scope", "pca", "inference"}
    extensions = {"heterogeneity", "edges", "graph", "phenotype"}
    _keys(analysis, base | (analysis.keys() & extensions if isinstance(analysis, dict) else set()), "analysis")
    scope, pca, inference = (analysis[key] for key in ("scope", "pca", "inference"))
    _keys(scope, {"atlas", "branch", "groups", "runs", "weeks", "baseline_week", "fixed_weeks",
                  "late_window", "exploratory_window", "min_mice"}, "analysis.scope")
    _ids([scope["atlas"], scope["branch"]], "atlas and branch")
    if scope["branch"] not in {"GSR", "noGSR"}:
        raise ValueError("analysis.scope.branch must be GSR or noGSR")
    if scope["groups"] != ["Aseries", "Nseries"]:
        raise ValueError("analysis.scope.groups must be [Aseries, Nseries]; the contrast is N−A")
    if len(_ids(scope["runs"], "analysis.scope.runs")) != 2:
        raise ValueError("analysis.scope.runs requires two Run IDs")
    weeks = _ids(scope["weeks"], "analysis.scope.weeks")
    baseline = scope["baseline_week"]
    if baseline != "03w" or weeks[0] != baseline or len(weeks) < 2:
        raise ValueError("analysis.scope.weeks must begin with the 03w post-injection reference and include follow-up")
    for key in ("fixed_weeks", "late_window", "exploratory_window"):
        _ordered_subset(scope[key], weeks, f"analysis.scope.{key}", optional=key == "exploratory_window")
    if scope["fixed_weeks"][0] != baseline:
        raise ValueError("analysis.scope.fixed_weeks must include the reference")
    if any(baseline in scope[key] for key in ("late_window", "exploratory_window")):
        raise ValueError("Late and exploratory windows must follow the reference")
    _int(scope["min_mice"], 2, "analysis.scope.min_mice")

    _keys(pca, {"fit_weeks", "legacy_fit_weeks", "n_components", "method", "near_degenerate_threshold",
                "leave_one_out", "demeaned_edges"}, "analysis.pca")
    _ordered_subset(pca["fit_weeks"], weeks, "analysis.pca.fit_weeks")
    if pca["legacy_fit_weeks"] != "all":
        _ids(pca["legacy_fit_weeks"], "analysis.pca.legacy_fit_weeks")
    if type(pca["n_components"]) is not int or pca["n_components"] != 2:
        raise ValueError("analysis.pca.n_components must be 2 for the PC1/PC2 figure")
    if pca["method"] not in ("mouse_week_common", "balanced_mouse_week"):
        raise ValueError("Unknown analysis.pca.method")
    for key in ("leave_one_out", "demeaned_edges"):
        if type(pca[key]) is not bool:
            raise ValueError(f"analysis.pca.{key} requires a boolean")
    _fraction(pca["near_degenerate_threshold"], "analysis.pca.near_degenerate_threshold", allow_zero=True)

    _keys(inference, {"seed", "repeats", "level", "min_valid"}, "analysis.inference")
    _int(inference["seed"], 0, "analysis.inference.seed")
    _int(inference["repeats"], 1, "analysis.inference.repeats")
    _int(inference["min_valid"], 1, "analysis.inference.min_valid")
    _fraction(inference["level"], "analysis.inference.level")
    if inference["min_valid"] > inference["repeats"]:
        raise ValueError("analysis.inference.min_valid cannot exceed repeats")

    if "heterogeneity" in analysis:
        d = analysis["heterogeneity"]
        _keys(d, {"enabled", "min_jackknife_mice", "weighting"}, "analysis.heterogeneity")
        if type(d["enabled"]) is not bool or d["weighting"] != "identity":
            raise ValueError("analysis.heterogeneity requires boolean enabled and identity weighting")
        _int(d["min_jackknife_mice"], 4, "analysis.heterogeneity.min_jackknife_mice")
    if "edges" in analysis:
        f = analysis["edges"]
        _keys(f, {"enabled", "test", "direction_tolerance"}, "analysis.edges")
        if type(f["enabled"]) is not bool or f["test"] != "none":
            raise ValueError("analysis.edges requires boolean enabled and test: none (exploratory estimates only)")
        tolerance = f["direction_tolerance"]
        if type(tolerance) not in (int, float) or not isfinite(tolerance) or tolerance < 0:
            raise ValueError("analysis.edges.direction_tolerance requires a finite nonnegative number")


    if "graph" in analysis:
        graph = analysis["graph"]
        if isinstance(graph, dict) and {"min_abs_effect", "edge_space"} & graph.keys():
            raise ValueError("Legacy G configuration: remove analysis.graph.min_abs_effect and edge_space; "
                             "copy the NBS analysis.graph block from configs/niid_figure.yaml and recompute from mouse data")
        if isinstance(graph, dict) and "exchangeability" in graph:
            raise ValueError("analysis.graph.exchangeability has been removed; delete the entire block")
        _keys(graph, {"enabled", "mask", "coordinates", "outline", "frame", "version", "cohort", "t0",
                      "permutations", "seed", "alpha"}, "analysis.graph (NBS)")
        if type(graph["enabled"]) is not bool:
            raise ValueError("analysis.graph.enabled requires a boolean")
        for key in ("mask", "coordinates", "outline", "frame", "version"):
            _optional_text(graph[key], f"analysis.graph.{key}")
        if graph["cohort"] not in ("available_paired", "fixed_window"):
            raise ValueError("analysis.graph.cohort requires available_paired or fixed_window")
        if graph["t0"] is not None:
            _quantity(graph["t0"], "analysis.graph.t0", positive=True)
        _int(graph["permutations"], 1, "analysis.graph.permutations")
        _int(graph["seed"], 0, "analysis.graph.seed")
        _fraction(graph["alpha"], "analysis.graph.alpha")
        if graph["enabled"] and graph["t0"] is not None and (
                scope["atlas"] != "FourNetworks" or scope["late_window"] != ["11w", "12w", "13w"]):
            raise ValueError("G NBS requires FourNetworks with the 11w–13w late window and 03w reference")

    if "phenotype" in analysis:
        h = analysis["phenotype"]
        _keys(h, {"enabled", "input", "format", "source", "version", "independent_confirmed", "kind", "series",
                  "week", "tolerance_weeks", "cohort", "feature", "columns", "units", "direction", "covariates",
                  "min_mice"}, "analysis.phenotype")
        for key in ("enabled", "independent_confirmed"):
            if type(h[key]) is not bool:
                raise ValueError(f"analysis.phenotype.{key} requires a boolean")
        for key in ("input", "source", "version", "week", "units"):
            _optional_text(h[key], f"analysis.phenotype.{key}")
            if h["enabled"] and key != "input" and h[key] is None:
                raise ValueError(f"analysis.phenotype.{key} is required when H is enabled")
        if (h["format"] != "csv" or h["kind"] != "endpoint" or h["series"] != "Nseries"
                or h["feature"] != "late_pc1_change" or h["cohort"] not in ("available_paired", "fixed_window")
                or h["direction"] not in ("higher_worse", "higher_better", "unsigned")):
            raise ValueError("analysis.phenotype requires supported endpoint CSV, Nseries, feature, cohort and direction")
        _quantity(h["tolerance_weeks"], "analysis.phenotype.tolerance_weeks")
        _int(h["min_mice"], 5, "analysis.phenotype.min_mice")
        _keys(h["columns"], {"series", "mouse", "week", "value", "unit"}, "analysis.phenotype.columns")
        covars = h["covariates"]
        if not isinstance(covars, dict) or not covars.keys() <= {"age", "batch"}:
            raise ValueError("analysis.phenotype.covariates may map only age and batch")
        _ids([*h["columns"].values(), *covars.values()], "phenotype column mapping")


def _optional_text(value, label):
    if value is not None:
        _ids([value], label)


def _quantity(value, label, *, positive=False):
    if (type(value) not in (int, float) or not isfinite(value) or value < 0 or (positive and not value)):
        raise ValueError(f"{label} requires a finite {'positive' if positive else 'nonnegative'} number")


def load_paper(path):
    from .render import validate_render

    path = Path(path)
    try:
        paper = yaml.load(path.read_text(encoding="utf-8-sig"), Loader=_UniqueLoader)
        _keys(paper, {"analysis", "render"}, "paper")
        validate_analysis(paper["analysis"])
        effective = validate_render(paper["render"], paper["analysis"])
        if effective is not None:
            paper["render"] = effective
        graph = paper["analysis"].get("graph", {})
        if graph.get("enabled") and "G" in paper["render"]["panels"] and graph["cohort"] != paper["render"]["cohort"]:
            raise ValueError("G NBS cohort must match render.cohort to share F's demeaned scale")
    except (yaml.YAMLError, ValueError) as exc:
        raise ValueError(f"Invalid paper config {path}: {exc}") from exc
    return paper
