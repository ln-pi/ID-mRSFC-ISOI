"""Validate the saved-edge analysis and independent render settings."""
from math import isfinite
from pathlib import Path
import re

import yaml


class _UniqueLoader(yaml.SafeLoader):
    def construct_mapping(self, node, deep=False):
        result = {}
        for k, v in node.value:
            key = self.construct_object(k, deep=deep)
            if not isinstance(key, str) or key in result:
                raise ValueError(f"Duplicate or non-string configuration key: {key!r}")
            result[key] = self.construct_object(v, deep=deep)
        return result


def _fields(value, expected, label):
    if not isinstance(value, dict) or value.keys() != expected:
        keys = value.keys() if isinstance(value, dict) else set()
        raise ValueError(f"{label}: missing {sorted(expected - keys)}, unknown {sorted(keys - expected)}")


def _strings(value, label):
    if (not isinstance(value, list) or not value or not all(isinstance(x, str) for x in value)
            or len(value) != len(set(value))):
        raise ValueError(f"{label} requires a nonempty list of unique labels")
    return value


def _real(x):
    return type(x) in (float, int) and isfinite(x)


def validate_config(config):
    from matplotlib import colormaps
    from matplotlib.colors import is_color_like

    _fields(config, {"analysis", "render"}, "identity config")
    analysis, render = config["analysis"], config["render"]
    _fields(analysis, {"dataset", "branch", "atlas", "groups", "weeks", "reference_week", "runs",
                       "tie_tolerance", "primary_candidates"}, "analysis")
    locked = {"dataset": "SeedFC", "branch": "noGSR", "atlas": "FourNetworks", "groups": ["Aseries", "Nseries"],
              "runs": ["Run01", "Run02"], "reference_week": "03w", "primary_candidates": "fixed_reference"}
    for key, value in locked.items():
        if analysis[key] != value:
            raise ValueError(f"analysis.{key} requires {value!r} in this protocol")
    weeks = _strings(analysis["weeks"], "analysis.weeks")
    if (len(weeks) < 2 or weeks[0] != analysis["reference_week"] or weeks != sorted(weeks)
            or not all(re.fullmatch(r"[0-9]{2}w", w) for w in weeks)):
        raise ValueError("analysis.weeks must start at post-injection 03w and include ordered follow-up weeks")
    tolerance = analysis["tie_tolerance"]
    if not _real(tolerance) or not 0 <= tolerance < 1:
        raise ValueError("analysis.tie_tolerance requires a finite number in [0, 1)")

    _fields(render, {"example_weeks", "colors", "figsize", "panel_size", "formats", "dpi", "font_size", "cmap"}, "render")
    examples = _strings(render["example_weeks"], "render.example_weeks")
    if len(examples) > 2 or any(w not in weeks[1:] for w in examples):
        raise ValueError("render.example_weeks requires one or two saved follow-up weeks")
    colors = render["colors"]
    _fields(colors, set(analysis["groups"]), "render.colors")
    if not all(isinstance(c, str) and is_color_like(c) for c in colors.values()):
        raise ValueError("render.colors requires valid Matplotlib color strings")
    for name in ("figsize", "panel_size"):
        size = render[name]
        if not isinstance(size, list) or len(size) != 2 or not all(_real(v) and v > 0 for v in size):
            raise ValueError(f"render.{name} requires a finite positive [width, height]")
    if not set(_strings(render["formats"], "render.formats")) <= {"png", "pdf", "svg"}:
        raise ValueError("render.formats supports png, pdf, svg")
    if type(render["dpi"]) is not int or render["dpi"] <= 0:
        raise ValueError("render.dpi must be a positive integer")
    if not _real(render["font_size"]) or render["font_size"] <= 0:
        raise ValueError("render.font_size must be finite and positive")
    if not isinstance(render["cmap"], str) or render["cmap"] not in colormaps:
        raise ValueError("render.cmap must name a registered Matplotlib colormap")
    return config


def load_config(path):
    path = Path(path)
    try:
        return validate_config(yaml.load(path.read_text(encoding="utf-8-sig"), Loader=_UniqueLoader))
    except (yaml.YAMLError, ValueError) as exc:
        raise ValueError(f"Invalid identity configuration {path}: {exc}") from exc
