"""Compute and render an independent identity report from saved series, or only rerender."""
import argparse
import json
from pathlib import Path

import numpy as np

from srcs.core.artifacts import artifact_path, publish, sha256, write_json
from srcs.core.identity import code_closure, digest
from srcs.core.staging import staging_directory
from srcs.utils.config import PROJECT_ROOT
from srcs.workflow.compare import comparison_mode, load_series
from srcs.workflow.products import verified_index

from .config import load_config

NAME = "niid_identity"
NUMERIC_SCHEMA = "niid_identity_numeric"
REPORT_SCHEMA = "niid_identity_report"
PANELS = "ABCDE"
NUMERIC_DIR = Path("compare/results") / NAME
REPORT_DIR = Path("compare/report") / NAME
DEFAULT_CONFIG = PROJECT_ROOT / "configs/niid_identity.yaml"
TABLES = {"pattern_change_mouse.csv", "pattern_change_week.csv", "matches.csv", "weekly_summary.csv",
          "roster_audit.csv", "matrices.npz", "matrix_index.json"}
NUMBER_FILES = TABLES | {"analysis_config.json", "numerical_identity.json"}


def _labels(values, name):
    if (not isinstance(values, list) or not values or any(not isinstance(x, str) or not x.strip() for x in values)
            or len(set(values)) != len(values)):
        raise ValueError(f"Missing or duplicate {name} labels in saved EdgeStore")


def _read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def load_inputs(sources, analysis):
    """Delegate hashes and acquisition-axis comparisons to Core; bind roles by saved identity."""
    roots = tuple(Path(s).resolve(strict=True) for s in sources)
    if len(roots) != 2 or len(set(roots)) != 2 or any(not p.is_dir() for p in roots):
        raise ValueError("Provide two distinct saved series directories, one Aseries and one Nseries")
    entries = [load_series(root, edge_only=True) for root in roots]
    if comparison_mode(*entries) != "independent":
        raise ValueError("Identity requires an independent Aseries/Nseries pair")
    stores, provenance = {}, {}
    atlas = analysis["atlas"]
    observed = set()
    for root, (scope, hashes, _, _, loaded) in zip(roots, entries):
        group = scope["series"]
        if group not in analysis["groups"] or group in stores:
            raise ValueError(f"Unexpected or duplicate saved series identity: {group!r}")
        if scope["dataset"] != analysis["dataset"] or scope["branch"] != analysis["branch"] or atlas not in loaded:
            raise ValueError(f"{group}: source does not match the requested dataset, branch and atlas")
        store = loaded[atlas]
        for labels, name in ((store.mice, "animal"), (store.weeks, "week"), (store.runs, "Run"), (store.roi_labels, "ROI")):
            _labels(labels, name)
        if observed.intersection(store.mice):
            raise ValueError("The independent A/N stores contain overlapping animal IDs")
        observed.update(store.mice)
        if (store.metadata.get("atlas") != atlas or len(store.roi_labels) != 14
                or not np.array_equal(store.edge_index, np.asarray(np.triu_indices(14, 1)))
                or store.F_z.shape[-1] != 91):
            raise ValueError(f"{group}: expected the canonical 14-ROI, 91-edge FourNetworks basis")
        if (analysis["runs"] != store.runs or analysis["weeks"] != [w for w in store.weeks if w in analysis["weeks"]]):
            raise ValueError(f"{group}: saved Run order or configured ordered weeks do not match")
        if (store.valid_record.dtype.kind != "b" or not np.isfinite(store.F_z[store.valid_record]).all()
                or not np.isfinite(store.F_r[store.valid_record]).all()):
            raise ValueError(f"{group}: invalid record mask or nonfinite edges in a marked-valid recording")
        edge = root / "results/edges" / f"{atlas}.npz"
        identity = root / "metadata/data_identity.json"
        sidecar = edge.with_suffix(".json")
        sidecar_hash = sha256(sidecar)
        if _read_json(sidecar).get("sha256") != hashes[str(edge)]:
            raise ValueError(f"{group}: edge sidecar changed after validation")
        provenance[group] = {"series_root": str(root), "files": {
            "identity": {"path": str(identity), "sha256": hashes["metadata/data_identity.json"]},
            "edge_store": {"path": str(edge), "sha256": hashes[str(edge)]},
            "edge_sidecar": {"path": str(sidecar), "sha256": sidecar_hash}}}
        stores[group] = store
    return {g: stores[g] for g in analysis["groups"]}, provenance


def _verify_sources(provenance):
    for group, record in provenance.items():
        for source in record["files"].values():
            if sha256(source["path"]) != source["sha256"]:
                raise ValueError(f"{group}: saved input changed while preparing identity products: {source['path']}")


def _destination(path, sources):
    requested = Path(path)
    destination = requested.resolve()
    if requested.is_symlink() or destination.exists():
        raise ValueError(f"Destination must not already exist: {requested}")
    for source in sources:
        source_path = Path(source).resolve()
        protected = [source_path, *(p for p in source_path.parents if (p / "batch_summary.json").is_file())]
        if source_path.parts[-3:] == NUMERIC_DIR.parts:
            protected.append(source_path.parents[2])
        if any(destination.is_relative_to(p) for p in protected):
            raise ValueError(f"Destination must be outside the source batch or bundle: {source_path}")
    return destination


def _index(directory, schema, required):
    index_path = directory / "index.json"
    index = _read_json(index_path)
    files = index.get("files")
    if (index.get("schema") != schema or index.get("name") != NAME or not isinstance(files, dict)
            or set(files) != required or any(not (directory / file).resolve().is_relative_to(directory)
                                              for file in files)):
        raise ValueError(f"Invalid identity product index: {index_path}")
    verified_index(index_path)
    return files


def verify_numeric(directory):
    directory = Path(directory).resolve(strict=True)
    files = _index(directory, NUMERIC_SCHEMA, NUMBER_FILES)
    receipt = _read_json(directory / "numerical_identity.json")
    identity = receipt["identity"]
    if (identity.get("schema") != NUMERIC_SCHEMA or receipt.get("numerical_hash") != digest(identity)
            or identity.get("analysis") != _read_json(directory / "analysis_config.json")
            or identity.get("products") != {file: files[file] for file in TABLES}):
        raise ValueError(f"Identity receipt does not match the verified analysis or tables: {directory}")
    return receipt


def _publish_numbers(directory, stores, analysis, provenance):
    from .numeric import compute

    directory.mkdir(parents=True)
    compute(stores, analysis, directory)
    _verify_sources(provenance)
    write_json(directory / "analysis_config.json", analysis)
    reference_store = stores[analysis["groups"][0]]
    identity = dict(schema=NUMERIC_SCHEMA, analysis=analysis, sources=provenance,
                    edge_basis={"roi_labels": list(reference_store.roi_labels),
                                "upper_triangle_indices": reference_store.edge_index.tolist()},
                    code=code_closure(PROJECT_ROOT, f"{__package__}.numeric"), numpy=np.__version__,
                    products={name: sha256(directory / name) for name in sorted(TABLES)})
    write_json(directory / "numerical_identity.json", {"identity": identity, "numerical_hash": digest(identity)})
    publish(directory / "index.json", NAME, NUMERIC_SCHEMA, [directory / name for name in sorted(NUMBER_FILES)])
    return verify_numeric(directory)


def _publish_report(directory, numbers, final_numbers, final_report, config, receipt):
    import matplotlib
    from . import render

    directory.mkdir(parents=True)
    details = render.render(numbers, directory, config)
    panels = details.pop("panels")
    if tuple(panels) != tuple(PANELS):
        raise ValueError(f"Renderer did not publish the expected panel sequence {PANELS}")
    identity = dict(schema=REPORT_SCHEMA, numerical_hash=receipt["numerical_hash"],
                    numerical_index_sha256=sha256(numbers / "index.json"), render=config["render"],
                    renderer_sha256=sha256(render.__file__), matplotlib=matplotlib.__version__, panels=panels,
                    render_details=details)
    write_json(directory / "manifest.json", {**identity, "render_hash": digest(identity),
               "numerical_index": artifact_path(final_numbers / "index.json", final_report)})
    expected = {"manifest.json", "caption.md", "methods.md"} | {
        f"{stem}.{ext}" for stem in ("main_figure", *(f"panel_{p}" for p in PANELS))
        for ext in config["render"]["formats"]}
    publish(directory / "index.json", NAME, REPORT_SCHEMA, [directory / name for name in sorted(expected)])
    _index(directory, REPORT_SCHEMA, expected)


def _close_batch(staged, destination):
    if destination.exists() or destination.is_symlink():
        raise ValueError(f"Destination appeared during execution: {destination}")
    staged.rename(destination)


def compute_saved(first, second, *, destination, config=DEFAULT_CONFIG):
    settings = load_config(config)
    target = _destination(destination, [first, second])
    stores, provenance = load_inputs([first, second], settings["analysis"])
    with staging_directory(target.parent, NAME) as staging:
        run = staging / "batch"
        numbers = run / NUMERIC_DIR
        receipt = _publish_numbers(numbers, stores, settings["analysis"], provenance)
        _publish_report(run / REPORT_DIR, numbers, target / NUMERIC_DIR, target / REPORT_DIR, settings, receipt)
        _close_batch(run, target)
    return target


def validate_batch(contexts):
    """Preflight the opt-in hook against the planned saved EdgeStore scopes."""
    settings = load_config(DEFAULT_CONFIG)
    analysis = settings["analysis"]
    scopes = [context.data_identity["scope"] for context in contexts]
    if len(scopes) != 2 or {scope["series"] for scope in scopes} != set(analysis["groups"]):
        raise ValueError("niid_identity requires one Aseries and one Nseries configuration")
    if any(scopes[0][key] != scopes[1][key] for key in ("partitions", "weeks", "runs")):
        raise ValueError("niid_identity requires identical configured partitions, weeks and Runs")
    if set(scopes[0]["mice"]) & set(scopes[1]["mice"]):
        raise ValueError("niid_identity requires disjoint A/N animal IDs")
    for scope in scopes:
        if (scope["dataset"] != analysis["dataset"] or scope["branch"] != analysis["branch"]
                or scope["runs"] != analysis["runs"]
                or analysis["atlas"] not in {p["name"] for p in scope["partitions"]}
                or analysis["weeks"] != [w for w in scope["weeks"] if w in analysis["weeks"]]):
            raise ValueError(f"{scope['series']}: niid_identity requires the configured dataset, branch, atlas, weeks and Runs")
    return settings


def run_batch(outputs, contexts, *, destination, prepared=None):
    """Run the standalone analysis on both fresh batch EdgeStores, without another batch run."""
    settings = validate_batch(contexts) if prepared is None else prepared
    compare = Path(destination).resolve()
    numeric, report = (compare.parent / rel for rel in (NUMERIC_DIR, REPORT_DIR))
    if any(path.exists() or path.is_symlink() for path in (numeric, report)):
        raise ValueError("niid_identity will not overwrite existing batch products")
    stores, provenance = load_inputs(outputs, settings["analysis"])
    with staging_directory(compare, NAME) as stage:
        numbers = stage / "numbers"
        receipt = _publish_numbers(numbers, stores, settings["analysis"], provenance)
        _publish_report(stage / "report", numbers, numeric, report, settings, receipt)
        for target in (numeric, report):
            target.parent.mkdir(parents=True, exist_ok=True)
        _close_batch(numbers, numeric)
        _close_batch(stage / "report", report)
    return [{"numeric": numeric, "path": report, "numerical_hash": receipt["numerical_hash"]}]


def render_saved(numeric, *, destination, config=DEFAULT_CONFIG):
    settings = load_config(config)
    source = Path(numeric).resolve(strict=True)
    target = _destination(destination, [source])
    receipt = verify_numeric(source)
    if settings["analysis"] != receipt["identity"]["analysis"]:
        raise ValueError("Analysis settings differ from the saved bundle; compute a new numerical bundle before rendering")
    with staging_directory(target.parent, NAME) as staging:
        run = staging / "batch"
        _publish_report(run / REPORT_DIR, source, source, target / REPORT_DIR, settings, receipt)
        if receipt != verify_numeric(source):
            raise ValueError("Numerical products changed while the report was being rendered")
        _close_batch(run, target)
    return target


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="operation", required=True)
    compute = sub.add_parser("compute", help="Read both saved series and publish numbers and figures")
    compute.add_argument("first", type=Path, help="First saved series root (A and N can be in either order)")
    compute.add_argument("second", type=Path, help="Second saved series root")
    render = sub.add_parser("render", help="Publish a new figure from a verified numerical bundle")
    render.add_argument("numeric", type=Path, help="Existing compare/results/niid_identity directory")
    for operation in (compute, render):
        operation.add_argument("--destination", type=Path, required=True, help="New output root, outside the input batch")
        operation.add_argument("--config", type=Path, default=DEFAULT_CONFIG, help="Standalone identity YAML")
    args = parser.parse_args(argv)
    try:
        target = (compute_saved(args.first, args.second, destination=args.destination, config=args.config)
                  if args.operation == "compute" else render_saved(args.numeric, destination=args.destination, config=args.config))
    except (OSError, ValueError, KeyError) as exc:
        parser.exit(2, f"NIID identity: {exc}\n")
    print(target)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
