"""Refit on K562, score GRCh38 candidates, and audit independent evaluation."""

from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from .features import KEYS, canonical_cell, checked_scale, raw_chunks, select_rows, transform
from .io import atomic_path, open_text, read_json, write_json
from .matching import BENCHMARK_COLUMNS, MATCH_COLUMNS, read_table
from .model import evaluate_labels, fit_model, load_model, save_model, score_pairs


JOIN_KEYS = ["matched_enhancer_id", "matched_gene_id"]


def _matched_table(path, split):
    rows, _ = read_table(path, BENCHMARK_COLUMNS | set(MATCH_COLUMNS))
    if not rows or {row["split"] for row in rows} != {split}:
        raise ValueError(f"Expected only {split} benchmark observations in {path}")
    if len({row["benchmark_id"] for row in rows}) != len(rows):
        raise ValueError("Duplicate benchmark ID")
    frame = pd.DataFrame(rows)
    frame["label"] = frame["label"].astype(int)
    if not frame["label"].isin([0, 1]).all():
        raise ValueError("Experimental labels must be 0 or 1")
    frame["cell_type"] = frame["cell_type"].map(canonical_cell)
    return frame


def _keys(frame, columns=JOIN_KEYS):
    return list(frame[columns].itertuples(index=False, name=None))


def _write_table(path, frame):
    with atomic_path(path) as temporary:
        with open_text(temporary, "wt") as handle:
            frame.to_csv(handle, sep="\t", index=False, lineterminator="\n")


def _metadata(path):
    record = read_json(Path(str(path) + ".json"))
    if record.get("assembly") != "GRCh38" or not record.get("geometry_id"):
        raise ValueError(f"Missing GRCh38 input provenance for {path}")
    return record


def _validate_features(path, scaler):
    reference = _metadata(path)
    if (
        reference["geometry_id"] != scaler.get("geometry_id")
        or reference["cell_type"] != scaler["cell_type"]
        or reference["candidate_pairs"] != scaler["observations"]
        or reference["eqtl_input_kind"] != scaler["eqtl_input_kind"]
    ):
        raise ValueError(f"Raw features and scaling reference differ: {path}")


def fit_training(train_matches, raw_features, scale, model_type, out_dir):
    benchmark = _matched_table(train_matches, "train")
    if set(benchmark["cell_type"]) != {"K562"}:
        raise ValueError("Training table must contain only K562 observations")
    scaler = checked_scale(scale, "K562")
    _validate_features(raw_features, scaler)
    mapping = _metadata(train_matches)
    if mapping["geometry_id"] != scaler["geometry_id"]:
        raise ValueError("Training matches and features come from different candidate geometries")
    mapped = benchmark.loc[benchmark["match_status"].eq("matched")].copy()
    if mapped.empty:
        raise ValueError("No K562 training rows mapped to any candidate")
    inconsistent = mapped.groupby(JOIN_KEYS)["label"].transform("nunique").gt(1)
    usable = mapped.loc[~inconsistent].copy()
    unique = usable.drop_duplicates(JOIN_KEYS).sort_values(JOIN_KEYS)
    if unique.empty:
        raise ValueError("No unambiguously labeled K562 candidate remained for fitting")
    features = select_rows(raw_features, _keys(unique), scaler, model_type)
    training = unique.merge(
        features.drop(columns="cell_type"), left_on=JOIN_KEYS, right_on=KEYS,
        validate="one_to_one", sort=False,
    )
    model = fit_model(training, model_type=model_type)
    statuses = benchmark["match_status"].copy()
    statuses.loc[mapped.index] = "duplicate_candidate"
    statuses.loc[mapped.index[inconsistent]] = "conflicting_candidate_labels"
    statuses.loc[unique.index] = "used_for_fit"
    benchmark["fit_status"] = statuses
    report = {
        "assembly": "GRCh38", "model": model_type, "training_cell": "K562",
        "geometry_id": mapping["geometry_id"], "min_overlap": mapping["min_overlap"],
        "eqtl_input_kind": scaler.get("eqtl_input_kind"),
        "experimental_rows": len(benchmark),
        "used_rows": len(training), "used_positives": int(training["label"].sum()),
        "fit_status_counts": dict(Counter(statuses)),
        "features": list(model.features),
    }
    out_dir = Path(out_dir)
    if out_dir.exists():
        raise ValueError(f"Model output directory already exists: {out_dir}")
    out_dir.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".peacock-fit-", dir=out_dir.parent) as staging:
        output = Path(staging) / "fit"
        output.mkdir()
        save_model(model, output / "model.pkl")
        _write_table(output / "training_keys.tsv", training[KEYS])
        _write_table(output / "training_audit.tsv.gz", benchmark)
        write_json(output / "fit.json", report)
        output.rename(out_dir)
    return report


def _load_fit(fit_dir):
    fit_dir = Path(fit_dir)
    report = read_json(fit_dir / "fit.json")
    model = load_model(fit_dir / "model.pkl")
    if report.get("assembly") != "GRCh38" or report.get("model") != model.model_type:
        raise ValueError("Fitted model and model metadata disagree")
    return model, report


def _scale_for_model(path, cell, fit):
    scaler = checked_scale(path, cell)
    if scaler.get("eqtl_input_kind") != fit.get("eqtl_input_kind"):
        raise ValueError("Use the same GTEx data kind (all-pairs or significant-only) in fit and prediction")
    if scaler.get("geometry_id") != fit.get("geometry_id"):
        raise ValueError("Scoring features and fitted model use different candidate geometries")
    return scaler


def evaluate_heldout(heldout_matches, fit_dir, cell_inputs, out_dir, *, threshold=None):
    """Score experimental rows once and exclude candidate IDs used by the fitted model."""
    frame = _matched_table(heldout_matches, "heldout")
    model, fit = _load_fit(fit_dir)
    mapping = _metadata(heldout_matches)
    if mapping["geometry_id"] != fit["geometry_id"] or mapping["min_overlap"] != fit["min_overlap"]:
        raise ValueError("Use the same candidate geometry and overlap rule in fitting and evaluation")
    trained, _ = read_table(Path(fit_dir) / "training_keys.tsv", set(KEYS))
    training_keys = {(row["enhancer_id"], row["gene_id"]) for row in trained}
    supplied = {}
    for cell, features, scale in cell_inputs:
        cell = canonical_cell(cell)
        if cell in supplied:
            raise ValueError(f"Duplicate evaluation features for {cell}")
        supplied[cell] = (features, scale)
    panel_cells = set(frame["cell_type"])
    if not supplied or set(supplied) - panel_cells:
        raise ValueError(f"Evaluation cell inputs must come from {sorted(panel_cells)}")
    frame["score"] = np.nan
    frame["evaluation_status"] = "cell_inputs_unavailable"
    covered_cell = frame["cell_type"].isin(supplied)
    frame.loc[covered_cell, "evaluation_status"] = frame.loc[covered_cell, "match_status"]
    contaminated = covered_cell & pd.Series([key in training_keys for key in _keys(frame)], index=frame.index)
    frame.loc[contaminated, "evaluation_status"] = "training_candidate_overlap"
    metrics_by_cell = {}
    for cell, (raw_file, scale) in supplied.items():
        scaler = _scale_for_model(scale, cell, fit)
        _validate_features(raw_file, scaler)
        cell_rows = frame["cell_type"].eq(cell)
        valid_rows = cell_rows & frame["evaluation_status"].eq("matched")
        if valid_rows.any():
            mapped = frame.loc[valid_rows]
            ids = _keys(mapped.drop_duplicates(JOIN_KEYS))
            features = select_rows(raw_file, ids, scaler, model.model_type)
            scores = dict(zip(_keys(features, KEYS), score_pairs(model, features)))
            frame.loc[valid_rows, "score"] = [scores[key] for key in _keys(mapped)]
            frame.loc[valid_rows, "evaluation_status"] = "scored"
        eligible = frame.loc[cell_rows & ~contaminated]
        metrics_by_cell[cell] = evaluate_labels(eligible["label"], eligible["score"], threshold=threshold)
    eligible = frame.loc[covered_cell & ~contaminated]
    if eligible.empty or not eligible["score"].notna().any():
        raise ValueError("No independent held-out benchmark rows could be scored")
    report = {
        "assembly": "GRCh38", "model": model.model_type,
        "source_split": "heldout", "input_benchmark_rows": len(frame),
        "excluded_training_candidate_overlaps": int(contaminated.sum()),
        "cells_without_inputs": sorted(panel_cells - supplied.keys()),
        "evaluation_status_counts": dict(Counter(frame["evaluation_status"])),
        "all_supplied_cells": evaluate_labels(eligible["label"], eligible["score"], threshold=threshold),
        "by_cell": metrics_by_cell,
    }
    out_dir = Path(out_dir)
    if out_dir.exists():
        raise ValueError(f"Evaluation output directory already exists: {out_dir}")
    out_dir.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".peacock-eval-", dir=out_dir.parent) as staging:
        output = Path(staging) / "evaluation"
        output.mkdir()
        _write_table(output / "heldout_scored.tsv.gz", frame)
        write_json(output / "metrics.json", report)
        output.rename(out_dir)
    return report


def score_universe(raw_file, scale, fit_dir, output):
    model, fit = _load_fit(fit_dir)
    cell = read_json(scale)["cell_type"]
    scaler = _scale_for_model(scale, cell, fit)
    _validate_features(raw_file, scaler)
    output = Path(output)
    count = 0
    with atomic_path(output) as temporary:
        with open_text(temporary, "wt") as handle, raw_chunks(raw_file) as chunks:
            for raw in chunks:
                scored = transform(raw, scaler, model.model_type)
                result = raw[[key for key in (
                    "enhancer_id", "gene_id", "chrom", "start", "end", "gene_symbol", "tss", "cell_type"
                ) if key in raw.columns]].copy()
                result["score"] = score_pairs(model, scored)
                result.to_csv(handle, sep="\t", header=count == 0, index=False, lineterminator="\n")
                count += len(raw)
        if count != scaler["observations"]:
            raise ValueError(f"Scaling reference had {scaler['observations']} rows but scored {count}")
    return {"cell_type": cell, "rows": count, "model": model.model_type}
