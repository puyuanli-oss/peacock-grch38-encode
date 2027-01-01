"""Cell-specific scaling and the original PEACOCK feature interactions."""

import re

import numpy as np
import pandas as pd

from .io import read_json, write_json


KEYS = ["enhancer_id", "gene_id"]
BINARY = ["intronic_target", "H3K27ac_enhancer", "H3K4me3", "nearest"]
CONTINUOUS = {
    "H3K4me1": "H3K4me1Z",
    "eQTL_Zscore": "eQTL_Zscore_Z",
    "coeff_abs": "coeff_abs_Z",
    "H3K27ac_promoter": "H3K27ac_promoterZ",
    "p300": "p300Z",
}
INTERACTIONS = {
    "H3K27ac_H3K4me1Z": ("H3K27ac_enhancerZ", "H3K4me1Z"),
    "H3K27ac_H3K4me3Z": ("H3K27ac_enhancerZ", "H3K4me3Z"),
    "H3K27ac_promoterH3K27acZ": ("H3K27ac_promoterZ", "H3K27ac_enhancerZ"),
    "H3K4me1_H3K4me3Z": ("H3K4me1Z", "H3K4me3Z"),
    "H3K4me1_promoterH3K27acZ": ("H3K4me1Z", "H3K27ac_promoterZ"),
    "eQTL_eQTL_coeff_absZ": ("eQTL_Zscore_Z", "coeff_abs_Z"),
    "H3K27ac_H3K4me1_H3K4me3Z": ("H3K27ac_enhancerZ", "H3K4me1Z", "H3K4me3Z"),
    "H3K27ac_promoterH3K27ac_H3K4me1Z": ("H3K27ac_promoterZ", "H3K27ac_enhancerZ", "H3K4me1Z"),
}


def canonical_cell(value):
    cell = re.sub(r"[^A-Za-z0-9]", "", str(value)).upper()
    if not cell:
        raise ValueError(f"Invalid cell type {value!r}")
    return cell


def raw_chunks(path):
    return pd.read_csv(
        path, sep="\t", dtype={key: str for key in KEYS}, chunksize=100_000,
        keep_default_na=False, na_values={"p300": [""]},
    )


def check_raw(frame, cell_type, columns):
    absent = set(KEYS + ["cell_type"] + BINARY + list(columns)) - set(frame.columns)
    if absent:
        raise ValueError(f"Missing raw feature fields: {sorted(absent)}")
    if frame.empty or frame[KEYS + ["cell_type"]].isna().any().any():
        raise ValueError("Raw feature keys and cell type must be present")
    if {canonical_cell(value) for value in frame["cell_type"].unique()} != {cell_type}:
        raise ValueError(f"Raw features must describe the requested cell {cell_type}")
    if not np.isin(frame[BINARY].to_numpy(), [0, 1]).all():
        raise ValueError("Binary PEACOCK predictors must contain only 0 and 1")
    numeric = frame[list(columns)].to_numpy(dtype=float)
    if not np.isfinite(numeric).all() or (numeric < 0).any():
        raise ValueError("Assayed continuous features must be finite and nonnegative")
    return numeric


def compute_scale(raw_features, cell_type, output, *, eqtl_mode, geometry_id, expected_rows):
    cell = canonical_cell(cell_type)
    count = 0
    means = None
    sums = None
    columns = None
    with raw_chunks(raw_features) as chunks:
        for frame in chunks:
            present_p300 = "p300" in frame and frame["p300"].notna().any()
            quantified = tuple(key for key in CONTINUOUS if key != "p300" or present_p300)
            if columns is None:
                columns = quantified
                means = np.zeros(len(columns))
                sums = np.zeros(len(columns))
            if quantified != columns:
                raise ValueError("p300 must be assayed throughout the cell dataset, or absent throughout")
            values = check_raw(frame, cell, columns)
            batch_count = len(values)
            new_count = count + batch_count
            batch_mean = values.mean(axis=0)
            delta = batch_mean - means
            sums += ((values - batch_mean) ** 2).sum(axis=0) + delta**2 * count * batch_count / new_count
            means += delta * batch_count / new_count
            count = new_count
    if count < 2:
        raise ValueError("At least two candidate pairs are needed for cell-specific scaling")
    if count != expected_rows:
        raise ValueError(f"Expected {expected_rows} candidates for scaling, found {count}")
    deviations = np.sqrt(sums / (count - 1))
    scaler = {
        "assembly": "GRCh38", "cell_type": cell, "observations": count,
        "eqtl_input_kind": eqtl_mode, "geometry_id": geometry_id,
        "scaling": {
            key: {"mean": float(mean), "sd": float(deviation)}
            for key, mean, deviation in zip(columns, means, deviations)
        },
    }
    write_json(output, scaler)
    return scaler


def checked_scale(path, cell):
    values = read_json(path)
    if values.get("assembly") != "GRCh38" or values.get("cell_type") != canonical_cell(cell):
        raise ValueError(f"Scaling file {path} is for a different build or cell")
    required = CONTINUOUS.keys() - {"p300"}
    if not required <= values["scaling"].keys() <= CONTINUOUS.keys():
        raise ValueError(f"Unexpected scaling fields in {path}")
    return values


def transform(frame, scaler, model_type):
    continuous = dict(scaler["scaling"])
    if model_type == "knn" and "p300" not in continuous:
        raise ValueError("The weighted kNN requires assayed p300; use the fitted ANOVA model")
    if model_type == "anova":
        continuous.pop("p300", None)
    check_raw(frame, scaler["cell_type"], continuous)
    output = frame[KEYS + ["cell_type"]].copy()
    for column in BINARY:
        name = column + "Z" if column in {"H3K27ac_enhancer", "H3K4me3"} else column
        output[name] = frame[column].astype(float)
    for column, stats in continuous.items():
        mean, sd = float(stats["mean"]), float(stats["sd"])
        if not np.isfinite([mean, sd]).all() or sd < 0:
            raise ValueError(f"Invalid scaling statistics for {column}")
        output[CONTINUOUS[column]] = (frame[column].astype(float) - mean) / (sd or 1.0)
    for column, terms in INTERACTIONS.items():
        output[column] = output[list(terms)].prod(axis=1)
    return output


def select_rows(raw_file, candidate_keys, scaler, model_type):
    keys = pd.MultiIndex.from_tuples(candidate_keys, names=KEYS)
    expected = len(keys)
    selected = []
    with raw_chunks(raw_file) as chunks:
        for chunk in chunks:
            keep = pd.MultiIndex.from_frame(chunk[KEYS]).isin(keys)
            if keep.any():
                selected.append(transform(chunk.loc[keep], scaler, model_type))
    if not selected:
        raise ValueError(f"No matched candidate rows in feature table {raw_file}")
    frame = pd.concat(selected, ignore_index=True)
    if len(frame) != expected or frame.duplicated(KEYS).any():
        raise ValueError(f"Expected {expected} unique matched rows in {raw_file}, found {len(frame)}")
    return frame
