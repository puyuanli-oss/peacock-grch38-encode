"""Fit and score the PEACOCK classifiers on the new K562 training panel.

The inputs are the cell-standardized features prepared by the feature pipeline.
This is a new fit, with no weights or labels from PEACOCK's 2022 RData archive.
The model specification comes from the archived R learners. SciPy neighbor tie
handling and scikit-learn's libsvm probability fit are implementation choices,
so this implementation does not promise exact agreement with R probabilities.
"""

from dataclasses import dataclass
from pathlib import Path
import os
import pickle
from tempfile import NamedTemporaryFile

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist
from sklearn.metrics import average_precision_score, auc, precision_recall_curve, roc_auc_score
from sklearn.svm import SVC


MODEL_FEATURES = (
    "intronic_target",
    "H3K4me1Z",
    "eQTL_Zscore_Z",
    "coeff_abs_Z",
    "H3K27ac_promoterZ",
    "p300Z",
    "H3K27ac_enhancerZ",
    "H3K4me3Z",
    "nearest",
    "H3K27ac_H3K4me1Z",
    "H3K27ac_H3K4me3Z",
    "H3K27ac_promoterH3K27acZ",
    "H3K4me1_H3K4me3Z",
    "H3K4me1_promoterH3K27acZ",
    "eQTL_eQTL_coeff_absZ",
    "H3K27ac_H3K4me1_H3K4me3Z",
    "H3K27ac_promoterH3K27ac_H3K4me1Z",
)
ALTERNATE_FEATURES = tuple(name for name in MODEL_FEATURES if name != "p300Z")
FEATURES_BY_MODEL = {"knn": MODEL_FEATURES, "anova": ALTERNATE_FEATURES}
NEIGHBORS = 7


@dataclass
class PEACOCKModel:
    model_type: str
    center: np.ndarray
    scale: np.ndarray
    active: np.ndarray
    training_rows: int
    training_positives: int
    estimator: cKDTree | SVC
    labels: np.ndarray | None = None
    support_vectors: np.ndarray | None = None

    @property
    def features(self):
        return FEATURES_BY_MODEL[self.model_type]


def _matrix(frame, names):
    missing = [name for name in names if name not in frame.columns]
    if missing:
        raise ValueError(f"Model input is missing required columns {missing}")
    if frame.columns.has_duplicates:
        raise ValueError("Model input has duplicate column names")
    values = frame.loc[:, list(names)].to_numpy(dtype=np.float64)
    if not np.isfinite(values).all():
        raise ValueError("Model inputs must contain only finite numeric feature values")
    return values


def _binary_labels(labels):
    values = np.asarray(labels, dtype=np.float64)
    if values.ndim != 1 or not np.isin(values, [0, 1]).all():
        raise ValueError("Experimental labels must be a one-dimensional vector of 0 or 1")
    return values.astype(np.uint8)


def _optimal_rank_weights(neighbor_count, dimension):
    """Samworth's optimal rank weights, as used by R kknn's optimal kernel."""
    ranks = np.arange(neighbor_count + 1, dtype=np.float64)
    exponent = 2.0 / dimension
    weights = 1 + dimension / 2 - dimension * np.diff(ranks ** (1 + exponent)) / (
        2 * neighbor_count**exponent
    )
    return weights / weights.sum()


def _anova_kernel(left, right):
    """kernlab's ANOVA RBF with sigma=1 and degree=1, evaluated in blocks."""
    answer = np.zeros((len(left), len(right)), dtype=np.float64)
    for start in range(0, len(left), 128):
        stop = min(start + 128, len(left))
        block = answer[start:stop]
        scratch = np.empty_like(block)
        for feature in range(left.shape[1]):
            np.subtract(left[start:stop, feature, None], right[None, :, feature], out=scratch)
            np.square(scratch, out=scratch)
            np.negative(scratch, out=scratch)
            np.exp(scratch, out=scratch)
            np.add(block, scratch, out=block)
    return answer


def fit_model(
    training: pd.DataFrame,
    *,
    model_type: str,
    label_col: str = "label",
    split_col: str = "split",
    cell_col: str = "cell_type",
    seed: int = 1,
) -> PEACOCKModel:
    """Fit exactly one model using the caller's matched ENCODE K562 train rows."""
    if model_type not in FEATURES_BY_MODEL:
        raise ValueError(f"Unknown model {model_type!r}. Choose knn or anova.")
    for name in (label_col, split_col, cell_col):
        if name not in training.columns:
            raise ValueError(f"Training input requires the {name!r} column")
    if training.empty or not training[split_col].astype(str).eq("train").all():
        raise ValueError("Supply only ENCODE K562 rows marked train. Held-out rows cannot be fitted.")
    cells = training[cell_col].astype(str).str.strip().str.upper().str.replace("-", "", regex=False)
    if not cells.eq("K562").all():
        raise ValueError("Only K562 rows may be fitted in this ENCODE update")

    labels = _binary_labels(training[label_col])
    positive_count = int(labels.sum())
    if positive_count == 0 or positive_count == len(labels):
        raise ValueError("The mapped training panel must include both label classes")
    if model_type == "knn" and len(labels) < NEIGHBORS:
        raise ValueError(f"Weighted kNN requires at least {NEIGHBORS} mapped training rows")

    values = _matrix(training, FEATURES_BY_MODEL[model_type])
    sd = values.std(axis=0, ddof=1)
    varying = np.ptp(values, axis=0) > 0
    if not varying.any():
        raise ValueError("The mapped training feature vectors have no variation")
    center = values.mean(axis=0)
    scale = np.where(varying, sd, 1.0)

    if model_type == "knn":
        # kknn uses reciprocal training sample SD in its distance calculations
        # and gives all constant columns zero weight.
        normalized = (values[:, varying] - center[varying]) / scale[varying]
        return PEACOCKModel(
            model_type, center, scale, varying, len(labels), positive_count,
            cKDTree(normalized), labels=labels,
        )

    # kernlab disables all of its internal scaling if any column is constant.
    if not varying.all():
        center = np.zeros(values.shape[1], dtype=np.float64)
        scale = np.ones(values.shape[1], dtype=np.float64)
    normalized = (values - center) / scale
    estimator = SVC(kernel="precomputed", C=1.0, probability=True, random_state=seed)
    estimator.fit(_anova_kernel(normalized, normalized), labels)
    return PEACOCKModel(
        model_type, center, scale, np.ones(values.shape[1], dtype=bool),
        len(labels), positive_count, estimator,
        support_vectors=normalized[estimator.support_],
    )


def _nearest_scores(model, values):
    tree = model.estimator
    query_count = min(NEIGHBORS + 1, model.training_rows)
    distances, neighbors = tree.query(values, k=query_count, p=2)
    # Query one extra neighbor to notice ties across the seventh-neighbor cutoff.
    # Resolve tied ranks by original training row order for deterministic scores.
    ties = np.isclose(distances[:, :-1], distances[:, 1:], rtol=1e-12, atol=1e-12)
    indices = neighbors[:, :NEIGHBORS].copy()
    if ties.any():
        # Many no-signal pairs share a vector. Resolve their tie once per block.
        tied_rows = ties.any(axis=1)
        unique, reverse = np.unique(values[tied_rows], axis=0, return_inverse=True)
        ordered = np.empty((len(unique), NEIGHBORS), dtype=np.int64)
        for start in range(0, len(unique), 128):
            stop = min(start + 128, len(unique))
            exact = cdist(unique[start:stop], tree.data, metric="sqeuclidean")
            ordered[start:stop] = np.argsort(exact, kind="stable", axis=1)[:, :NEIGHBORS]
        indices[tied_rows] = ordered[reverse]
    weights = _optimal_rank_weights(NEIGHBORS, len(model.features))
    return model.labels[indices] @ weights


def score_pairs(model: PEACOCKModel, features: pd.DataFrame) -> np.ndarray:
    """Return positive class scores in the input row order."""
    values = _matrix(features, model.features)
    active = model.active
    batch_size = 8192 if model.model_type == "knn" else 256
    answer = np.empty(len(values), dtype=np.float64)
    for start in range(0, len(values), batch_size):
        stop = min(start + batch_size, len(values))
        normalized = (values[start:stop, active] - model.center[active]) / model.scale[active]
        if model.model_type == "knn":
            answer[start:stop] = _nearest_scores(model, normalized)
        else:
            # The precomputed-kernel API expects n_train columns. Only the
            # columns at support-vector indices contribute to predictions.
            kernel = np.zeros((len(normalized), model.training_rows), dtype=np.float64)
            kernel[:, model.estimator.support_] = _anova_kernel(normalized, model.support_vectors)
            answer[start:stop] = model.estimator.predict_proba(kernel)[:, 1]
    return np.clip(answer, 0, 1)


def save_model(model: PEACOCKModel, path: str | Path) -> None:
    """Atomically serialize a locally fitted model."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = None
    try:
        with NamedTemporaryFile(dir=path.parent, prefix=f".{path.name}.", delete=False) as stream:
            temporary = Path(stream.name)
            pickle.dump(model, stream, protocol=pickle.HIGHEST_PROTOCOL)
        os.replace(temporary, path)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


def load_model(path: str | Path) -> PEACOCKModel:
    """Load only a trusted model previously written by this package."""
    with Path(path).open("rb") as stream:
        model = pickle.load(stream)
    if not isinstance(model, PEACOCKModel):
        raise ValueError("Expected a PEACOCK GRCh38 model")
    return model


def _ranking_metrics(labels, scores):
    if not len(labels) or labels.min() == labels.max():
        return {"average_precision": None, "pr_auc_trapezoidal": None, "roc_auc": None}
    precision, recall, _ = precision_recall_curve(labels, scores)
    return {
        "average_precision": float(np.clip(average_precision_score(labels, scores), 0, 1)),
        "pr_auc_trapezoidal": float(np.clip(auc(recall, precision), 0, 1)),
        "roc_auc": float(np.clip(roc_auc_score(labels, scores), 0, 1)),
    }


def evaluate_labels(labels, scores, *, threshold: float | None = None) -> dict:
    """Summarize a single test panel. NaN scores mark unmatched benchmark rows."""
    labels = _binary_labels(labels)
    scores = np.asarray(scores, dtype=np.float64)
    if scores.shape != labels.shape:
        raise ValueError("Experimental labels and scores must have the same one-dimensional shape")
    matched = ~np.isnan(scores)
    if not np.isfinite(scores[matched]).all() or ((scores[matched] < 0) | (scores[matched] > 1)).any():
        raise ValueError("Scores must be between zero and one, with NaN for an unmatched experiment")
    positives = int(labels.sum())
    positives_scored = int(labels[matched].sum())
    all_scores = np.where(matched, scores, 0.0)
    metrics = {
        "tested_pairs": len(labels),
        "positive_pairs": positives,
        "negative_pairs": len(labels) - positives,
        "scored_pairs": int(matched.sum()),
        "scored_positive_pairs": positives_scored,
        "positive_coverage": positives_scored / positives if positives else None,
        "all_tested": _ranking_metrics(labels, all_scores),
        "matched_only": _ranking_metrics(labels[matched], scores[matched]),
    }
    if threshold is not None:
        if not 0 <= threshold <= 1:
            raise ValueError("Score threshold must be between zero and one")
        predicted = matched & (scores >= threshold)
        recovered = int(labels[predicted].sum())
        predicted_count = int(predicted.sum())
        metrics.update({
            "threshold": threshold,
            "called_pairs": predicted_count,
            "true_positives": recovered,
            "precision": recovered / predicted_count if predicted_count else None,
            "recall": recovered / positives if positives else None,
        })
    return metrics
