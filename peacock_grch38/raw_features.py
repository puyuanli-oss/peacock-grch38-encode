"""Build Caitlin's unstandardized assay features on GRCh38."""

from __future__ import annotations

import csv
import math
import re
import sqlite3
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from contextlib import closing, contextmanager
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Sequence

from .geometry import stable_gene_id
from .io import atomic_path, open_text


RAW_COLUMNS = (
    "H3K27ac_enhancer",
    "H3K4me1",
    "H3K4me3",
    "eQTL_Zscore",
    "nearest",
    "intronic_target",
    "coeff_abs",
    "H3K27ac_promoter",
    "p300",
)
EQTL_COLUMNS = ("enhancer_id", "gene_id", "eQTL_Zscore", "coeff_abs", "variant_count")
GTEX_VARIANT = re.compile(r"([^_]+)_([0-9]+)_([^_]+)_([^_]+)_b38$")


@dataclass(frozen=True)
class MarkFiles:
    """BED files on GRCh38. The two high sets default to prefiltered BED."""

    enhancer_high_h3k27ac: Path
    enhancer_h3k4me1: Path
    promoter_high_h3k4me3: Path
    promoter_h3k27ac: Path
    enhancer_p300: Path | None = None
    legacy_state_colors: bool = False


@contextmanager
def _write_table_atomic(path):
    with atomic_path(path) as temp, open_text(temp, "wt") as target:
        yield target


def _reader(handle, path, required):
    reader = csv.DictReader(handle, delimiter="\t")
    columns = reader.fieldnames or []
    if len(columns) != len(set(columns)):
        raise ValueError(f"{path}: duplicate TSV header")
    missing = set(required) - set(columns)
    if missing:
        raise ValueError(f"{path}: missing columns {', '.join(sorted(missing))}")
    return reader


def _chromosome(raw):
    name = raw[3:] if raw.startswith("chr") else raw
    if name in ("M", "MT"):
        return "chrM"
    if not name or not re.fullmatch(r"[A-Za-z0-9_.-]+", name):
        raise ValueError(f"invalid chromosome {raw!r}")
    return "chr" + name


def _ensg(value):
    if not isinstance(value, str):
        raise ValueError(f"expected an Ensembl gene ID, got {value!r}")
    return stable_gene_id(value)


def _bed_rows(path, required_fields, *, allow_empty=False):
    with open_text(path) as handle:
        for line_number, line in enumerate(handle, 1):
            if not line.strip() or line.startswith(("#", "track ", "browser ")):
                if re.search(r"\b(?:GRCh37|hg19)\b", line, re.IGNORECASE):
                    raise ValueError(f"{path}:{line_number}: GRCh37 marker in a GRCh38 track")
                continue
            fields = line.rstrip("\r\n").split("\t")
            try:
                if len(fields) < required_fields:
                    raise ValueError(f"expected at least {required_fields} BED fields")
                chrom = _chromosome(fields[0])
                start, end = int(fields[1]), int(fields[2])
                if start < 0 or end < start or (end == start and not allow_empty):
                    raise ValueError("invalid BED interval")
            except ValueError as exc:
                raise ValueError(f"{path}:{line_number}: {exc}") from exc
            yield chrom, start, end, fields, line_number


class _Intervals:
    """Immutable interval index with BED half-open overlap semantics."""

    def __init__(self, rows):
        self.rows = sorted(rows, key=lambda row: (row[0], row[1]))
        self.starts = [row[0] for row in self.rows]
        self.max_ends = []
        highest = -1
        for _, end, _ in self.rows:
            highest = max(highest, end)
            self.max_ends.append(highest)

    def overlaps(self, start, end):
        stop = bisect_left(self.starts, end)
        first = bisect_right(self.max_ends, start, 0, stop)
        for idx in range(first, stop):
            item = self.rows[idx]
            if item[1] > start:
                yield item


def _finite_nonnegative(value, *, label):
    number = float(value)
    if not math.isfinite(number) or number < 0:
        raise ValueError(f"{label}: expected a finite nonnegative value, got {value!r}")
    return number


def _peak_index(path, *, signal=False, state_color=None):
    by_chrom = defaultdict(list)
    width = 7 if signal else (9 if state_color is not None else 3)
    for chrom, start, end, fields, line in _bed_rows(path, width):
        if state_color is not None and fields[8] != state_color:
            continue
        score = (
            _finite_nonnegative(fields[6], label=f"{path}:{line} signalValue")
            if signal
            else 1
        )
        by_chrom[chrom].append((start, end, score))
    return {chrom: _Intervals(rows) for chrom, rows in by_chrom.items()}


def _qualifying_scores(index, chrom, start, end):
    tracks = index.get(chrom)
    if tracks is None or start == end:
        return
    for peak_start, peak_end, value in tracks.overlaps(start, end):
        # Historical bedtools: -f 0.5 -F 0.5 -e (either interval).
        overlap = min(end, peak_end) - max(start, peak_start)
        if 2 * overlap >= min(end - start, peak_end - peak_start):
            yield value


def _feature_values(anchors, tracks, gene_ids=False):
    values = {}
    for chrom, start, end, fields, line in _bed_rows(anchors, 4, allow_empty=gene_ids):
        key = _ensg(fields[3]) if gene_ids else fields[3]
        if not key or key in values:
            raise ValueError(f"{anchors}:{line}: blank or duplicate anchor ID {key!r}")
        values[key] = tuple(
            reducer(_qualifying_scores(index, chrom, start, end))
            for index, reducer in tracks
        )
    return values


def _binary_peak(values):
    return int(next(values, None) is not None)


def _max_peak(values):
    return max(values, default=0.0)


def _mean_unique_peak_scores(values):
    values = sorted(set(values))
    return math.fsum(values) / len(values) if values else 0.0


@contextmanager
def _temp_db(parent):
    with TemporaryDirectory(prefix=".peacock-", dir=parent) as temp_dir:
        with closing(sqlite3.connect(Path(temp_dir) / "working.sqlite")) as db:
            # This DB is temporary. The result is published atomically.
            db.execute("PRAGMA journal_mode = OFF")
            db.execute("PRAGMA synchronous = OFF")
            db.execute("PRAGMA cache_size = -65536")
            yield db


def _load_eqtl_for_join(path, db):
    db.execute(
        """
        CREATE TABLE eqtl (
            gene_id TEXT NOT NULL, enhancer_id TEXT NOT NULL,
            z REAL NOT NULL, beta REAL NOT NULL,
            PRIMARY KEY (gene_id, enhancer_id)
        ) WITHOUT ROWID
        """
    )
    with open_text(path) as handle:
        reader = _reader(handle, path, EQTL_COLUMNS[:-1])
        records = (
            (
                _ensg(row["gene_id"]),
                row["enhancer_id"],
                _finite_nonnegative(row["eQTL_Zscore"], label=f"{path}:{i} eQTL_Zscore"),
                _finite_nonnegative(row["coeff_abs"], label=f"{path}:{i} coeff_abs"),
            )
            for i, row in enumerate(reader, 2)
        )
        try:
            db.executemany("INSERT INTO eqtl VALUES (?, ?, ?, ?)", records)
        except sqlite3.IntegrityError as exc:
            raise ValueError(f"{path}: repeated enhancer_id and gene_id") from exc
    db.commit()

    @lru_cache(maxsize=64)
    def values_for_gene(gene_id):
        return {
            enhancer_id: (z, beta)
            for enhancer_id, z, beta in db.execute(
                "SELECT enhancer_id, z, beta FROM eqtl WHERE gene_id = ?", (gene_id,)
            )
        }

    return values_for_gene


def prepare_features(
    candidates,
    enhancer_bed,
    promoters_bed,
    upstream_500_bed,
    marks: MarkFiles,
    eqtl_summaries,
    output,
    *,
    cell_type,
):
    """Write one cell type's unstandardized features for its GRCh38 candidate pairs."""
    if not cell_type or cell_type.strip() != cell_type:
        raise ValueError("supply one nonempty cell_type label")
    if not Path(eqtl_summaries).is_file():
        raise FileNotFoundError(eqtl_summaries)
    enh_color = "255,205,0" if marks.legacy_state_colors else None
    prom_color = "255,0,0" if marks.legacy_state_colors else None
    enh_tracks = [
        (_peak_index(marks.enhancer_high_h3k27ac, state_color=enh_color), _binary_peak),
        (_peak_index(marks.enhancer_h3k4me1, signal=True), _max_peak),
    ]
    if marks.enhancer_p300 is not None:
        enh_tracks.append((_peak_index(marks.enhancer_p300, signal=True), _max_peak))
    enh_features = _feature_values(enhancer_bed, enh_tracks)
    upstream_features = _feature_values(
        upstream_500_bed,
        [(_peak_index(marks.promoter_high_h3k4me3, state_color=prom_color), _binary_peak)],
        gene_ids=True,
    )
    promoter_features = _feature_values(
        promoters_bed,
        [(_peak_index(marks.promoter_h3k27ac, signal=True), _mean_unique_peak_scores)],
        gene_ids=True,
    )
    output = Path(output)
    source_files = [
        candidates, enhancer_bed, promoters_bed, upstream_500_bed, eqtl_summaries,
        marks.enhancer_high_h3k27ac, marks.enhancer_h3k4me1,
        marks.promoter_high_h3k4me3, marks.promoter_h3k27ac, marks.enhancer_p300,
    ]
    if any(output.resolve() == Path(src).resolve() for src in source_files if src is not None):
        raise ValueError("feature output cannot overwrite an input file")
    output.parent.mkdir(parents=True, exist_ok=True)
    with _temp_db(output.parent) as db, open_text(candidates) as source:
        qtls = _load_eqtl_for_join(eqtl_summaries, db)
        pairs = _reader(
            source, candidates, ("enhancer_id", "gene_id", "nearest", "intronic_target")
        )
        passthrough = [name for name in pairs.fieldnames if name not in RAW_COLUMNS]
        if "cell_type" not in passthrough:
            passthrough.append("cell_type")
        with _write_table_atomic(output) as target:
            writer = csv.DictWriter(
                target, passthrough + list(RAW_COLUMNS), delimiter="\t", lineterminator="\n"
            )
            writer.writeheader()
            total = 0
            for line, pair in enumerate(pairs, 2):
                if None in pair or any(value is None for value in pair.values()):
                    raise ValueError(f"{candidates}:{line}: malformed TSV row")
                enhancer = pair["enhancer_id"]
                gene = _ensg(pair["gene_id"])
                if pair.get("cell_type") not in (None, "", cell_type):
                    raise ValueError(f"{candidates}:{line}: unexpected cell_type")
                if pair["nearest"] not in ("0", "1") or pair["intronic_target"] not in ("0", "1"):
                    raise ValueError(f"{candidates}:{line}: nearest and intronic_target must be 0/1")
                try:
                    enhancer_marks = enh_features[enhancer]
                    (high_h3k4me3,) = upstream_features[gene]
                    (promoter_h3k27ac,) = promoter_features[gene]
                except KeyError as exc:
                    raise ValueError(
                        f"{candidates}:{line}: missing GRCh38 enhancer or gene track anchor {exc}"
                    ) from exc
                zscore, beta_mean = qtls(gene).get(enhancer, (0.0, 0.0))
                pair.update(
                    gene_id=gene,
                    cell_type=cell_type,
                    H3K27ac_enhancer=enhancer_marks[0],
                    H3K4me1=enhancer_marks[1],
                    H3K4me3=high_h3k4me3,
                    eQTL_Zscore=zscore,
                    coeff_abs=beta_mean,
                    H3K27ac_promoter=promoter_h3k27ac,
                    p300=enhancer_marks[2] if len(enhancer_marks) == 3 else "",
                )
                writer.writerow(pair)
                total += 1
    return {"rows": total, "cell_type": cell_type, "p300_available": marks.enhancer_p300 is not None}


def _choose_gtex_gene_columns(columns, path):
    needed = {"variant_id", "pval_nominal", "slope"}
    gene = "gene_id" if "gene_id" in columns else "phenotype_id"
    absent = (needed | {gene}) - set(columns)
    if absent:
        raise ValueError(f"{path}: missing GTEx columns {', '.join(sorted(absent))}")
    return ("variant_id", gene, "pval_nominal", "slope")


def _read_allpairs(path):
    path = Path(path)
    if path.suffix in (".parquet", ".pq"):
        try:
            from pyarrow.parquet import ParquetFile
        except ImportError as exc:
            raise RuntimeError("install pyarrow to read GTEx Parquet files") from exc
        with ParquetFile(path) as parquet:
            fields = _choose_gtex_gene_columns(parquet.schema_arrow.names, path)
            for batch in parquet.iter_batches(batch_size=65536, columns=fields):
                columns = [batch.column(field).to_pylist() for field in fields]
                yield from zip(*columns)
    else:
        with open_text(path) as handle:
            reader = _reader(handle, path, ())
            fields = _choose_gtex_gene_columns(reader.fieldnames or (), path)
            for row in reader:
                yield tuple(row[field] for field in fields)


def _index_enhancers(path):
    by_chrom = defaultdict(list)
    seen = set()
    for chrom, start, end, fields, line in _bed_rows(path, 4):
        enhancer = fields[3]
        if not enhancer or enhancer in seen:
            raise ValueError(f"{path}:{line}: blank or duplicate enhancer ID {enhancer!r}")
        seen.add(enhancer)
        by_chrom[chrom].append((start, end, enhancer))
    if not seen:
        raise ValueError(f"{path}: no enhancer intervals")
    return {chrom: _Intervals(rows) for chrom, rows in by_chrom.items()}


def _index_exons(path):
    by_locus = defaultdict(list)
    for chrom, start, end, fields, _ in _bed_rows(path, 4):
        by_locus[(chrom, _ensg(fields[3]))].append((start, end, None))
    if not by_locus:
        raise ValueError(f"{path}: no target exon intervals")
    return {locus: _Intervals(rows) for locus, rows in by_locus.items()}


def _gtex_assoc_rows(path, enhancers, exons, counters):
    for line, (variant_id, gene_id, nominal_p, slope) in enumerate(_read_allpairs(path), 1):
        counters["input_rows"] += 1
        try:
            if not isinstance(variant_id, str) or not (match := GTEX_VARIANT.fullmatch(variant_id)):
                raise ValueError(f"expected a GRCh38 GTEx variant ID ending in _b38, got {variant_id!r}")
            chrom, position = _chromosome(match[1]), int(match[2])
            if position < 1:
                raise ValueError(f"invalid 1-based GTEx position in {variant_id!r}")
            gene = _ensg(gene_id)
            pvalue = _finite_nonnegative(nominal_p, label="pval_nominal")
            effect = float(slope)
            if pvalue > 1 or not math.isfinite(effect):
                raise ValueError("expected pval_nominal in [0,1] and finite slope")
        except (TypeError, ValueError) as exc:
            raise ValueError(f"{path}: GTEx data row {line}: {exc}") from exc
        start = position - 1
        gene_exons = exons.get((chrom, gene))
        if gene_exons is None:
            counters["outside_annotated_gene_chromosome"] += 1
            continue
        if next(gene_exons.overlaps(start, position), None) is not None:
            counters["inside_target_exon"] += 1
            continue
        index = enhancers.get(chrom)
        if index is None:
            continue
        for _, _, enhancer in index.overlaps(start, position):
            counters["variant_enhancer_hits"] += 1
            yield enhancer, gene, variant_id, pvalue, effect


def summarize_gtex(allpairs: Sequence[Path] | Path, enhancer_bed, exons_bed, output):
    """Summarize one tissue's GTEx V11 GRCh38 all-pairs files.

    The two scores are sqrt(mean(-log(p))) and mean(abs(slope)) after
    matching the GTEx POS anchor to each enhancer and excluding variants
    whose anchor overlaps an exon of that GTEx target gene.
    """
    inputs = [allpairs] if isinstance(allpairs, (Path, str)) else list(allpairs)
    if not inputs:
        raise ValueError("provide at least one GTEx all-pairs file for one tissue")
    enhancers = _index_enhancers(enhancer_bed)
    exons = _index_exons(exons_bed)
    counters = Counter()
    output = Path(output)
    if any(output.resolve() == Path(src).resolve() for src in [*inputs, enhancer_bed, exons_bed]):
        raise ValueError("eQTL output cannot overwrite an input file")
    output.parent.mkdir(parents=True, exist_ok=True)
    with _temp_db(output.parent) as db:
        # GTEx p=0 represents loss of floating-point precision.
        db.create_function("negative_log_p", 1, lambda pvalue: -math.log(max(pvalue, 1e-300)))
        db.execute(
            """
            CREATE TABLE associations (
                enhancer_id TEXT NOT NULL, gene_id TEXT NOT NULL,
                variant_id TEXT NOT NULL, pvalue REAL NOT NULL, signed_slope REAL NOT NULL,
                PRIMARY KEY (enhancer_id, gene_id, variant_id)
            ) WITHOUT ROWID
            """
        )
        db.execute(
            """
            CREATE TRIGGER reject_conflicting_duplicate
            BEFORE UPDATE ON associations
            WHEN OLD.pvalue != NEW.pvalue OR OLD.signed_slope != NEW.signed_slope
            BEGIN SELECT RAISE(ABORT, 'conflicting GTEx records for one variant and gene'); END
            """
        )
        for path in inputs:
            try:
                db.executemany(
                    """
                    INSERT INTO associations VALUES (?, ?, ?, ?, ?)
                    ON CONFLICT (enhancer_id, gene_id, variant_id)
                    DO UPDATE SET pvalue = excluded.pvalue, signed_slope = excluded.signed_slope
                    """,
                    _gtex_assoc_rows(path, enhancers, exons, counters),
                )
            except sqlite3.IntegrityError as exc:
                raise ValueError(f"{path}: {exc}; provide all-pairs from only one tissue") from exc
            db.commit()
        if not counters["input_rows"]:
            raise ValueError("GTEx input had no data rows")
        if counters["input_rows"] == counters["outside_annotated_gene_chromosome"]:
            raise ValueError("no GTEx target gene matched the GRCh38 exon annotation")
        stats = db.execute(
            """
            SELECT enhancer_id, gene_id, AVG(negative_log_p(pvalue)), AVG(ABS(signed_slope)), COUNT(*)
            FROM associations GROUP BY enhancer_id, gene_id
            ORDER BY enhancer_id, gene_id
            """
        )
        with _write_table_atomic(output) as target:
            writer = csv.writer(target, delimiter="\t", lineterminator="\n")
            writer.writerow(EQTL_COLUMNS)
            for enhancer_id, gene_id, mean_neg_log_p, mean_abs_beta, n in stats:
                writer.writerow((enhancer_id, gene_id, math.sqrt(mean_neg_log_p), mean_abs_beta, n))
                counters["output_pairs"] += 1
                counters["unique_variant_enhancer_hits"] += n
    return dict(counters)
