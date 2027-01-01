"""Load the published ENCODE-rE2G v1.0.0 experimental benchmark tables."""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import re
import shutil
import tempfile
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from urllib.error import URLError
from urllib.request import Request, urlopen

from .io import atomic_path, open_text


RELEASE = "v1.0.0"
REPOSITORY = "EngreitzLab/CRISPR_comparison"
RESOURCE_PATH = "resources/crispr_data"
PAPER_DOI = "10.1038/s41586-026-10781-4"
OUTPUT_FIELDS = (
    "benchmark_id", "split", "chrom", "start", "end", "gene_symbol", "cell_type", "label",
    "source_table", "source_row",
)


@dataclass(frozen=True)
class ReleaseTable:
    filename: str
    total: int
    positives: int
    cell_types: tuple[str, ...]

    @property
    def download_url(self) -> str:
        return (
            f"https://raw.githubusercontent.com/{REPOSITORY}/{RELEASE}/"
            f"{RESOURCE_PATH}/{self.filename}"
        )

    @property
    def browser_url(self) -> str:
        return f"https://github.com/{REPOSITORY}/blob/{RELEASE}/{RESOURCE_PATH}/{self.filename}"


RELEASE_TABLES = {
    "train": ReleaseTable(
        "EPCrisprBenchmark_combined_data.training_K562.GRCh38.tsv.gz", 10356, 471, ("K562",),
    ),
    "heldout": ReleaseTable(
        "EPCrisprBenchmark_combined_data.heldout_5_cell_types.GRCh38.tsv.gz", 4405, 190,
        ("K562", "WTC11", "HCT116", "GM12878", "Jurkat"),
    ),
}

# The upstream ENCODE table uses chrom/chromStart/chromEnd and measuredGeneSymbol.
# The published Regulated flag is distinct from the raw Significant assay flag.
_INPUT_FIELDS = {
    "chrom": ("chrom", "chr", "chromosome", "elementChrom", "enhancerChrom"),
    "start": ("chromStart", "start", "elementStart", "enhancerStart"),
    "end": ("chromEnd", "end", "elementEnd", "enhancerEnd"),
    "gene_symbol": ("measuredGeneSymbol", "gene_symbol", "targetGeneSymbol", "geneSymbol"),
    "cell_type": ("CellType", "cell_type", "biosample", "cellLine"),
    "label": ("Regulated", "label"),
}
_GRCH38_LENGTHS = dict(zip(
    [str(number) for number in range(1, 23)] + ["X", "Y", "M"],
    [248956422, 242193529, 198295559, 190214555, 181538259, 170805979,
     159345973, 145138636, 138394717, 133797422, 135086622, 133275309,
     114364328, 107043718, 101991189, 90338345, 83257441, 80373285,
     58617616, 64444167, 46709983, 50818468, 156040895, 57227415, 16569],
))


def _header_key(value: str) -> str:
    return re.sub(r"[^a-z0-9]", "", value.casefold())


def _parse_label(value: str) -> int:
    normalized = value.strip().casefold()
    if normalized in {"1", "true", "t"}:
        return 1
    if normalized in {"0", "false", "f"}:
        return 0
    raise ValueError(f"Invalid experimental Regulated value {value!r}")


def _normalized_cell_type(value: str) -> str:
    aliases = {
        "k562": "K562", "wtc11": "WTC11", "wtc11ipsc": "WTC11", "hct116": "HCT116",
        "gm12878": "GM12878", "jurkat": "Jurkat",
    }
    name = value.strip()
    return aliases.get(_header_key(name), name)


def _resolve_fields(
    header: list[str], column_map: dict[str, str] | None,
) -> dict[str, str]:
    override = column_map or {}
    extra = set(override) - set(_INPUT_FIELDS)
    if extra:
        raise ValueError(f"Unrecognized column map keys: {', '.join(sorted(extra))}")
    normalized = {}
    for name in header:
        key = _header_key(name)
        if key in normalized and normalized[key] != name:
            raise ValueError(f"Ambiguous source header: {normalized[key]!r} and {name!r}")
        normalized[key] = name

    selected = {}
    missing = []
    for field, aliases in _INPUT_FIELDS.items():
        if field in override:
            name = override[field]
            if name not in header:
                raise ValueError(f"Source column {name!r} for {field} is absent")
        else:
            name = next((normalized[_header_key(alias)] for alias in aliases
                         if _header_key(alias) in normalized), None)
        if name is None:
            missing.append(field)
        else:
            selected[field] = name
    if missing:
        raise ValueError(
            f"Missing source columns for {', '.join(missing)} in header: {', '.join(header)}. "
            "Supply a column map for an explicitly verified export."
        )
    return selected


def _normalize_row(
    row: dict[str, str], fields: dict[str, str], role: str, source_row: int,
) -> dict[str, str | int]:
    chrom = row[fields["chrom"]].strip()
    contig = chrom[3:] if chrom.startswith("chr") else chrom
    if contig == "MT":
        contig = "M"
    start = int(row[fields["start"]])
    end = int(row[fields["end"]])
    length = _GRCH38_LENGTHS.get(contig)
    if length is None or not 0 <= start < end <= length:
        raise ValueError(f"Invalid GRCh38 primary chromosome BED interval {chrom}:{start}-{end}")

    gene_symbol = row[fields["gene_symbol"]].strip()
    cell_type = _normalized_cell_type(row[fields["cell_type"]])
    if not gene_symbol or not cell_type or gene_symbol.casefold() in {"na", "null", "."}:
        raise ValueError("Measured gene symbol and cell type are required")

    return {
        "benchmark_id": f"ENCODE-rE2G-{RELEASE}-{role}-{source_row - 1}",
        "split": role,
        "chrom": f"chr{contig}",
        "start": start,
        "end": end,
        "gene_symbol": gene_symbol,
        "cell_type": cell_type,
        "label": _parse_label(row[fields["label"]]),
        "source_table": RELEASE_TABLES[role].filename,
        "source_row": source_row,
        **{f"source__{field}": value for field, value in row.items()},
    }


def _read_source(
    source: Path, role: str, *, column_map: dict[str, str] | None = None,
    verify_counts: bool = True,
) -> tuple[list[dict[str, str | int]], dict]:
    try:
        expected = RELEASE_TABLES[role]
    except KeyError as error:
        raise ValueError("ENCODE role must be train or heldout") from error

    opener = gzip.open if source.suffix == ".gz" else open
    with opener(source, "rt", newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        header = reader.fieldnames or []
        if not header or len(header) != len(set(header)):
            raise ValueError(f"Missing or duplicate source header in {source}")
        fields = _resolve_fields(header, column_map)
        rows = []
        for row in reader:
            line_number = reader.line_num
            if None in row or None in row.values():
                raise ValueError(f"{source}:{line_number}: inconsistent number of tab-separated fields")
            try:
                rows.append(_normalize_row(row, fields, role, line_number))
            except ValueError as error:
                raise ValueError(f"{source}:{line_number}: {error}") from error

    class_counts = Counter(row["label"] for row in rows)
    cell_counts = Counter(row["cell_type"] for row in rows)
    if verify_counts and (len(rows), class_counts[1]) != (expected.total, expected.positives):
        raise ValueError(
            f"{source}: {role} table has {len(rows)} rows and {class_counts[1]} positives. "
            f"The {RELEASE} release publishes {expected.total} rows and {expected.positives} positives. "
            f"Get the pinned table from {expected.browser_url}."
        )
    if verify_counts and set(cell_counts) != set(expected.cell_types):
        raise ValueError(
            f"{source}: expected cell types {', '.join(expected.cell_types)} for {role}, "
            f"observed {', '.join(sorted(cell_counts))}"
        )
    audit = {
        "role": role,
        "filename": expected.filename,
        "release": RELEASE,
        "source_url": expected.download_url,
        "assembly": "GRCh38",
        "coordinate_convention": "0-based half-open",
        "rows": len(rows),
        "positives": class_counts[1],
        "negatives": class_counts[0],
        "cell_counts": dict(sorted(cell_counts.items())),
        "source_header": header,
        "column_mapping": fields,
        "published_counts_verified": verify_counts,
    }
    return rows, audit


def normalize_benchmark(
    source: Path, role: str, output: Path, *, column_map: dict[str, str] | None = None,
    verify_counts: bool = True,
) -> dict:
    """Normalize one release table and write a separate output for each role."""
    source = Path(source)
    rows, audit = _read_source(source, role, column_map=column_map, verify_counts=verify_counts)
    if not rows:
        raise ValueError(f"{source}: no benchmark records")
    output = Path(output)
    if source.resolve() == output.resolve():
        raise ValueError("Choose an output path distinct from the raw benchmark input")
    audit["sha256"] = _sha256(source)
    audit["bytes"] = source.stat().st_size
    output.parent.mkdir(parents=True, exist_ok=True)
    original_fields = [f"source__{name}" for name in audit["source_header"]]
    with atomic_path(output) as pending:
        with open_text(pending, "wt") as handle:
            writer = csv.DictWriter(handle, fieldnames=[*OUTPUT_FIELDS, *original_fields], delimiter="\t",
                                    lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    return audit


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def fetch_release(data_dir: Path) -> dict:
    """Download missing pinned inputs, validate each table, and record data hashes."""
    data_dir = Path(data_dir)
    data_dir.mkdir(parents=True, exist_ok=True)
    audits = []
    with tempfile.TemporaryDirectory(prefix=".encode-release-", dir=data_dir) as staging:
        staging = Path(staging)
        additions = []
        for role, release in RELEASE_TABLES.items():
            destination = data_dir / release.filename
            source = destination
            if not destination.exists():
                source = staging / release.filename
                request = Request(release.download_url, headers={"User-Agent": "PEACOCK-GRCh38/1.0"})
                try:
                    with urlopen(request, timeout=30) as response, source.open("wb") as handle:
                        shutil.copyfileobj(response, handle)
                except (OSError, URLError) as error:
                    raise ValueError(
                        f"Could not download {release.filename}: {error}. "
                        f"Get the {RELEASE} file from {release.browser_url} and place it in {data_dir}."
                    ) from error
                additions.append((source, destination))
            _, audit = _read_source(source, role)
            audit["sha256"] = _sha256(source)
            audit["bytes"] = source.stat().st_size
            audits.append(audit)

        manifest = {"data_publication_doi": PAPER_DOI, "tables": audits}
        pending_manifest = staging / "manifest.json"
        pending_manifest.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        for source, destination in additions:
            source.replace(destination)
        pending_manifest.replace(data_dir / "manifest.json")
    return manifest
