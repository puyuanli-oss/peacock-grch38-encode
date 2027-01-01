"""Map one experimental observation to one label-blind genomic candidate."""

from bisect import bisect_left
from collections import defaultdict
import csv
from fractions import Fraction
from itertools import accumulate

from .features import canonical_cell
from .geometry import stable_gene_id
from .io import atomic_path, open_text


BENCHMARK_COLUMNS = {"benchmark_id", "split", "chrom", "start", "end", "gene_symbol", "cell_type", "label"}
MATCH_COLUMNS = (
    "matched_gene_id", "matched_enhancer_id", "match_status", "overlap_bp",
    "matched_enhancer_start", "matched_enhancer_end",
)


def read_table(path, required):
    with open_text(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"{path} is missing fields {sorted(missing)}")
        return list(reader), reader.fieldnames


def resolve_gene_lookup(genes_path, aliases_path):
    rows, _ = read_table(genes_path, {"gene_id", "gene_symbol", "chrom"})
    gene_chromosomes = {r["gene_id"]: r["chrom"] for r in rows}
    lookup = defaultdict(set)
    for row in rows:
        lookup[row["chrom"], row["gene_symbol"].upper()].add(row["gene_id"])
        lookup[row["chrom"], row["gene_id"].upper()].add(row["gene_id"])
    if aliases_path:
        aliases, _ = read_table(aliases_path, {"gene_symbol", "gene_id"})
        additions = defaultdict(set)
        for alias in aliases:
            gene = stable_gene_id(alias["gene_id"])
            if gene not in gene_chromosomes:
                raise ValueError(f"Alias refers to a gene outside the GRCh38 geometry: {gene}")
            key = (gene_chromosomes[gene], alias["gene_symbol"].strip().upper())
            if not key[1]:
                raise ValueError("Empty symbol in the gene alias table")
            additions[key].add(gene)
        # Explicit aliases can resolve an otherwise ambiguous symbol.
        lookup.update(additions)
    return lookup


def match_benchmark(labels, genes, candidates, output, *, aliases=None, min_overlap="0.33"):
    minimum = Fraction(str(min_overlap))
    if minimum < 0 or minimum > 1:
        raise ValueError("Minimum overlap fraction must be in [0, 1]")
    rows, fields = read_table(labels, BENCHMARK_COLUMNS)
    if not rows or len({row["benchmark_id"] for row in rows}) != len(rows):
        raise ValueError("Benchmark IDs must be unique and the table must be nonempty")
    if set(fields) & set(MATCH_COLUMNS):
        raise ValueError("Expected normalized labels without previously appended match fields")
    lookup = resolve_gene_lookup(genes, aliases)
    indexed = defaultdict(list)
    for row in rows:
        start, end = int(row["start"]), int(row["end"])
        if not 0 <= start < end or row["label"] not in {"0", "1"} or row["split"] not in {"train", "heldout"}:
            raise ValueError(f"Invalid experimental observation {row['benchmark_id']}")
        row["cell_type"] = canonical_cell(row["cell_type"])
        for key in MATCH_COLUMNS:
            row[key] = ""
        resolved = lookup[row["chrom"], row["gene_symbol"].strip().upper()]
        if len(resolved) != 1:
            row["match_status"] = "ambiguous_gene" if resolved else "unmapped_gene"
            continue
        gene_id = next(iter(resolved))
        row["matched_gene_id"] = gene_id
        row["match_status"] = "no_candidate_overlap"
        indexed[row["chrom"], gene_id].append((start, end, row["benchmark_id"], row))

    indexes = {}
    for key, experimental in indexed.items():
        experimental.sort(key=lambda item: item[:3])
        indexes[key] = (
            experimental, [item[0] for item in experimental],
            list(accumulate((item[1] for item in experimental), max)),
        )
    best = {}
    with open_text(candidates) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        candidate_fields = {"enhancer_id", "gene_id", "chrom", "start", "end"}
        if candidate_fields - set(reader.fieldnames or []):
            raise ValueError("Expected a generated geometry candidate table")
        for candidate in reader:
            query = indexes.get((candidate["chrom"], candidate["gene_id"]))
            if query is None:
                continue
            start, end = int(candidate["start"]), int(candidate["end"])
            experimental, starts, prefix_ends = query
            position = bisect_left(starts, end) - 1
            while position >= 0 and prefix_ends[position] > start:
                test_start, test_end, key, record = experimental[position]
                overlap = min(test_end, end) - max(test_start, start)
                shortest = min(test_end - test_start, end - start)
                if overlap > 0 and overlap * minimum.denominator >= shortest * minimum.numerator:
                    # Maximize the smaller of the two overlap fractions. Break ties by
                    # overlap bases and stable enhancer ID, independently of label/score.
                    factor = Fraction(overlap, max(test_end - test_start, end - start))
                    rank = (-factor, -overlap, candidate["enhancer_id"])
                    if key not in best or rank < best[key]:
                        best[key] = rank
                        record.update({
                            "matched_enhancer_id": candidate["enhancer_id"], "match_status": "matched",
                            "overlap_bp": overlap, "matched_enhancer_start": start,
                            "matched_enhancer_end": end,
                        })
                position -= 1

    with atomic_path(output) as temporary:
        with open_text(temporary, "wt") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields + list(MATCH_COLUMNS), delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    return {"benchmark_rows": len(rows), "matched_rows": len(best)}
