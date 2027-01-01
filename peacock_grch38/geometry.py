"""Build a GRCh38 candidate universe and strand-aware annotation intervals."""

from bisect import bisect_left, bisect_right
from collections import defaultdict
from contextlib import ExitStack
import csv
from dataclasses import dataclass
import hashlib
from itertools import accumulate
from pathlib import Path
import re
from tempfile import TemporaryDirectory

from .io import file_sha256, open_text, write_json


CANDIDATE_FIELDS = (
    "enhancer_id", "gene_id", "chrom", "start", "end", "gene_symbol", "tss",
    "nearest", "intronic_target",
)
CIS_RADIUS = 1_000_000
GRCH38_SENTINELS = {
    "chr1": 248956422, "chr2": 242193529, "chr19": 58617616, "chrX": 156040895,
}
PRIMARY_CHROMOSOMES = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"}
GTF_FIELD = re.compile(r'([A-Za-z0-9_]+) "([^"]*)"')
GENE_ID = re.compile(r"(ENSG[0-9]+)(?:\.[0-9]+)?(?:_PAR_Y)?\Z")


@dataclass(frozen=True)
class Gene:
    gene_id: str
    symbol: str
    chrom: str
    start: int
    end: int
    strand: str

    @property
    def tss(self):
        return self.start if self.strand == "+" else self.end - 1

    def upstream(self, width, chromosome_size):
        if self.strand == "+":
            return max(0, self.start - width), self.start
        return self.end, min(chromosome_size, self.end + width)


def stable_gene_id(value):
    match = GENE_ID.fullmatch(value.strip())
    if not match:
        raise ValueError(f"Expected a human Ensembl gene ID, got {value!r}")
    canonical = match[1]
    return canonical + "_PAR_Y" if value.strip().endswith("_PAR_Y") else canonical


def chromosome_sizes(path):
    sizes = {}
    with open_text(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            name, size = line.split()[:2]
            if name in sizes or int(size) <= 0:
                raise ValueError(f"Invalid chromosome sizes entry {line.rstrip()!r}")
            sizes[name] = int(size)
    if any(sizes.get(chrom) != size for chrom, size in GRCH38_SENTINELS.items()):
        raise ValueError("Chromosome sizes must contain the UCSC GRCh38 chr1, chr2, chr19 and chrX sizes")
    return sizes


def checked_interval(chrom, start, end, sizes):
    if chrom not in sizes or not (0 <= start < end <= sizes[chrom]):
        raise ValueError(f"Invalid GRCh38 interval: {chrom}:{start}-{end}")


def read_annotation(path, sizes, allowed_genes=None):
    genes = {}
    transcript_exons = defaultdict(list)
    exons_by_gene = defaultdict(set)
    assembly_declared = False
    with open_text(path) as handle:
        for line_number, line in enumerate(handle, 1):
            if not line.strip():
                continue
            if line.startswith("#"):
                if re.search(r"\b(?:GRCh37|hg19)\b", line, re.IGNORECASE):
                    raise ValueError(f"GRCh37 marker in GTF header at line {line_number}")
                if re.search(r"\b(?:GRCh38|hg38)\b", line, re.IGNORECASE):
                    assembly_declared = True
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 9:
                raise ValueError(f"GTF line {line_number} must have nine fields")
            chrom, _, feature, start, end, _, strand, _, info = fields
            if chrom not in PRIMARY_CHROMOSOMES or feature not in {"gene", "exon"}:
                continue
            attributes = dict(GTF_FIELD.findall(info))
            if attributes.get("gene_type", attributes.get("gene_biotype")) != "protein_coding":
                continue
            gene_id = stable_gene_id(attributes["gene_id"])
            if allowed_genes is not None and gene_id not in allowed_genes:
                continue
            start, end = int(start) - 1, int(end)
            checked_interval(chrom, start, end, sizes)
            if strand not in {"+", "-"}:
                raise ValueError(f"Expected a stranded gene on GTF line {line_number}")
            if feature == "gene":
                gene = Gene(gene_id, attributes["gene_name"], chrom, start, end, strand)
                if gene_id in genes and gene != genes[gene_id]:
                    raise ValueError(f"Conflicting gene intervals for {gene_id}")
                genes[gene_id] = gene
            else:
                transcript_exons[gene_id, attributes["transcript_id"]].append((start, end))
                exons_by_gene[gene_id].add((chrom, start, end, strand))
    if not assembly_declared:
        raise ValueError("Use a GENCODE GRCh38 GTF with GRCh38 in its assembly header")
    if not genes:
        raise ValueError("No matching protein-coding genes in GTF")
    if allowed_genes is not None and (unknown := allowed_genes - genes.keys()):
        raise ValueError(f"{len(unknown)} allowlisted IDs are absent from the protein-coding GTF, e.g. {sorted(unknown)[:5]}")
    introns = defaultdict(set)
    for gene_id, gene in genes.items():
        if not exons_by_gene[gene_id]:
            raise ValueError(f"No exons in GTF for {gene_id}")
        for chrom, start, end, strand in exons_by_gene[gene_id]:
            if chrom != gene.chrom or strand != gene.strand or start < gene.start or end > gene.end:
                raise ValueError(f"Inconsistent exon geometry for {gene_id}")
    for (gene_id, _), exons in transcript_exons.items():
        if gene_id not in genes:
            raise ValueError(f"Missing GTF gene record for transcript of {gene_id}")
        previous_end = -1
        for start, end in sorted(exons):
            if 0 <= previous_end < start:
                introns[gene_id].add((previous_end, start))
            previous_end = max(previous_end, end)
    return genes, exons_by_gene, introns


def read_enhancers(path, sizes):
    enhancers = defaultdict(list)
    feature_ids = set()
    with open_text(path) as handle:
        for line_number, line in enumerate(handle, 1):
            if not line.strip() or line.startswith(("#", "track ", "browser ")):
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 4:
                raise ValueError(f"Enhancer BED requires four columns on line {line_number}")
            chrom, start, end, enhancer_id = fields[:4]
            start, end = int(start), int(end)
            checked_interval(chrom, start, end, sizes)
            if not enhancer_id or enhancer_id in feature_ids:
                raise ValueError(f"Empty or duplicate enhancer ID {enhancer_id!r} at line {line_number}")
            feature_ids.add(enhancer_id)
            if chrom in PRIMARY_CHROMOSOMES:
                enhancers[chrom].append((start, end, enhancer_id))
    if not enhancers:
        raise ValueError("No primary autosomal or sex chromosome enhancers")
    for intervals in enhancers.values():
        intervals.sort()
    return enhancers


def indexed_intervals(intervals):
    intervals = sorted(intervals)
    return (
        [start for start, _ in intervals],
        list(accumulate((end for _, end in intervals), max)),
    )


def intronic_overlap(index, start, end):
    if index is None:
        return False
    starts, maximum_ends = index
    # ceil(0.33 * length), evaluated against an individual intron, matching -f 0.33.
    required = (33 * (end - start) + 99) // 100
    position = bisect_right(starts, end - required) - 1
    if position < 0:
        return False
    # Prefix maximum is enough if the qualifying intron starts at or before start.
    left_position = bisect_right(starts, start) - 1
    if left_position >= 0 and maximum_ends[left_position] >= start + required:
        return True
    return any(
        maximum_ends[i] >= starts[i] + required
        for i in range(left_position + 1, position + 1)
    )


def nearest_distance(index, start, end):
    starts, maximum_ends = index
    left = bisect_left(starts, end) - 1
    distances = []
    if left >= 0:
        distances.append(max(0, start - maximum_ends[left] + 1))
    if left + 1 < len(starts):
        distances.append(starts[left + 1] - end + 1)
    return min(distances)


def build_geometry(enhancer_bed, gtf, sizes_file, out_dir, *, gene_allowlist=None):
    out_dir = Path(out_dir)
    if out_dir.exists():
        raise ValueError(f"Geometry output directory already exists: {out_dir}")
    out_dir.parent.mkdir(parents=True, exist_ok=True)
    sizes = chromosome_sizes(sizes_file)
    allowlist = None
    if gene_allowlist:
        with open_text(gene_allowlist) as handle:
            allowlist = {stable_gene_id(line) for line in handle if line.strip() and not line.startswith("#")}
        if not allowlist:
            raise ValueError("The supplied gene allowlist is empty")
    genes, exons, introns = read_annotation(gtf, sizes, allowlist)
    enhancers = read_enhancers(enhancer_bed, sizes)
    by_chromosome = defaultdict(list)
    for gene in genes.values():
        by_chromosome[gene.chrom].append(gene)
    intron_index = {gene_id: indexed_intervals(intervals) for gene_id, intervals in introns.items()}
    n_pairs = 0
    with TemporaryDirectory(prefix=".peacock-geometry-", dir=out_dir.parent) as staging:
        outputs = Path(staging) / "geometry"
        outputs.mkdir()
        with ExitStack() as stack:
            bed_writers = {
                name: csv.writer(stack.enter_context(open_text(outputs / f"{name}.bed", "wt")),
                                 delimiter="\t", lineterminator="\n")
                for name in ("enhancers", "promoters", "upstream_500", "exons")
            }
            candidates = csv.writer(
                stack.enter_context(open_text(outputs / "candidates.tsv.gz", "wt")),
                delimiter="\t", lineterminator="\n",
            )
            candidates.writerow(CANDIDATE_FIELDS)
            mapping = csv.writer(
                stack.enter_context(open_text(outputs / "genes.tsv", "wt")),
                delimiter="\t", lineterminator="\n",
            )
            mapping.writerow(("gene_id", "gene_symbol", "chrom", "tss", "strand"))
            for gene in sorted(genes.values(), key=lambda g: (g.chrom, g.tss, g.gene_id)):
                mapping.writerow((gene.gene_id, gene.symbol, gene.chrom, gene.tss, gene.strand))
                for key, width in (("promoters", 2000), ("upstream_500", 500)):
                    upstream_start, upstream_end = gene.upstream(width, sizes[gene.chrom])
                    # Keep an empty anchor at either chromosome edge so the
                    # feature pass can distinguish zero signal from a missing gene.
                    bed_writers[key].writerow((gene.chrom, upstream_start, upstream_end, gene.gene_id))
                bed_writers["exons"].writerows((ch, s, e, gene.gene_id) for ch, s, e, _ in sorted(exons[gene.gene_id]))
            for chrom, intervals in sorted(enhancers.items()):
                catalog = sorted(by_chromosome[chrom], key=lambda g: (g.tss, g.gene_id))
                tsses = [g.tss for g in catalog]
                bodies = indexed_intervals((g.start, g.end) for g in catalog)
                for start, end, enhancer_id in intervals:
                    bed_writers["enhancers"].writerow((chrom, start, end, enhancer_id))
                    if not catalog:
                        continue
                    lo = bisect_left(tsses, start - CIS_RADIUS)
                    hi = bisect_right(tsses, end - 1 + CIS_RADIUS)
                    nearest = nearest_distance(bodies, start, end)
                    for gene in catalog[lo:hi]:
                        gap = max(gene.start - end + 1, start - gene.end + 1, 0)
                        candidates.writerow((
                            enhancer_id, gene.gene_id, chrom, start, end, gene.symbol, gene.tss,
                            int(gap == nearest),
                            int(intronic_overlap(intron_index.get(gene.gene_id), start, end)),
                        ))
                        n_pairs += 1
        if not n_pairs:
            raise ValueError("No enhancers and gene TSSs fell within the cis window")
        paths = [enhancer_bed, gtf, sizes_file]
        if gene_allowlist:
            paths.append(gene_allowlist)
        fingerprints = [file_sha256(path) for path in paths]
        geometry_id = hashlib.sha256(" ".join(fingerprints).encode("ascii")).hexdigest()
        manifest = {
            "assembly": "GRCh38", "coordinates": "zero-based, half-open BED and zero-based TSS base",
            "geometry_id": geometry_id,
            "cis_radius_bp": CIS_RADIUS, "enhancers": sum(map(len, enhancers.values())),
            "genes": len(genes), "candidate_pairs": n_pairs,
            "enhancer_input": str(enhancer_bed), "gtf_input": str(gtf),
            "gene_allowlist": str(gene_allowlist) if gene_allowlist else None,
        }
        write_json(outputs / "geometry.json", manifest)
        outputs.rename(out_dir)
    return manifest
