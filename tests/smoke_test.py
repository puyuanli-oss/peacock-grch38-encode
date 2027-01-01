"""Synthetic integration regression. These fixtures are not experimental data."""

import gzip
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import pandas as pd

from peacock_grch38.__main__ import parser
from peacock_grch38.benchmark import RELEASE_TABLES, normalize_benchmark
from peacock_grch38.geometry import GRCH38_SENTINELS
from peacock_grch38.io import read_json


class PeacockSmokeTest(unittest.TestCase):
    def test_offline_release_import_checks_counts_and_digests(self):
        with TemporaryDirectory() as tempdir:
            directory = Path(tempdir)
            for role, release in RELEASE_TABLES.items():
                with gzip.open(directory / release.filename, "wt") as handle:
                    handle.write("chrom\tchromStart\tchromEnd\tmeasuredGeneSymbol\tCellType\tRegulated\n")
                    for index in range(release.total):
                        start = 3 * index
                        cell = release.cell_types[index % len(release.cell_types)]
                        handle.write(f"chr1\t{start}\t{start+1}\tGX\t{cell}\t{int(index < release.positives)}\n")
            args = parser().parse_args(["fetch-labels", "--data-dir", str(directory)])
            manifest = args.run(args)
            for source in manifest["tables"]:
                role = source["role"]
                release = RELEASE_TABLES[role]
                labels = pd.read_csv(directory / f"{role}.tsv", sep="\t")
                self.assertEqual(len(labels), release.total)
                self.assertEqual(labels["label"].sum(), release.positives)
                self.assertEqual(len(source["sha256"]), 64)
                self.assertEqual(set(labels["split"]), {role})

    def test_grch38_to_independent_scores(self):
        with TemporaryDirectory() as tempdir:
            directory = Path(tempdir)
            self.run_workflow(directory)

    def run_workflow(self, root):
        def file(name, content):
            path = root / name
            path.write_text(content)
            return path

        def run(*args):
            argv = [str(arg) for arg in args]
            parsed = parser().parse_args(argv)
            return parsed.run(parsed)

        sizes = file("hg38.chrom.sizes", "".join(f"{k}\t{v}\n" for k, v in GRCH38_SENTINELS.items()))
        attr_one = 'gene_id "ENSG00000000001.2"; gene_name "GX"; gene_type "protein_coding";'
        attr_two = 'gene_id "ENSG00000000002.3"; gene_name "GY"; gene_type "protein_coding";'
        gtf = file("gencode.gtf", f'''##description: GRCh38 test annotation
chr1\tx\tgene\t1001\t8000\t.\t+\t.\t{attr_one}
chr1\tx\texon\t1001\t1100\t.\t+\t.\t{attr_one} transcript_id "T1";
chr1\tx\texon\t7901\t8000\t.\t+\t.\t{attr_one} transcript_id "T1";
chr1\tx\tgene\t21001\t31000\t.\t-\t.\t{attr_two}
chr1\tx\texon\t21001\t21100\t.\t-\t.\t{attr_two} transcript_id "T2";
chr1\tx\texon\t30901\t31000\t.\t-\t.\t{attr_two} transcript_id "T2";
''')
        enhancers = [(3000 + n * 180, 3100 + n * 180, f"E{n:02}") for n in range(16)]
        bed = file("enhancers.bed", "".join(f"chr1\t{s}\t{e}\t{name}\n" for s, e, name in enhancers))
        geom = root / "geometry"
        geometry_stats = run("geometry", "--enhancers", bed, "--gtf", gtf, "--chrom-sizes", sizes, "--out-dir", geom)
        self.assertEqual(geometry_stats["candidate_pairs"], 32)
        self.assertIn("chr1\t31000\t31500\tENSG00000000002", (geom / "upstream_500.bed").read_text())

        pvalues = file("V11.allpairs.txt", "variant_id\tgene_id\tpval_nominal\tslope\n" + "".join(
            f"chr1_{s+1}_A_C_b38\tENSG00000000001.2\t{0.01 + n * 0.02}\t{-0.5 + n * 0.1}\n"
            for n, (s, _, _) in enumerate(enhancers)
        ))
        high_enh = file("h3k27ac.high.bed", "".join(
            f"chr1\t{s}\t{e}\n" for n, (s, e, _) in enumerate(enhancers) if n % 2 == 0
        ))
        high_prom = file("h3k4me3.high.bed", "chr1\t500\t1000\n")
        histone = file("h3k4me1.narrowPeak", "".join(
            f"chr1\t{s}\t{e}\t{name}\t100\t.\t{n+1}\t2\t3\t0\n"
            for n, (s, e, name) in enumerate(enhancers)
        ))
        prom = file("h3k27ac.narrowPeak", "chr1\t500\t1000\tP\t100\t.\t4\t2\t3\t0\n")
        eqtl = root / "eqtl.tsv.gz"
        run("eqtl", "--geometry", geom, "--input", pvalues, "--mode", "allpairs",
            "--tissue", "Whole_Blood", "--output", eqtl)
        self.assertEqual(len(pd.read_csv(eqtl, sep="\t")), 16)

        def make_features(cell, p300):
            output = root / f"{cell}.tsv.gz"
            extra = ("--enhancer-p300", histone) if p300 else ()
            run("features", "--geometry", geom, "--eqtl", eqtl, "--cell", cell,
                "--enhancer-h3k27ac-high", high_enh, "--enhancer-h3k4me1", histone,
                "--promoter-h3k4me3-high", high_prom, "--promoter-h3k27ac", prom,
                "--output", output, *extra)
            raw = pd.read_csv(output, sep="\t")
            self.assertEqual(len(raw), 32)
            self.assertEqual(raw["p300"].notna().any(), p300)
            self.assertEqual(int(raw.loc[raw["gene_symbol"] == "GX", "intronic_target"].sum()), 16)
            state = root / f"{cell}.json"
            run("scale", "--input", output, "--output", state)
            return output, state

        train = make_features("K562", True)
        astro = make_features("HCT116", False)

        def original_panel(name, records):
            body = "chrom\tchromStart\tchromEnd\tMeasuredGeneSymbol\tCellType\tRegulated\tSignificant\tReference\n"
            for n, cell, label in records:
                start, end, _ = enhancers[n] if n < len(enhancers) else (9000, 9050, "")
                body += f"chr1\t{start}\t{end}\tGX\t{cell}\t{str(label).upper()}\tTRUE\ttoy only\n"
            return file(name, body)

        train_src = original_panel("toy_train.tsv", [(n, "K562", n in {0, 2, 5, 8}) for n in range(10)]
                                   + [(0, "K562", True), (8, "K562", False)])
        heldout_src = original_panel("toy_heldout.tsv", [
            (0, "K562", True), (10, "K562", True), (11, "K562", False),
            (12, "HCT116", True), (13, "HCT116", False), (90, "HCT116", True),
        ])

        def match(source, role):
            normalized = root / f"{role}.tsv"
            with self.assertRaisesRegex(ValueError, "release publishes"):
                normalize_benchmark(source, role, normalized)
            # The public command always checks the real release row counts.
            normalize_benchmark(source, role, normalized, verify_counts=False)
            matched = root / f"{role}_matches.tsv"
            run("match", "--geometry", geom, "--labels", normalized, "--output", matched)
            return matched

        training = match(train_src, "train")
        heldout = match(heldout_src, "heldout")
        for mode in ("knn", "anova"):
            out = root / mode
            with self.assertRaisesRegex(ValueError, "only train"):
                run("fit", "--matches", heldout, "--features", train[0], "--scale", train[1],
                    "--model", mode, "--out-dir", out)
            report = run("fit", "--matches", training, "--features", train[0], "--scale", train[1],
                         "--model", mode, "--out-dir", out)
            self.assertEqual(report["used_rows"], 9)
            self.assertEqual(report["used_positives"], 3)
            self.assertEqual(report["fit_status_counts"]["duplicate_candidate"], 1)
            self.assertEqual(report["fit_status_counts"]["conflicting_candidate_labels"], 2)
            inputs = ["--cell-input", "K562", *train]
            if mode == "anova":
                inputs.extend(("--cell-input", "HCT116", *astro))
            metrics = run("evaluate", "--matches", heldout, "--fit-dir", out, "--out-dir",
                          root / f"{mode}_test", "--threshold", "0.5", *inputs)
            self.assertEqual(metrics["excluded_training_candidate_overlaps"], 1)
            self.assertEqual(metrics["by_cell"]["K562"]["scored_pairs"], 2)
            self.assertEqual(read_json(root / f"{mode}_test" / "metrics.json"), metrics)
            if mode == "anova":
                self.assertEqual(metrics["by_cell"]["HCT116"]["positive_coverage"], 0.5)
            else:
                self.assertEqual(metrics["cells_without_inputs"], ["HCT116"])
            scores = root / f"{mode}_scores.tsv.gz"
            run("score", "--features", train[0], "--scale", train[1], "--fit-dir", out, "--output", scores)
            self.assertEqual(len(pd.read_csv(scores, sep="\t")), 32)


if __name__ == "__main__":
    unittest.main()
