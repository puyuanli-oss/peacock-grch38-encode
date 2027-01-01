# PEACOCK GRCh38 update

This package rebuilds PEACOCK's candidate intervals and features in GRCh38, uses the published ENCODE-rE2G experimental labels for a new fit, and preserves Caitlin Mills's two classifier specifications. Run the commands below from the extracted ZIP root.

## Inputs

| Input | Expected contents |
|---|---|
| PEREGRINE GRCh38 enhancer catalog | Headerless BED4 with chromosome, zero-based start, exclusive end and unique enhancer ID. Legacy IDs can remain as identifiers if their intervals were lifted over. |
| [GENCODE release 47](https://www.gencodegenes.org/human/release_47.html) | GRCh38 GTF with gene and exon annotations. Release 47 matches GTEx V11. By default, candidates use protein-coding genes on primary chromosomes. Use `--gene-allowlist` with one Ensembl gene ID per line to restrict the set to the genes in your PANTHER mapping. |
| [UCSC GRCh38 chromosome sizes](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.chrom.sizes) | Headerless chromosome and length table with `chr` prefixes. The geometry builder checks the build declaration and chromosome lengths. |
| ENCODE GRCh38 marks for each scoring cell | High enhancer H3K27ac and high promoter H3K4me3 as prefiltered BED. H3K4me1, promoter H3K27ac, and optional P300 as narrowPeak with signal in field 7. Use `--legacy-state-colors` only for BED9 tracks encoded with the original high-state RGB values `255,205,0` and `255,0,0`. |
| [GTEx V11 cis-eQTL](https://gtexportal.org/home/downloads/adult-gtex) | Local tissue-specific all-pairs TSV, TSV.GZ or Parquet. Fields are `variant_id`, `gene_id` or `phenotype_id`, `pval_nominal` and `slope`. Variant IDs must end in `_b38`. |
| ENCODE-rE2G experimental labels | The two pinned `v1.0.0` GRCh38 files below. They are downloaded separately. |

Whole Blood is the original GTEx proxy for K562. Colon Transverse is the original proxy for HCT116. Use the `eqtl` command to record your chosen proxy for each other context. Cells without the required tracks or eQTL proxy can be omitted. The evaluation report lists those cells. Use the ANOVA model in cells missing P300.

## Install and acquire experimental labels

~~~bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m peacock_grch38 fetch-labels --data-dir data/encode
~~~

Python 3.11 or newer is required. The command validates published row counts, class counts and cell names, records SHA-256 digests, and writes `train.tsv` and `heldout.tsv`. The execution workspace blocked the upstream binary downloads. Use the acquisition command on CARC or place the two files below in `data/encode/` under their listed filenames. With both files present, the command works offline.

| Split | Experimental observations | Published release file |
|---|---:|---|
| K562 training | 10,356 tests, 471 positives | [EPCrisprBenchmark_combined_data.training_K562.GRCh38.tsv.gz](https://github.com/EngreitzLab/CRISPR_comparison/blob/v1.0.0/resources/crispr_data/EPCrisprBenchmark_combined_data.training_K562.GRCh38.tsv.gz) |
| Five-cell held-out evaluation | 4,405 tests, 190 positives | [EPCrisprBenchmark_combined_data.heldout_5_cell_types.GRCh38.tsv.gz](https://github.com/EngreitzLab/CRISPR_comparison/blob/v1.0.0/resources/crispr_data/EPCrisprBenchmark_combined_data.heldout_5_cell_types.GRCh38.tsv.gz) |

A single local file can be imported with `normalize-labels --role train|heldout --input SOURCE --output OUTPUT`. The author-defined `Regulated` field determines the label. The normalized TSV retains the original columns. `--column-map` accepts a JSON object mapping normalized fields to exact source column names for an independently verified release export. See the [publication's methods and data availability](https://doi.org/10.1038/s41586-026-10781-4).

## Build the GRCh38 feature tables

The examples use input files placed in `inputs/`. Build one geometry and use it for every cell. Keep the generated JSON metadata beside its TSV.

~~~bash
python -m peacock_grch38 geometry \
  --enhancers inputs/peregrine.grch38.bed --gtf inputs/gencode.v47.annotation.gtf.gz \
  --chrom-sizes inputs/hg38.chrom.sizes --out-dir work/geometry

python -m peacock_grch38 eqtl --geometry work/geometry \
  --tissue Whole_Blood --mode allpairs --input inputs/gtex/Whole_Blood.*.allpairs.txt.gz \
  --output work/K562.eqtl.tsv.gz

python -m peacock_grch38 features --geometry work/geometry --cell K562 \
  --eqtl work/K562.eqtl.tsv.gz \
  --enhancer-h3k27ac-high inputs/K562/enhancer_H3K27ac_high.bed.gz \
  --enhancer-h3k4me1 inputs/K562/H3K4me1.narrowPeak.gz \
  --promoter-h3k4me3-high inputs/K562/promoter_H3K4me3_high.bed.gz \
  --promoter-h3k27ac inputs/K562/promoter_H3K27ac.narrowPeak.gz \
  --enhancer-p300 inputs/K562/P300.narrowPeak.gz \
  --output work/K562.features.tsv.gz

python -m peacock_grch38 scale --input work/K562.features.tsv.gz --output work/K562.scale.json
~~~

GTEx V11 all-pairs is the closest match to the original eQTL inputs. GTEx publishes it in an AnVIL requester-pays bucket. This package processes local input files. If you use the public significant-pair files, pass `--mode significant-only` for every cell and refit on those features. This changes the feature distribution. Supply files from one tissue per `eqtl` invocation.

The two eQTL features are `sqrt(mean(-log(p_nominal)))` and `mean(abs(slope))` for variants whose GRCh38 POS anchor falls inside the enhancer and outside all exons of the target gene. A p-value of zero is floored at 1e-300 for the logarithm.

## Fit, evaluate and score

~~~bash
python -m peacock_grch38 match --geometry work/geometry --labels data/encode/train.tsv \
  --output work/train.matches.tsv.gz
python -m peacock_grch38 match --geometry work/geometry --labels data/encode/heldout.tsv \
  --output work/heldout.matches.tsv.gz

python -m peacock_grch38 fit --model knn --matches work/train.matches.tsv.gz \
  --features work/K562.features.tsv.gz --scale work/K562.scale.json --out-dir work/fit_knn

python -m peacock_grch38 fit --model anova --matches work/train.matches.tsv.gz \
  --features work/K562.features.tsv.gz --scale work/K562.scale.json --out-dir work/fit_anova

python -m peacock_grch38 evaluate --matches work/heldout.matches.tsv.gz \
  --fit-dir work/fit_knn --cell-input K562 work/K562.features.tsv.gz work/K562.scale.json \
  --out-dir work/eval_knn

python -m peacock_grch38 score --fit-dir work/fit_knn \
  --features work/K562.features.tsv.gz --scale work/K562.scale.json \
  --output work/K562.scored.tsv.gz
~~~

The evaluation example covers only the K562 portion of the held-out table. Repeat `eqtl`, `features` and `scale` for other cells, then add a `--cell-input CELL FEATURES SCALE` argument per cell. Use `--fit-dir work/fit_anova` for evaluation sets including cells without P300. Scores rank candidates within each cell. Use per-cell metrics as the primary results. `--threshold` optionally records precision and recall at a predeclared score cutoff.

`match` resolves the measured target gene to the GRCh38 annotation and uses enhancer overlap for that same gene. The default is 33% overlap of either interval, following the original curation threshold. When several candidates qualify, it prioritizes the smaller of the two reciprocal overlap fractions, then the number of overlapping bases, then the enhancer ID. Label and score play no role. An optional `--gene-aliases` TSV with headers `gene_symbol` and `gene_id` supports confirmed aliases.

`fit` accepts only K562 rows marked `train`. Repeated candidate pairs are collapsed and training pairs with conflicting labels are excluded and reported. `evaluate` uses only held-out rows and excludes any candidate enhancer–gene ID pair used for fitting, including cases where different experimental intervals mapped to the same candidate. The output preserves the source row and exclusion reason. It reports positive coverage, average precision, ROC AUC and trapezoidal PR AUC on the full eligible panel and on matched rows. Unmatched observations in supplied cells remain in the full-panel denominator and receive a zero score there.

## Mapping to the original archive

| Original file or stage | Updated implementation |
|---|---|
| Split enhancer files, gene BEDs and `cislinks/` | Rebuilds GRCh38 ±1 Mb TSS candidates and strand-aware upstream windows. Computes nearest-gene ties against gene bodies and target-intronic status at 33% enhancer overlap. |
| `traintestsets` | The pinned ENCODE experimental training and test splits with standardized fields and a candidate match audit. |
| `features_pipeline/` BEDTools, Perl and R | Recreates peak and GTEx features. Peak support requires 50% overlap of either interval. Uses maximum H3K4me1 and P300 signal for multiple qualifying peaks, replacing original order-dependent selection. Promoter H3K27ac averages distinct qualifying signals. The upstream promoter windows follow the archived BED geometry. |
| Prepared R feature matrix | Continuous moments are estimated across the full cell candidate universe. Binary predictors stay 0/1, and eight interaction features multiply the prepared main effects. |
| `scoring/PEACOCK.R` and RData learners | Weighted 7-nearest-neighbor fit and no-P300 ANOVA-kernel SVM fit on ENCODE K562. This Python port preserves the model specifications. Neighbor ties and SVM probability calibration can differ from R. |

Genome-wide scoring and feature generation are batch jobs. Use local scratch for SQLite intermediates and allow memory for the ANOVA training kernel, which can approach 1 GB before solver overhead on the full training panel. Load model pickle files only from a trusted fit.

The integration test uses synthetic labels and feature inputs to exercise data acquisition interfaces, geometry, eQTL processing, feature generation, training, evaluation and scoring. It does not estimate biological performance.

~~~bash
python -m unittest discover -s tests -p 'smoke_test.py' -v
~~~
