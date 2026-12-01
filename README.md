# barfight

![Barfight logo](Logo.jpeg)

A reproducible **Snakemake** workflow for quantifying barcode contamination, crosstalk, and chimeric reads in Oxford Nanopore Technologies (ONT) multiplexed sequencing data (`SQK-RBK114-96`).

`barfight` compares two independent demultiplexers (**Dorado** and **Barbell**), partitions 100% of input reads into three disjoint FASTQ bins, verifies that debarcoded agreed reads are free of residual rapid-flank adapters using `sassy-rs`, builds per-barcode **Deacon** minimizer indexes, measures background sequence homology across barcodes, and screens conflicting/mixed reads against every index to attribute their true biological sample of origin.

---

## Methodology & Workflow DAG

```mermaid
flowchart TD
    raw(["Basecalled FASTQ (raw)"]) --> dorado["dorado_demux<br/>(trimmed FASTQs + sequencing_summary.txt)"]
    raw --> b_anno["barbell_annotate<br/>(anno.tsv)"]
    b_anno --> b_filt["barbell_filter + inspect<br/>(filtered.tsv, inspect.txt)"]
    b_filt --> b_trim["barbell_trim<br/>(trimmed FASTQs)"]
    raw --> b_trim

    dorado --> reconcile["checkpoint reconcile_calls<br/>(3-bin master join)"]
    b_anno --> reconcile
    b_filt --> reconcile

    reconcile --> agreed(["Bin 1: agreed_ids/{bc}.txt"])
    reconcile --> conflict(["Bin 2: conflict_ids.txt"])
    reconcile --> both_uncl(["Bin 3: both_unclassified_ids.txt"])

    dorado --> seqtk_db["extract_debarcoded_fastq<br/>(seqtk subseq)"]
    agreed --> seqtk_db
    seqtk_db --> dbfq(["dbfq/{bc}.fastq"])
    dbfq --> qc["verify_debarcoded_clean<br/>(sassy-rs rapid-flank QC)"]

    dbfq --> deacon_idx["deacon_build_index"]
    deacon_idx --> idxpass[("deacon/indexes/{bc}.idx")]

    raw --> seqtk_bad["extract_bad_fastq<br/>(seqtk subseq)"]
    conflict --> seqtk_bad
    seqtk_bad --> badfq(["bad/bad_barcode.fastq"])

    raw --> seqtk_uncl["extract_both_unclassified_fastq<br/>(seqtk subseq)"]
    both_uncl --> seqtk_uncl
    seqtk_uncl --> uncl_fq(["unclassified/both_unclassified.fastq<br/>(archived; not screened further)"])

    badfq --> deacon_screen["deacon_screen_bad<br/>(deacon filter retain mode)"]
    idxpass --> deacon_screen

    dbfq --> subsample["deacon_subsample_baseline<br/>(seqtk sample)"]
    subsample --> baseline["deacon_baseline_cross_check<br/>(all-vs-all baseline_similarity.tsv)"]
    idxpass --> baseline

    deacon_screen --> quantify["quantify_contamination"]
    baseline --> quantify
    qc --> quantify
    reconcile --> quantify
```

### Three-Bin Partitioning
1. **Bin 1 — Agreed (`dbfq/{bc}.fastq`)**: Reads where Dorado and Barbell agree on a single clean barcode (`barbell_status == clean_single`). Extracted from Dorado's trimmed FASTQs via `seqtk subseq` for barcodes with `>= min_agreed_reads`, checked for residual rapid-flank adapters, and indexed per barcode with Deacon.
2. **Bin 2 — Conflicting / Mixed (`bad/bad_barcode.fastq`)**: Reads where Dorado and Barbell disagree (`conflict_different_barcode`, `conflict_dorado_only`, `conflict_barbell_only`) or Barbell detects multiple/tandem constructs (`mixed_or_chimeric`). Extracted from raw FASTQ and screened against every active Deacon index.
3. **Bin 3 — Both Unclassified (`unclassified/both_unclassified.fastq`)**: Reads called `unclassified` by both Dorado and Barbell. Extracted from raw FASTQ for archival completeness and not screened further.

---

## Setup

### 1. Conda Environment (`barfight`)

Create or update the `barfight` conda environment from `env.yaml`:

```bash
conda env create -f env.yaml
# Or with mamba:
mamba env create -f env.yaml
```

Key dependencies pinned in `env.yaml`:
- `python>=3.10`, `snakemake>=8`
- `barbell>=0.4.0,<0.5`, `deacon`, `seqtk`
- `pandas`, `matplotlib`, `biopython`, `pyyaml`, `pytest`, `jupyter`
- `sassy-rs` (installed via `pip` for rapid-flank QC in `verify_debarcoded.py`)

Verify the tools inside `barfight`:

```bash
conda run -n barfight snakemake --version
conda run -n barfight barbell --version
conda run -n barfight deacon --version
conda run -n barfight seqtk 2>&1 | head -n 5
conda run -n barfight pytest --version
```

### 2. Dorado Binary Configuration

`barfight` uses an external ONT Dorado binary (tested with Dorado `2.2.0`). Set `dorado.bin` in `config/config.yaml` (or `config/test_10k.yaml`, or override on the command line):

```yaml
dorado:
  bin: "~/dorado-2.2.0-linux-x64/bin/dorado"
  threads: 8
  extra_args: ""
```

Tilde (`~`) paths are expanded automatically by `workflow/Snakefile` and validated before execution. Note that `dorado demux` runs **with trimming enabled** (without `--no-trim`) so that per-barcode FASTQs used for Deacon indexing are already debarcoded.

---

## Running the Workflow

### 10,000-Read Test Dataset (`first_10000_reads.fastq`)

Dry-run first:

```bash
conda run -n barfight snakemake --cores 8 --configfile config/test_10k.yaml -n
```

Execute end-to-end:

```bash
conda run -n barfight snakemake --cores 8 --configfile config/test_10k.yaml
```

Verify idempotency (should report `"Nothing to be done."`):

```bash
conda run -n barfight snakemake --cores 8 --configfile config/test_10k.yaml -n
```

### 20,000-Read Test Dataset (`first_20000_reads.fastq`)

The included [config/test_20k.yaml](config/test_20k.yaml) profile keeps the 20k
results separate from the 10k test output:

```bash
conda run -n barfight snakemake --cores 8 --configfile config/test_20k.yaml -n
conda run -n barfight snakemake --cores 8 --configfile config/test_20k.yaml
```

Results are written to `results/test_20k`. To use a custom profile, copy
`config/test_20k.yaml` and change `input_fastq`, `outdir`, and `run_name`.

### Interactive Results Visualization

Open the results notebook after the workflow finishes:

```bash
conda run -n barfight jupyter lab analysis/visualize_results.ipynb
```

The notebook defaults to `results/test_20k` and falls back to
`results/test_10k` if the 20k run is not present. To select another completed
run:

```bash
BARFIGHT_RESULTS_DIR=results/my_run \
  conda run -n barfight jupyter lab analysis/visualize_results.ipynb
```

It visualizes the three-bin partition, per-barcode contamination rates,
attribution verdicts, residual-adapter QC, Dorado and Barbell contamination
matrices, and baseline biological-similarity measurements.

### Production Runs

Override input FASTQ, output directory, and run name via `--config` or a custom config YAML:

```bash
conda run -n barfight snakemake --cores 16 \
  --configfile config/config.yaml \
  --config \
    run_name=my_run \
    input_fastq=/path/to/basecalled_reads.fastq.gz \
    outdir=results/my_run \
    reconcile='{"min_agreed_reads": 100}'
```

### Running Tests

```bash
conda run -n barfight pytest -v tests/
```

---

## Configuration Reference (`config/config.yaml`)

| Key | Type | Default | Description |
|---|---|---|---|
| `run_name` | `str` | `"test_10k"` | Label for the sequencing run. Use a distinct value per profile. |
| `input_fastq` | `str` | `"first_10000_reads.fastq"` | Path to raw basecalled `.fastq` or `.fastq.gz` reads. |
| `outdir` | `str` | `"results/test_10k"` | Root output directory; keep this distinct for parallel runs. |
| `kit` | `str` | `"SQK-RBK114-96"` | ONT barcoding kit passed to Dorado and Barbell. |
| `dorado.bin` | `str` | `"~/dorado-2.2.0-linux-x64/bin/dorado"` | Path or executable name for Dorado (`~` expanded). |
| `dorado.threads` | `int` | `8` | Threads allocated to `dorado demux`. |
| `dorado.extra_args` | `str` | `""` | Additional CLI flags forwarded to `dorado demux`. |
| `barbell.threads` | `int` | `8` | Threads allocated to `barbell annotate`. |
| `barbell.filter_file` | `str` | `"config/barbell_filters/SQK-RBK114-96.txt"` | Filter pattern file passed to `barbell filter`. |
| `barbell.annotate_extra_args` | `str` | `""` | Additional CLI flags for `barbell annotate`. |
| `barbell.filter_extra_args` | `str` | `""` | Additional CLI flags for `barbell filter`. |
| `barbell.trim_extra_args` | `str` | `""` | Additional CLI flags for `barbell trim`. |
| `reconcile.min_agreed_reads` | `int` | `5` | Minimum Bin-1 agreed reads required to activate a barcode for Deacon indexing (raise to e.g. `100` for full runs). |
| `reconcile.max_residual_adapter_rate` | `float` | `0.01` | Maximum allowed overall residual rapid-flank hit fraction in `dbfq/*.fastq` before QC fails. |
| `deacon.k` | `int` | `31` | Deacon minimizer k-mer length. |
| `deacon.w` | `int` | `15` | Deacon minimizer window size. |
| `deacon.abs_threshold` | `int` | `2` | Minimum distinct minimizer hits (`-a`) required for a Deacon match. |
| `deacon.rel_threshold` | `float` | `0.01` | Minimum relative minimizer hit fraction (`-r`) required for a Deacon match. |
| `deacon.threads` | `int` | `4` | Threads per Deacon indexing/filtering job and worker pool size for baseline cross-check. |
| `deacon.run_baseline_cross_check` | `bool` | `true` | Whether to run subsampled all-vs-all baseline homology screening. |
| `deacon.baseline_subsample_reads` | `int` | `500` | Maximum agreed reads subsampled per barcode via `seqtk sample`. |
| `deacon.baseline_seed` | `int` | `42` | Random seed passed to `seqtk sample -s`. |
| `deacon.baseline_warn_rate` | `float` | `0.05` | Off-diagonal baseline match rate above which `(called, matched)` pairs are flagged as homologous (`baseline_homologous_pair = True`). |

---

## Output Files (`{outdir}/`)

### Demultiplexing
- **`dorado/sequencing_summary.txt`**: Per-read Dorado 2.2.0 summary TSV containing `read_id`, `barcode_arrangement`, `alias`, `sequence_length_template`, and barcode alignment scores.
- **`dorado/**/fastq_pass/{bc}/*.fastq`**: Dorado-trimmed per-barcode FASTQ files used as the source for Bin 1 (`dbfq/`).
- **`barbell/anno.tsv`**: 15-column raw Barbell annotations (`Ftag`, `Fflank`, `BCxx`/`RBKxx`/`flank` labels, flank/barcode edit costs).
- **`barbell/inspect.txt`**: Pattern summary from `barbell inspect -i anno.tsv`.
- **`barbell/filtered.tsv`**: Filtered Barbell read calls produced by `barbell filter`.
- **`barbell/trimmed/`**: Trimmed per-barcode FASTQs produced by `barbell trim`.

### Reconciliation & 3-Bin Extraction
- **`reconcile/read_calls.tsv`**: Master left-join across 100% of input FASTQ reads with `dorado_call`, `barbell_call`, `barbell_status`, `category`, `bin` (`bin1_agreed`, `bin2_conflict`, `bin3_both_unclassified`), and `below_min_agreed_reads`.
- **`reconcile/reconcile_summary.tsv`**: Read counts and fractions grouped by `bin` and `category`.
- **`reconcile/dorado_vs_barbell_matrix.tsv`**: Raw cross-tabulation of Dorado vs. Barbell calls.
- **`reconcile/active_barcodes.txt`**: Sorted list of canonical `barcodeXX` labels meeting `min_agreed_reads`.
- **`reconcile/agreed_ids/{bc}.txt`**, **`reconcile/conflict_ids.txt`**, **`reconcile/both_unclassified_ids.txt`**: Disjoint bare `read_id` lists for the three FASTQ bins.
- **`dbfq/{bc}.fastq`**: Bin-1 Dorado-trimmed agreed reads per active barcode.
- **`bad/bad_barcode.fastq`**: Bin-2 conflicting/mixed reads extracted from raw FASTQ.
- **`unclassified/both_unclassified.fastq`**: Bin-3 both-unclassified reads extracted from raw FASTQ (archived).
- **`qc/residual_adapter_check.tsv`**: Per-barcode and `TOTAL` residual `SQK-RBK114-96` 50 bp rapid-flank hit rates in `dbfq/` measured via `sassy-rs`.

### Deacon Indexing, Baseline & Screening
- **`deacon/indexes/{bc}.idx`**: Per-barcode Deacon minimizer indexes built from `dbfq/{bc}.fastq`.
- **`deacon/baseline_subsamples/{src_bc}.fastq`**: Deterministic `seqtk sample` subsets of `dbfq/`.
- **`deacon/baseline_similarity.tsv`**: All-vs-all baseline match rates (`src_barcode`, `target_barcode`, `n_queried`, `n_matched`, `match_rate`). Diagonal values (~`1.0`) validate index sensitivity; off-diagonal values identify shared biological sequence between samples.
- **`deacon/hits/{bc}.matched_ids.txt`** & **`deacon/hits/{bc}.summary.json`**: Read IDs from `bad/bad_barcode.fastq` retained by each barcode index and corresponding Deacon filter summaries.

### Contamination Quantification (`quantify/`)
- **`quantify/per_read_contamination.tsv`**: One row per Bin-2 read with tool calls, conflict category, `matched_barcodes`, `n_matched_barcodes`, `baseline_homologous_pair`, and `verdict` (`matches_dorado_only`, `matches_barbell_only`, `matches_other_barcode`, `multi_barcode_match`, or `unmatched`).
- **`quantify/barcode_contamination_summary.tsv`**: Side-by-side per-barcode Dorado vs. Barbell summary (`agreed_reads`, `*_total_assigned`, `*_discordant_reads`, `*_confirmed_contaminants`, `*_confirmed_contaminants_non_homologous`, `*_contamination_rate`).
- **`quantify/contamination_matrix_dorado.tsv`** & **`quantify/contamination_matrix_barbell.tsv`**: Discordant read count matrices (`called_barcode` × `active_barcodes` + `multi_match` + `unmatched`), conserving total Bin-2 read counts.
- **`quantify/run_summary.json`**: Headline JSON summary including total reads, 3-bin counts/fractions, conflict and verdict breakdowns, overall Dorado vs. Barbell contamination rates, baseline min/mean self-match and max off-diagonal similarity, and residual adapter QC pass status.

---

## Adapter Identification Notebook & References

The `adapter_identification/` directory contains exploratory notebooks and ligation reference files (`pixi run jupyter lab` or `conda run -n barfight jupyter lab`).

Relevant tools & literature:
- [barbell](https://github.com/rickbeeloo/barbell)
- [deacon](https://github.com/bede/deacon)
- [sassy](https://github.com/RagnarGrootKoerkamp/sassy) ([Sassy paper](https://academic.oup.com/bioinformatics/article/42/5/btag244/8691840))
- [Deacon paper](https://www.biorxiv.org/content/10.1101/2025.06.09.658732v1.full)
- [Barcode Crosstalk in ONT Multiplex Sequencing: Quantification and Mitigation Strategies](https://www.biorxiv.org/content/10.64898/2026.03.27.714689v1.full)
