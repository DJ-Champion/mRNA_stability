# mRNA Stability Pipeline

Staged pipeline for extracting transcript regions, running structure-prediction
tools (RNAfold and friends), and preparing per-region tables for downstream
half-life analysis.

## Pipeline shape

    01_extract.py     -> runs/<dataset>/extracted_regions/{extracted_<region>.fa,
                                                           manifest.tsv,
                                                           canonical.gff}
    01b_metrics.py    -> runs/<dataset>/metrics/<metric>.tsv
    01c_family.py     -> runs/_cohorts/<cohort>/family/<search_hash>/family.tsv
    02_stratify.sh    -> runs/<dataset>/lists/{tier_<n>/, tier_<n>.txt, .lengths.tsv}
    03_calibrate.sh   -> runs/<dataset>/<tool>/calibration/<timestamp>/recommendations.tsv
    04_submit.sh      -> SLURM array per tier, calibrated resources
    05_collate.sh     -> runs/<dataset>/<tool>/combined.tsv

`canonical.gff` is a kept artefact of `01_extract.py`: a filtered GFF
containing one transcript per gene (the same transcripts whose sequences end
up in the FASTAs). Metric plugins consume it directly.

Four independent axes:

- **Dataset** = (genome, GFF, gene list, region selection). Defined in
  `configs/datasets/<name>.yaml`.
- **Tool** = (worker, parameters, output schema). Defined in
  `configs/tools/<name>.sh` plus `tools/<name>/`.
- **Cohort** = a set of datasets (1..n species) pooled for family
  clustering. Defined in `configs/cohorts/<name>.yaml`.
- **Cluster** = SLURM partition, concurrency, etc. Defined in
  `configs/cluster.sh` (machine-level).

Each pipeline step takes `--dataset` and (where applicable) `--tool`. Outputs
land under `runs/<dataset>/[<tool>/]` so multiple datasets and tools coexist
without collision.

## Metrics

Lightweight per-transcript features that don't need SLURM. Computed by
`bin/01b_metrics.py`, which dispatches to plugin modules under `metrics/`.

    ./bin/01b_metrics.py -d my_dataset                # run all enabled metrics
    ./bin/01b_metrics.py -d my_dataset -m junctions   # one metric only
    ./bin/01b_metrics.py -d my_dataset --force        # recompute from scratch
    ./bin/01b_metrics.py --list-plugins               # show discovered plugins

Outputs land at `runs/<dataset>/metrics/<plugin>.tsv`, joinable to
`manifest.tsv` on `transcript_id` and across metrics on `gene_id` /
`transcript_id`. See `METRICS.md` for column-level documentation, gotchas,
and join conventions for each plugin.

Currently implemented:

| plugin | output format | what it measures |
|---|---|---|
| `junctions` | wide | exon-junction counts per region; spliced distances from start / stop codons to nearest junctions |
| `architecture` | wide | exon counts and length stats (first / last / internal mean / median / SD); intron length stats |
| `sequence_basic` | long (one row per transcript per region) | length, base composition, GC content, GC / AT skew, purine and amino ratios |
| `stopfree` | long (one row per transcript per region) | longest stop-codon-free span across 3 forward frames by default, or all 6 frames if configured |
| `nmd_fragility_core` | wide | NMD-tripwire density in the core regions of internal exons (per-exon 50 nt exclusion rule) |
| `nmd_fragility_full` | wide | NMD-tripwire density across the full NMD-competent CDS prefix (last junction > 50 nt rule) |
| `nmd_fragility_window` | wide | NMD-tripwire density in a configurable junction-anchored upstream window |
| `uorf` | wide | classical and overlapping uORF counts, length stats, intercistronic distances |
| `codon_junction` | wide | CDS codon-boundary (P3-A1) dinucleotide frequencies and junction-adapted odds ratios; codon pair bias proxy |
| `dinucleotides` | long (one row per transcript per region) | whole-sequence dinucleotide counts, densities and Burge odds ratios (mRNA, CDS, 5'UTR, 3'UTR) |
| `gc_by_position` | wide | GC content at CDS codon positions 1, 2, 3 (GC1 / GC2 / GC3) |

For planned metrics (`kozak`, `stop_context`, `utr3_motifs`) and metrics explicitly out of scope (CAI / CSC, miRNA
seeds, Nc), see `PLANNED_METRICS.md`.

## Family clustering

Groups genes into sequence families so that downstream cross-validation can
hold every member of a family inside one fold. Without this, a paralogue in
the training set and its twin in the test set inflate the performance
estimate.

    ./bin/01c_family.py --cohort human_only          # translate, search, cluster
    ./bin/01c_family.py -c human_only --recluster    # re-threshold, reuse search
    ./bin/01c_family.py --list-cohorts

Runs on the head node — a ~19k-protein all-vs-all takes minutes, so no SLURM.
Translates CDS to protein with `seqkit`, runs one permissive all-vs-all
`mmseqs` search, then takes connected components of the filtered similarity
graph at several stringencies. Output is one row per gene with a family label
per level:

    runs/_cohorts/<cohort>/family/<search_hash>/family.tsv

Joinable to `manifest.tsv` and the metric tables on `gene_id`. A cohort may
pool several species; orthologues merging into one family is intended, since
training on the mouse copy and testing on the human one is leakage.

The search and the clustering are deliberately decoupled: one expensive search
produces a kept alignment table, and every threshold level is a cheap
re-derivation from it (`--recluster`). `family_qc.tsv` reports the family-size
distribution per level, and the run recommends a blocking level from it.

Families also absorb a second edge source: genes whose **exons overlap in the
genome** are transcribed from the same DNA, so their features are related
whether or not the genes are homologous. Those pairs are read from
`canonical.gff` and merged into the same families (`locus_overlap_pairs.tsv`).

### Auditing the blocking

Families are built from protein similarity, which captures CDS relatedness but
says nothing directly about UTRs — where much of the stability signal lives.
`01d_family_audit.py` measures that residual:

    ./bin/01d_family_audit.py --cohort human_only --level medium

For each gene and region it finds the most similar gene in a *different*
family: the pairs that can land on opposite sides of a split. Split-agnostic,
so one run covers k-fold and holdout alike. Results land under
`<family_dir>/audit/<level>/`, with `audit_pairs.tsv` naming the offenders.

See `FAMILY_CLUSTERING.md` for the full specification, the choice of
normalised bitscore, and the downstream R recipe for blocked group k-fold.

### Configuring metrics

In the dataset YAML, enable plugins under a `metrics:` block:

    species: human            # selects data/references/<species>/

    metrics:
      junctions:
        enabled: true
      architecture:
        enabled: true
      sequence_basic:
        enabled: true
        # Optional per-plugin config. See METRICS.md for the full list.
        # regions: [mRNA, CDS, 5UTR, 3UTR]   # explicit override of auto-discovery
        # skip_regions: [tail_region]        # additional skips beyond defaults
      stopfree:
        enabled: true
        # Optional: regions: [mRNA, CDS, 5UTR, 3UTR]
        # Optional: forward_only: true         # false scans all 6 frames

    # Optional: shared registry of paths to species-specific reference tables.
    # Keys are plugin-defined; consult each plugin's docstring (or METRICS.md)
    # for the keys it expects. Paths resolve relative to project root unless
    # absolute. Plugins that require a missing key will fail loudly at run time.
    references: {}
      # Example:
      # some_table: data/references/human/some_table.tsv

### Adding a new metric

Three things, mirroring the tools framework:

**1. `metrics/<name>.py`** — the plugin module:

    """metrics/foo.py — short description of what's measured."""
    from pathlib import Path
    from typing import Iterable

    OUTPUT_FILENAME = 'foo.tsv'

    def get_input_paths(paths, metric_config) -> Iterable[Path]:
        """Files this metric reads (used for staleness checking)."""
        return [paths.manifest_tsv,
                paths.extract_dir / 'extracted_CDS.fa']

    def compute(paths, metric_config, output_path: Path) -> None:
        """Read inputs, write output_path."""
        ...

If the plugin reads `canonical.gff`, import shared helpers from `lib.gff`
(ID normalisation, gffutils DB open-or-build, transcript index, manifest
reader). See `metrics/junctions.py` or `metrics/architecture.py` for usage.

**2. `configs/datasets/<dataset>.yaml`** — enable it:

    metrics:
      foo:
        enabled: true

**3. (Optional) `data/references/<species>/<file>`** — if the metric needs
species-specific tables, document the YAML keys it expects in its docstring,
populate `references:` in the dataset YAML, and read them in `compute`.

That's it. The orchestrator handles staleness checking, dispatch, error
reporting, and idempotency.

## Quick start

    # 1. Create configs/datasets/my_dataset.yaml from configs/datasets/example.yaml.

    # 2. Extract regions
    ./bin/01_extract.py -d my_dataset

    # 3. (Optional) Compute lightweight per-transcript metrics
    ./bin/01b_metrics.py -d my_dataset

    # 4. Stratify by length (shared across tools)
    ./bin/02_stratify.sh -d my_dataset

    # 5. Calibrate (run on a compute node — fast now, MFE-only sampling for RNAfold)
    srun --pty -p aoraki --time=00:10:00 -c 1 --mem=4G bash -c \
        './bin/03_calibrate.sh -d my_dataset -t rnafold'

    # Optional: verify extrapolation accuracy on one full sample per tier
    ./bin/03_calibrate.sh -d my_dataset -t rnafold --verify

    # 6. Submit (uses calibration recommendations)
    ./bin/04_submit.sh -d my_dataset -t rnafold

    # 7. Resume any incomplete sequences
    ./bin/find_missing.sh -d my_dataset -t rnafold > /tmp/redo.txt
    ./bin/04_submit.sh -d my_dataset -t rnafold --list /tmp/redo.txt

    # 8. Collate
    ./bin/05_collate.sh -d my_dataset -t rnafold

The `-d / -t` flags can be replaced with `DATASET=` and `TOOL=` env vars.

## Directory layout

    configs/
      cluster.sh                     # machine-level: SLURM partition, concurrency, tier bounds
      datasets/
        example.yaml                 # dataset config template
        my_dataset.yaml              # genome + GFF + gene list + region selection
      tools/
        rnafold.sh                   # tool config: binaries, per-tier policy, calib hooks
        rnalfold.sh                  # (when added)
        rnaplfold.sh                 # start-region accessibility (see "RNAplfold" below)
      cohorts/
        example.yaml                 # cohort config template
        <cohort>.yaml                # datasets pooled for family clustering

    lib/
      paths.sh                       # shared arg parser + path resolver (bash side)
      paths.py                       # PathContext + resolve_paths (Python side)
      gff.py                         # shared GFF helpers for metric plugins
                                     #   (ID normalisation, gffutils DB, transcript index)
      family.py                      # clustering helpers (translation cleanup,
                                     #   union-find, normalised bitscore)

    bin/
      01_extract.py                  # dataset-level
      01b_metrics.py                 # dataset-level, plugin dispatcher
      01c_family.py                  # cohort-level, family clustering
      01d_family_audit.py            # cohort-level, nucleotide leakage audit
      02_stratify.sh                 # dataset-level
      03_calibrate.sh                # dataset + tool
      04_submit.sh                   # dataset + tool
      05_collate.sh                  # dataset + tool
      find_missing.sh                # dataset + tool
      migrate_legacy.sh              # one-off: pre-refactor -> new layout

    metrics/                         # plugin modules consumed by 01b_metrics.py
      __init__.py                    # plugin contract documentation
      junctions.py
      architecture.py
      sequence_basic.py
      _nmd_fragility_core.py         # shared core for NMD variants
      nmd_fragility_nearest.py
      nmd_fragility_any.py
      nmd_fragility_distal_window.py
      uorf.py
      codon_junction.py
      dinucleotides.py
      gc_by_position.py

    tools/
      rnafold/
        worker.sh                    # per-sequence work
        collate.py                   # per-tool combiner
      rnalfold/                      # (when added)
        worker.sh
        collate.py
      rnaplfold/
        worker.sh                    # RNAplfold on the full mRNA
        summarize.py                 # slices the _lunp table to the start window
        collate.py                   # reuses the rnalfold collator

    slurm/
      array.sbatch                   # generic launcher

    runs/                            # output, gitignored
      _cohorts/
        <cohort>/family/<search_hash>/   # family.tsv + QC, from 01c_family.py
      <dataset>/
        extracted_regions/           # shared across tools
        metrics/                     # shared across tools
        lists/                       # shared across tools
        <tool>/
          results/  errors/  tmp/  slurm_logs/  raw_shuffles/
          calibration/<timestamp>/   per-tool, no clash with other tools
          combined.tsv               from 05_collate.sh

## Adding a new tool

The whole point of the refactor. Three files:

**1. `configs/tools/foo.sh`** — config + hooks:

    TOOL_NAME=foo
    WORKER_SCRIPT="$PROJECT_ROOT/tools/foo/worker.sh"
    COLLATE_SCRIPT="$PROJECT_ROOT/tools/foo/collate.py"

    : "${FOO_BIN:=/path/to/foo}"
    : "${FOO_WINDOW:=150}"
    PATH="$(dirname "$FOO_BIN"):$PATH"
    export FOO_BIN FOO_WINDOW PATH WORKER_SCRIPT COLLATE_SCRIPT TOOL_NAME

    # OPTIONAL: only if this tool has a per-tier work-scaling parameter.
    # tier_params <tier> -> comma-joined K=V pairs to export to sbatch
    # tier_params() { ... }

    # OPTIONAL: only if calibration can run a cheaper proxy (like RNAfold's
    # MFE-only mode). If absent, calibration runs the worker as-is.
    # calib_params() { echo "FOO_FAST=1"; }
    # predict_wall_s() { local m=$1 t=$2; awk -v m=$m 'BEGIN{print int(m*N)}'; }
    # predict_rss_mb() { echo "$1"; }

**2. `tools/foo/worker.sh`** — process one FASTA. Read `RESULTS_DIR`,
`ERRORS_DIR`, `TMP_DIR`, `TOOL_DIR` from env (set by sourcing `lib/paths.sh`).
Write `$RESULTS_DIR/results_<seqname>.csv` with a header line + data line.

**3. `tools/foo/collate.py`** — combine per-sequence CSVs into one TSV.
Read `RESULTS_DIR`, `MANIFEST_TSV`, `TOOL_DIR` from env. Write to
`$TOOL_DIR/combined.tsv`.

That's it. `02_stratify.sh` is shared, `03_calibrate.sh` and `04_submit.sh`
work for any tool, and `05_collate.sh` dispatches to your collate script.

## Calibration speedup (RNAfold)

RNAfold calibration used to run the full 1000-shuffle pipeline on each sample.
That work is dominated by 1001 RNAfold MFE folds; the shuffles themselves are
rounding error. The refactored calibration runs MFE-only (`N_SHUFFLES=0`) and
extrapolates `t_full ≈ t_mfe × (N + 1)`.

Memory is unchanged because the shuffle stream is processed one sequence at a
time, so peak RSS is set by sequence length, not by N. `predict_rss_mb` is
the identity function.

Net effect: tier 1–7 calibration runs are roughly 1000× faster. The 2× safety
factor on time and memory is unchanged.

The recommendations TSV records both measured and predicted values:

    tier  n_samples  max_len  measured_wall_s  measured_rss_mb  predicted_wall_s  predicted_rss_mb  rec_time  rec_mem

so post-hoc comparison against `seff` output is straightforward.

`--verify` runs ONE full-work sample per tier and writes
`calibration/<ts>/verify.tsv` with predicted-vs-measured divergence. Useful
after binary upgrades or for new tools.

## RNAplfold: start-region accessibility

`-t rnaplfold` folds the **full mRNA** with `RNAplfold -W 300 -L 150 -u <max>`
and reports the accessibility (probability of being unpaired) of the start
region, `[AUG - upstream, AUG + 3 + downstream)`, clipped to the transcript.
The full transcript is folded, not the extracted `start_codon_region`: a
fragment has artificial ends, and its accessibilities differ from the
in-transcript values for ~150 nt from the cut. It runs on `mRNA` only. Method
reference: <https://michaelwolfinger.com/blog/2026/rnaplfold-accessibility/>.

Settings (optional `tools.rnaplfold` block in the dataset YAML; env overrides
such as `RNAPLFOLD_WINDOW` win):

| Key | Default | Meaning |
|---|---|---|
| `window` | 300 | `-W`, averaging window |
| `span` | 150 | `-L`, max base-pair span; always passed (`-W` alone silently sets it to the window size) |
| `u_values` | `[1, 4, 8, 16]` | stretch lengths reported; `-u` is the max of these and 3 |
| `start_upstream` / `start_downstream` | `extraction.codon_flank_length` (30) | nt either side of the AUG |
| `start_flanks` | `[15, 60]` | extra symmetric flank windows (nt each side of the AUG) |
| `keep_lunp` | `false` | keep the gzipped `_lunp` tables |

Output columns in `combined.tsv` (on top of the manifest columns). `u<l>` is the
stretch length `l`; a stretch counts only if wholly inside the window or region.

| Column | Meaning |
|---|---|
| `start_win_start`, `start_win_end`, `start_win_len` | 1-based inclusive primary window used (shorter than 63 when clipped at a transcript end) |
| `seq_length`, `seq_shorter_than_window` | folded length; 1 if shorter than `window`, where the whole molecule is one window and results carry end artefacts |
| `cds_offset` | 5'UTR length (nt before the AUG) |
| `aug_unpaired` | probability that the 3 nt of the AUG are all unpaired |
| `start_{mean,meanlog,min,max,median,openfrac}_unpaired_u<l>` | summaries of the stretch values over the primary window. `meanlog` is the mean log10 (mean opening energy up to a constant, values floored at 1e-12); `openfrac` is the fraction above 0.5; `NA` if the window is shorter than `l` |
| `start_{up,down}_meanlog_unpaired_u<l>` | mean log10 over the part of the window before / after the AUG |
| `flank<f>_{mean,meanlog}_unpaired_u<l>` | the same means for symmetric windows of `f` nt each side of the AUG (`start_flanks`, default 15 and 60). Not RNAplfold's `-W` |
| `{utr5,cds,utr3,cap50}_meanlog_unpaired_u<l>` | mean log10 over the 5'UTR, CDS, 3'UTR and transcript positions 1..50 (`NA` if empty or bounds unknown) |
| `rnaplfold_window`, `rnaplfold_span`, `rnaplfold_u_max` | parameters used. Accessibility depends on both `W` and `L`, so report both |

`keep_lunp: true` (dataset YAML) also keeps each gzipped `_lunp` table in
`runs/<dataset>/rnaplfold/lunp/`; they are large, so it is off by default.

The `_lunp` table is end-anchored (row `i`, column `l` is the `l` nt *ending*
at `i`); `summarize.py` handles this and `tests/test_rnaplfold_summarize.py`
pins it. The AUG position and region bounds come from the manifest's `five_utr_length`
and `three_utr_length` columns, which `01_extract.py` writes. Manifests from
before those columns fall back to the `5UTR` / `3UTR` rows (a missing 3'UTR
length only makes the CDS and 3'UTR columns `NA`); a missing 5'UTR length is an
error, so re-run `01_extract.py`.

## Configuration

| File | What lives there | When you edit it |
|---|---|---|
| `configs/cluster.sh` | partition, concurrency, tier bounds, safety factors | once per machine; rarely thereafter |
| `configs/datasets/<name>.yaml` | genome, GFF, gene list, regions, metric selection, references | once per dataset |
| `configs/tools/<name>.sh` | binary paths, tier policy, calib hooks | once per tool, plus when ViennaRNA etc. updates |

## Notes

- **Idempotency**: every step skips work that's already complete. Re-running
  any step is safe.
- **Multiple datasets in flight**: outputs are namespaced under
  `runs/<dataset>/`, so two extractions can run concurrently without collision.
- **Multiple tools per dataset**: each tool gets its own subdir under
  `runs/<dataset>/<tool>/`; tiering (`lists/`) is shared.
- **Re-tiering**: edit `TIER_BOUNDS` in `configs/cluster.sh` and re-run
  `02_stratify.sh -d <dataset>`. Recalibration is needed if breakpoints moved
  meaningfully.
- **Resume**: `find_missing.sh` produces a list of unfinished sequences;
  feed it back through `04_submit.sh --list`.
