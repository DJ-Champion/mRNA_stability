# New feature table to ingest: `gc_by_position.tsv` (GC1 / GC2 / GC3 of the CDS)

The upstream Python pipeline (mRNA_stability repo) has a new per-transcript metric that we want to use as a predictor of mRNA half-life and translation efficiency (TE). Please add ingestion of this table to the R project.

**Follow your own project's rules and conventions throughout.** Before writing anything, read the R project's own guidance (CLAUDE.md, README, contributing notes, existing ingestion code) and do it the way that project already does it: file layout, naming, how feature tables are loaded and joined, cohort filters, tests, docs, and whether to confirm a plan with me before implementing. This brief only describes the upstream file. Where it suggests something that conflicts with your project's rules, your rules win; tell me about the conflict.

## What it measures

The G+C fraction at each codon position across the in-frame CDS:

- **GC3 (`cds_gc3`): the main feature.** The third, mostly synonymous, codon position. It is strongly associated with codon optimality and mRNA stability, largely independently of CAI. It also varies the most between genes.
- **GC1 / GC2:** mostly set by amino-acid composition. Included for completeness and as controls.

GC3 was not available anywhere in the pipeline before this table. It is also the main compositional confounder for the CpG features: freq_CG in `codon_junction` correlates with GC3 at r = 0.79. So it is worth having alongside those features.

GC3s (GC3 at synonymous sites only) is deliberately not provided. On human it correlates with GC3 at r = 0.998.

Codon framing:
- In-frame codons from the annotated start; the start codon is included.
- The terminal stop codon is removed.
- In-frame stops before the end (about 19 human CDSs, e.g. selenocysteine UGA) are kept as ordinary codons.
- A CDS whose length isn't a multiple of 3 gets NA (none in human_all).

## File

- **Path:** `runs/<dataset>/metrics/gc_by_position.tsv` in the mRNA_stability repo. It is produced by `bin/01b_metrics.py -d <dataset> -m gc_by_position`, with `gc_by_position: {enabled: true}` set in the dataset YAML. If the file doesn't exist yet for the dataset you need, ask me to run it; don't compute it in R.
- **Format:** tab-separated, one header row, missing values written as `NA`. Floats have 6 decimal places.
- **Shape:** wide, **one row per transcript in `manifest.tsv`**, in manifest order, including transcripts with no CDS (all-NA row). For human_all: 13,601 rows, every one with data, and `gene_id` is unique.

| Column | Type | Meaning |
|---|---|---|
| `transcript_id` | str | Copied exactly from `manifest.tsv`, including the version (`ENST00000616016.5`). Join key. |
| `gene_id` | str | Normalised (prefix and version stripped). Join key, consistent with the other `metrics/*.tsv` tables. |
| `cds_n_codons` | int | In-frame sense codons used (terminal stop removed). |
| `cds_gc1` | float [0,1] | G+C fraction at codon position 1. |
| `cds_gc2` | float [0,1] | G+C fraction at codon position 2. |
| `cds_gc3` | float [0,1] | G+C fraction at codon position 3. |

Full header: `transcript_id gene_id cds_n_codons cds_gc1 cds_gc2 cds_gc3`

Example (first human_all row): `ENST00000616016.5`, `ENSG00000187634`, 844, 0.721564, 0.549763, 0.832938.

Human population: mean GC1 0.57, GC2 0.43, GC3 0.60. GC3 SD is 0.17 (range 0.22–1.0); GC1 and GC2 SDs are about 0.07.

## NA semantics

- **Whole row NA except the keys:** no CDS record, CDS length not a multiple of 3, or no sense codons.
- **A single `cds_gc<k>` NA:** position k has no unambiguous base. This doesn't occur in human_all.

## Things to know when modelling

These are suggestions; your project's rules decide what's actually done.

- **Collinearity.** GC3 correlates strongly with other composition features: CDS `gc_content` in `sequence_basic`, CAI, codon counts, and the CpG features in `codon_junction` and `dinucleotides`. When you add the CpG features, include GC3 as well, so that their effect isn't just GC3 under another name.
- **Join** on `transcript_id` and/or `gene_id` the same way you join the other `metrics/*.tsv` tables. No columns overlap with the other metric tables apart from the keys. Note that `cds_n_codons` is close to, but not the same as, `codon_aa_counts`' `cds_length_codons`, which includes the stop codon.

Upstream reference: the `gc_by_position.tsv` section of `METRICS.md` in the mRNA_stability repo.
