# New feature table to ingest: `codon_junction.tsv` (CDS codon-boundary dinucleotides)

The upstream Python pipeline (mRNA_stability repo) has a new per-transcript metric that we want to evaluate as a candidate predictor of mRNA half-life and translation efficiency (TE). Please add ingestion of this table to the R project.

**Follow your own project's rules and conventions throughout.** Before writing anything, read the R project's own guidance (CLAUDE.md, README, contributing notes, existing ingestion code) and do it the way that project already does it: file layout, naming, how feature tables are loaded and joined, cohort filters, tests, docs, and whether to confirm a plan with me before implementing. This brief only describes the upstream file. Where it suggests something that conflicts with your project's rules, your rules win; tell me about the conflict.

## What it measures

For each protein-coding transcript's CDS, the dinucleotides that span adjacent codon boundaries: position 3 of codon *i* (P3) and position 1 of codon *i+1* (A1). For example, `GCC-GAA` gives the junction dinucleotide `CG`. It is a per-transcript proxy for codon pair bias. Kunec & Osterrieder (2016) showed that codon pair bias in mammals largely reflects CpG and UpA at this junction. Two measures are given for each of the 16 dinucleotides:

- **Frequency**: `freq(XY) = count(P3 = X, A1 = Y) / n_valid`. The share of junctions that are XY. It is normalised for CDS length but has no compositional correction.
- **Junction odds ratio (rho)**: `rho(XY) = freq(XY) / (f_P3(X) * f_A1(Y))`. Here `f_P3` and `f_A1` are the base frequencies at P3 and at A1 across the same transcript's junctions. This removes third-position composition (GC3 / wobble) and first-position composition (amino-acid constraints), leaving enrichment or depletion at the junction itself. `rho > 1` means enriched, `rho < 1` means depleted.

**Where rho comes from.** It is an adaptation of the dinucleotide odds ratio `ρXY = fXY / (fX · fY)` (Burge et al. 1992), which Kunec & Osterrieder also use. It is **not** the measure they report:

- They compute ρ over every adjacent dinucleotide in a sequence, with whole-sequence base frequencies as the expected value. Ours counts only P3-A1 junctions, with P3- and A1-specific base frequencies as the expected value.
- Their P3-A1 result comes from a different analysis, over all codon pairs of a species ranked by codon pair score. It is not a per-sequence ρ.

So:
- Don't compare these values with published whole-sequence ρ.
- Don't use their ρ < 0.78 / > 1.25 "low / high relative abundance" cut-offs. Those were set for whole-sequence ρ on ~20 kb random sequences.
- In write-ups, describe it as something like: "dinucleotide odds ratio (Burge et al. 1992) restricted to P3-A1 codon junctions (Kunec & Osterrieder 2016), with P3- and A1-specific base frequencies as the expected value."

A whole-sequence, per-region dinucleotide ρ and a GC3 metric are planned upstream as separate tables. They don't exist yet, so don't wait for them or try to build them in R.

The main biological signals of interest are **CG, UA, UG and CA**. Human population means of per-transcript rho are CG 0.41, UA 0.56, UG 1.47 and CA 1.36. That is the expected mammalian pattern: CpG and UpA depleted, UpG and CpA enriched.

How the junctions are defined:
- CDS only, never the UTRs.
- In-frame codons only.
- The terminal stop codon is removed first, so no junction uses stop-codon bases.
- In-frame stops before the end (about 19 human CDSs, e.g. selenocysteine UGA) are kept as ordinary codons.
- A junction containing a non-ACGU base is dropped from both the numerator and the denominator.

## File

- **Path:** `runs/<dataset>/metrics/codon_junction.tsv` in the mRNA_stability repo. It is produced by `bin/01b_metrics.py -d <dataset> -m codon_junction`, with `codon_junction: {enabled: true}` set in the dataset YAML. If the file doesn't exist yet for the dataset you need, ask me to run it; don't compute it in R.
- **Format:** tab-separated, one header row, missing values written as `NA` (`read.delim(path, na.strings = "NA")` or the equivalent your project uses). Floats have 6 decimal places.
- **Shape:** wide, **one row per transcript in `manifest.tsv`**, in manifest order. That includes transcripts with no CDS, which get an all-NA row. This differs from some tool outputs (e.g. `rnaup_avoidance`), where absent transcripts have no row at all. For `human_all`: 13,601 rows, every one with data, and `gene_id` is unique.
- **35 columns:** 3 key/count columns + 16 `freq` + 16 `rho`.

| Column | Type | Meaning |
|---|---|---|
| `transcript_id` | str | Copied exactly from `manifest.tsv`, including the version (`ENST00000616016.5`). Join key. |
| `gene_id` | str | Normalised (namespace prefix and version stripped, e.g. `ENSG00000187634`). Join key, consistent with the other `metrics/*.tsv` tables. |
| `cds_junc_n_valid` | int | Number of junctions used (roughly CDS codons − 2). `NA` if there is no CDS, the CDS length is not a multiple of 3, or there are fewer than 2 sense codons. |
| `cds_junc_freq_<XY>` ×16 | float [0,1] | Junction frequency. The 16 values sum to 1 in each row. |
| `cds_junc_rho_<XY>` ×16 | float ≥ 0 | Junction odds ratio. |

`<XY>` runs over the 16 dinucleotides in this exact order, **spelled with U, not T**:
`AA AC AG AU CA CC CG CU GA GC GG GU UA UC UG UU`.

Full header:

```
transcript_id gene_id cds_junc_n_valid cds_junc_freq_AA cds_junc_freq_AC cds_junc_freq_AG cds_junc_freq_AU cds_junc_freq_CA cds_junc_freq_CC cds_junc_freq_CG cds_junc_freq_CU cds_junc_freq_GA cds_junc_freq_GC cds_junc_freq_GG cds_junc_freq_GU cds_junc_freq_UA cds_junc_freq_UC cds_junc_freq_UG cds_junc_freq_UU cds_junc_rho_AA cds_junc_rho_AC cds_junc_rho_AG cds_junc_rho_AU cds_junc_rho_CA cds_junc_rho_CC cds_junc_rho_CG cds_junc_rho_CU cds_junc_rho_GA cds_junc_rho_GC cds_junc_rho_GG cds_junc_rho_GU cds_junc_rho_UA cds_junc_rho_UC cds_junc_rho_UG cds_junc_rho_UU
```

Example values (first human_all row): `ENST00000616016.5`, `ENSG00000187634`, `n_valid` 843, `freq_CG` 0.105575, `freq_UA` 0.005931, `rho_CG` 0.709321, `rho_UA` 0.404317, `rho_UG` 1.189215, `rho_CA` 1.209590.

## NA and edge-case semantics

- **Whole row NA except the keys:** no CDS record, CDS length not a multiple of 3, or fewer than 2 sense codons.
- **`n_valid == 0`** (every junction ambiguous): all 32 feature columns NA and `n_valid` = 0. This doesn't occur in human_all.
- **`rho_<XY>` NA on its own:** happens when base X never appears at P3, or base Y never appears at A1, in that transcript. This affects only short CDSs: in human_all, 4 transcripts have NA for `rho_A*` and 2 for `rho_U*`. A `rho` of 0 is a real value (both bases occur, the pair doesn't), not missing data.

## Things to know when modelling

These are suggestions; your project's rules decide what's actually done.

- **rho is noisy for short CDSs.** In human_all, `n_valid` ranges from 24 to 8,924 (median 472); 257 transcripts are under 100 and 5 are under 50. Consider filtering or weighting on `cds_junc_n_valid`, in whatever way your project handles that for other ratio features.
- **The 16 `freq` columns are compositional** (they sum to 1), so they are exactly collinear as a set. The 16 `rho` columns are strongly related to each other too. Don't put all 32 into one unregularised linear model. Starting with the four signals of interest (CG, UA, UG, CA), mainly the `rho` versions, is the natural first step.
- **rho is a ratio centred on 1.** If your project log-transforms ratio features, note that `rho` can be exactly 0, so a plain `log()` gives `-Inf`.
- **Overlap with existing features:** `rho` is designed to be adjusted for GC3 and amino-acid composition, but `freq` is not. Expect `freq` to correlate with existing GC / codon-composition features (`sequence_basic`, `codon_aa_counts`, `cai`).
- **Join** on `transcript_id` and/or `gene_id` the same way you join the other `metrics/*.tsv` tables. No columns overlap with the other metric tables apart from the keys.

Upstream reference: the `codon_junction.tsv` section of `METRICS.md` in the mRNA_stability repo.
