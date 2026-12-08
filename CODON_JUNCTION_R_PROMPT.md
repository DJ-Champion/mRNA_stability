# New feature table to ingest: `codon_junction.tsv` (CDS codon-boundary dinucleotides)

The upstream Python pipeline (mRNA_stability repo) has a new per-transcript metric that we want to evaluate as a candidate predictor of mRNA half-life and translation efficiency (TE). Please add ingestion of this table to the R project.

**Follow your own project's rules and conventions throughout.** Before writing anything, read the R project's own guidance (CLAUDE.md, README, contributing notes, existing ingestion code) and do it the way that project already does it: file layout, naming, how feature tables are loaded and joined, cohort filters, tests, docs, and whether to confirm a plan with me before implementing. This brief only describes the upstream file. Where it suggests something that conflicts with your project's rules, your rules win; tell me about the conflict.

## What it measures

For each protein-coding transcript's CDS, the dinucleotides that span adjacent codon boundaries: position 3 of codon *i* (P3) and position 1 of codon *i+1* (A1). For example, `GCC-GAA` gives the junction dinucleotide `CG`. It is a per-transcript proxy for codon pair bias. Moura et al. (2005, 2007) showed that codon-pair context bias is concentrated at this boundary. Tulloch et al. (2014) and Kunec & Osterrieder (2016) showed that codon pair bias largely reflects CpG and UpA here.

The table has two measures for each of the 16 dinucleotides, and **they are not equivalent features**:

- **Frequency (`freq`): the primary columns.** `freq(XY) = count(P3 = X, A1 = Y) / n_valid`. The share of junctions that are XY, i.e. motif density at codon boundaries. It is normalised for CDS length, with no compositional correction. Use these.
- **Junction odds ratio (`rho`): exploratory only. Do not use it in the primary analysis.** `rho(XY) = freq(XY) / (f_P3(X) * f_A1(Y))`. Here `f_P3` and `f_A1` are the base frequencies at P3 and at A1 across the same transcript's junctions. It is in the table for later exploratory comparison.

**Why `freq` is primary.** Tulloch et al. (2014) separated codon pair bias from dinucleotide content experimentally. The fitness effect tracked absolute CpG / UpA content, not a composition-corrected ratio, so motif density is the measure with direct support.

`rho` is also not independent of GC3. In human_all, rho_CG correlates with GC3 at r = 0.62 (freq_CG: 0.79). The correction removes the compositional part, but CpG depletion is itself weaker in GC-rich genes.

**Do not pull all 32 feature columns in as a block.** Ingest them however your project ingests tables, but the default feature set for modelling should be the `freq` columns, starting with the signals of interest: **CG, UA, UG and CA**.

**Where `rho` comes from, if it's ever used or described.** Each part comes from a different source:
- The formula is the dinucleotide odds ratio `ρXY = fXY / (fX · fY)` from Burge et al. (1992).
- The P3-A1 framing is from Moura et al. and Kunec & Osterrieder.
- The position-specific expected value is our own variant, from none of these papers.

So:
- Don't compare `rho` with published whole-sequence ρ.
- Don't use the published ρ < 0.78 / > 1.25 cut-offs. Those were set for whole-sequence ρ on ~20 kb random sequences.
- Suggested paper wording: "we also computed a junction-specific odds ratio; it is not used in the primary analysis."

**Coming upstream, not available yet:** a per-region (mRNA / CDS / 5'UTR / 3'UTR) dinucleotide table with counts, densities and whole-sequence Burge ρ, and a GC1/GC2/GC3 table. Don't wait for them or build them in R. When they arrive, note that the region table's CDS density pools all codon positions. The junction `freq` isolates the P3-A1 position, so it stays the codon-pair-bias proxy and answers a different question.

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
- **35 columns:** 3 key/count columns + 16 `freq` (primary) + 16 `rho` (exploratory).

| Column | Type | Meaning |
|---|---|---|
| `transcript_id` | str | Copied exactly from `manifest.tsv`, including the version (`ENST00000616016.5`). Join key. |
| `gene_id` | str | Normalised (namespace prefix and version stripped, e.g. `ENSG00000187634`). Join key, consistent with the other `metrics/*.tsv` tables. |
| `cds_junc_n_valid` | int | Number of junctions used (roughly CDS codons − 2). `NA` if there is no CDS, the CDS length is not a multiple of 3, or there are fewer than 2 sense codons. |
| `cds_junc_freq_<XY>` ×16 | float [0,1] | **Primary.** Junction frequency (density). The 16 values sum to 1 in each row. Raw count = `freq × n_valid`. |
| `cds_junc_rho_<XY>` ×16 | float ≥ 0 | **Exploratory.** Junction odds ratio. Not for the primary analysis. |

`<XY>` runs over the 16 dinucleotides in this exact order, **spelled with U, not T**:
`AA AC AG AU CA CC CG CU GA GC GG GU UA UC UG UU`.

Full header:

```
transcript_id gene_id cds_junc_n_valid cds_junc_freq_AA cds_junc_freq_AC cds_junc_freq_AG cds_junc_freq_AU cds_junc_freq_CA cds_junc_freq_CC cds_junc_freq_CG cds_junc_freq_CU cds_junc_freq_GA cds_junc_freq_GC cds_junc_freq_GG cds_junc_freq_GU cds_junc_freq_UA cds_junc_freq_UC cds_junc_freq_UG cds_junc_freq_UU cds_junc_rho_AA cds_junc_rho_AC cds_junc_rho_AG cds_junc_rho_AU cds_junc_rho_CA cds_junc_rho_CC cds_junc_rho_CG cds_junc_rho_CU cds_junc_rho_GA cds_junc_rho_GC cds_junc_rho_GG cds_junc_rho_GU cds_junc_rho_UA cds_junc_rho_UC cds_junc_rho_UG cds_junc_rho_UU
```

Example values (first human_all row): `ENST00000616016.5`, `ENSG00000187634`, `n_valid` 843, `freq_CG` 0.105575, `freq_UA` 0.005931, `rho_CG` 0.709321, `rho_UA` 0.404317.

Human population means of per-transcript `rho` (a sanity check, not a feature): CG 0.41, UA 0.56, UG 1.47, CA 1.36. That is the expected mammalian pattern: CpG and UpA depleted, UpG and CpA enriched.

## NA and edge-case semantics

- **Whole row NA except the keys:** no CDS record, CDS length not a multiple of 3, or fewer than 2 sense codons.
- **`n_valid == 0`** (every junction ambiguous): all 32 feature columns NA and `n_valid` = 0. This doesn't occur in human_all.
- **`rho_<XY>` NA on its own:** happens when base X never appears at P3, or base Y never appears at A1, in that transcript. This affects only short CDSs: in human_all, 4 transcripts have NA for `rho_A*` and 2 for `rho_U*`. A `rho` of 0 is a real value, not missing data.

## Things to know when modelling

These are suggestions; your project's rules decide what's actually done.

- **Use the `freq` columns**, starting with CG, UA, UG and CA. Leave `rho` out of the primary feature set (see above).
- **The 16 `freq` columns are compositional** (they sum to 1), so they are exactly collinear as a set. Don't put all 16 into one unregularised linear model.
- **Short CDSs are noisier.** In human_all, `n_valid` ranges from 24 to 8,924 (median 472); 257 transcripts are under 100 and 5 are under 50. Consider filtering or weighting on `cds_junc_n_valid`, in whatever way your project handles that for other density features.
- **Overlap with existing features:** expect `freq` to correlate with existing GC / codon-composition features (`sequence_basic`, `codon_aa_counts`, `cai`). freq_CG correlates with GC3 at r = 0.79.
- **Join** on `transcript_id` and/or `gene_id` the same way you join the other `metrics/*.tsv` tables. No columns overlap with the other metric tables apart from the keys.

Upstream reference: the `codon_junction.tsv` section of `METRICS.md` in the mRNA_stability repo.
