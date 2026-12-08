# New feature table to ingest: `dinucleotides.tsv` (whole-sequence dinucleotide content per region)

The upstream Python pipeline (mRNA_stability repo) has a new per-transcript, per-region metric that we want to evaluate as a candidate predictor of mRNA half-life and translation efficiency (TE). Please add ingestion of this table to the R project.

**Follow your own project's rules and conventions throughout.** Before writing anything, read the R project's own guidance (CLAUDE.md, README, contributing notes, existing ingestion code) and do it the way that project already does it: file layout, naming, how feature tables are loaded, reshaped and joined, cohort filters, tests, docs, and whether to confirm a plan with me before implementing. This brief only describes the upstream file. Where it suggests something that conflicts with your project's rules, your rules win; tell me about the conflict.

## What it measures

For each transcript and region (mRNA, CDS, 5'UTR, 3'UTR), every adjacent base pair across the whole region, with no reading frame. There are three measures per dinucleotide:

- **Count** (`dinuc_count_XY`): the number of XY dinucleotides.
- **Density** (`dinuc_density_XY`): `count / n_dinuc`, the fraction of dinucleotide positions that are XY.
- **Odds ratio** (`dinuc_rho_XY`): `density(XY) / (f(X) · f(Y))`, where `f` is the base frequency in the region. This is the dinucleotide relative abundance of Burge et al. (1992) / Karlin & Burge (1995), the established "genomic signature" measure. It corrects for base composition (GC content). It is the single-strand form, because mRNA is single-stranded.

**Why these features.** CpG and UpA in mRNA have direct decay mechanisms: ZAP recognises CpG and RNase L cleaves at UpA. Both act on the whole molecule, and much of the stability signal is in the 3'UTR. The main signals of interest are **CG and UA**, with UG and CA as their expected counterparts.

**Which measures, and why all three are there.** These are suggestions; your project's rules decide.
- **Count and density are the mechanistically motivated features.** Tulloch et al. (2014) varied CpG / UpA *count* within a fixed-length insert, so the experimental evidence is about counts. Across transcripts whose lengths span orders of magnitude, count and density are genuinely different features. CpG count correlates with region length at r = 0.56–0.74; CpG density correlates at −0.11 to −0.30. Keep both; neither can be derived from the other without `n_dinuc`.
- **`rho` is for comparability with the published dinucleotide literature**, and as a composition-corrected variant. The published ρ < 0.78 / > 1.25 cut-offs were set for ~20 kb random sequences, so treat them only as a rough guide at mRNA lengths. Don't use them as thresholds.
- **Don't pull all 48 feature columns × 4 regions in as one block.** Start from CG and UA (count and density) in the 3'UTR and whole mRNA, then CDS.

**Relation to `codon_junction.tsv`** (already ingested, or briefed separately). This table's CDS row pools all codon positions, which is right for the ZAP / RNase L question because the enzymes don't see the reading frame. `codon_junction`'s `freq` isolates the P3-A1 codon boundary, as a codon-pair-bias proxy. They answer different questions; one is not a duplicate of the other.

## File

- **Path:** `runs/<dataset>/metrics/dinucleotides.tsv` in the mRNA_stability repo. It is produced by `bin/01b_metrics.py -d <dataset> -m dinucleotides`, with `dinucleotides: {enabled: true}` set in the dataset YAML. If the file doesn't exist yet for the dataset you need, ask me to run it; don't compute it in R.
- **Format:** tab-separated, one header row, missing values written as `NA`. Floats have 6 decimal places; counts are integers.
- **Shape: long**, one row per `(transcript, region)`, like `sequence_basic.tsv`. Filter on `region` and/or pivot wider in whatever way your project handles `sequence_basic`. For human_all: 54,387 rows (13,601 mRNA, 13,601 CDS, 13,590 5UTR, 13,595 3UTR). About 21 MB.
- **Rows exist only where the region exists.** A transcript with no 3'UTR record has no `3UTR` row at all, not an NA row. A left join from your transcript set gives NA for those.
- **53 columns:** 5 key/size columns + 16 count + 16 density + 16 rho.

| Column | Type | Meaning |
|---|---|---|
| `transcript_id` | str | Copied exactly from `manifest.tsv`, including the version (`ENST00000616016.5`). Join key. |
| `gene_id` | str | Normalised (prefix and version stripped). Join key, consistent with the other `metrics/*.tsv` tables. |
| `region` | str | `mRNA`, `CDS`, `5UTR` or `3UTR`. |
| `length` | int | Region length, nt. The CDS includes its stop codon. |
| `n_dinuc` | int | Adjacent pairs with both bases in ACGU (normally `length − 1`). |
| `dinuc_count_<XY>` ×16 | int | Count. The 16 sum to `n_dinuc`. |
| `dinuc_density_<XY>` ×16 | float [0,1] | `count / n_dinuc`. The 16 sum to 1. |
| `dinuc_rho_<XY>` ×16 | float ≥ 0 | Burge odds ratio. |

`<XY>` runs over the 16 dinucleotides in this exact order, **spelled with U, not T**:
`AA AC AG AU CA CC CG CU GA GC GG GU UA UC UG UU`.

Full header:

```
transcript_id gene_id region length n_dinuc dinuc_count_AA dinuc_count_AC dinuc_count_AG dinuc_count_AU dinuc_count_CA dinuc_count_CC dinuc_count_CG dinuc_count_CU dinuc_count_GA dinuc_count_GC dinuc_count_GG dinuc_count_GU dinuc_count_UA dinuc_count_UC dinuc_count_UG dinuc_count_UU dinuc_density_AA dinuc_density_AC dinuc_density_AG dinuc_density_AU dinuc_density_CA dinuc_density_CC dinuc_density_CG dinuc_density_CU dinuc_density_GA dinuc_density_GC dinuc_density_GG dinuc_density_GU dinuc_density_UA dinuc_density_UC dinuc_density_UG dinuc_density_UU dinuc_rho_AA dinuc_rho_AC dinuc_rho_AG dinuc_rho_AU dinuc_rho_CA dinuc_rho_CC dinuc_rho_CG dinuc_rho_CU dinuc_rho_GA dinuc_rho_GC dinuc_rho_GG dinuc_rho_GU dinuc_rho_UA dinuc_rho_UC dinuc_rho_UG dinuc_rho_UU
```

Example (`ENST00000616016.5`, `ENSG00000187634`):

| region | length | n_dinuc | count_CG | density_CG | rho_CG | count_UA | density_UA | rho_UA |
|---|---|---|---|---|---|---|---|---|
| mRNA | 3465 | 3464 | 302 | 0.087182 | 0.713530 | 32 | 0.009238 | 0.410907 |
| CDS | 2535 | 2534 | 210 | 0.082873 | 0.677449 | 21 | 0.008287 | 0.372511 |
| 5UTR | 509 | 508 | 80 | 0.157480 | 0.973588 | 4 | 0.007874 | 0.867350 |
| 3UTR | 421 | 420 | 12 | 0.028571 | 0.371263 | 7 | 0.016667 | 0.344050 |

Human population means of per-transcript `rho` (a sanity check, not a feature):

| region | median n_dinuc | CG | UA | UG | CA |
|---|---|---|---|---|---|
| mRNA | 3,352 | 0.43 | 0.62 | 1.28 | 1.19 |
| CDS | 1,421 | 0.47 | 0.53 | 1.39 | 1.22 |
| 5UTR | 142 | 0.81 | 0.54 | 1.08 | 1.00 |
| 3UTR | 1,320 | 0.25 | 0.70 | 1.28 | 1.20 |

## NA and edge-case semantics

- **`n_dinuc == 0`** (region < 2 nt): counts 0, density and rho NA. Once in human_all (a 1-nt 5'UTR).
- **`rho_<XY>` NA on its own:** base X or Y is absent from the region. This happens only in short UTRs: human_all 5'UTR has 202 NA for `rho_UA` and 46 for `rho_CG`; the 3'UTR has ≤ 5. A `rho` of 0 is a real value, not missing data.
- Dinucleotides containing a non-ACGU base are skipped. None exist in human_all.

## Things to know when modelling

- **5'UTRs are short and noisy.** 2,265 human 5'UTRs have fewer than 50 dinucleotides. 138 3'UTRs do, and none of the CDS or mRNA rows. Consider filtering or weighting on `n_dinuc`.
- **Compositional columns.** Within a row the 16 densities sum to 1 and the 16 counts sum to `n_dinuc`. Don't put whole blocks into one unregularised linear model.
- **Length.** Counts scale with region length. If region length is already a covariate (from `sequence_basic`), counts and length will be strongly collinear. That is expected, not a bug.
- **Overlap with existing features.** Density and rho for CG correlate with GC content (`sequence_basic`) and with GC3 (`gc_by_position`, briefed separately). The mRNA row overlaps its component regions by construction.
- **Join** on `transcript_id` and/or `gene_id` after selecting or pivoting the region(s) you want, the same way you handle `sequence_basic.tsv`.

Upstream reference: the `dinucleotides.tsv` section of `METRICS.md` in the mRNA_stability repo.
