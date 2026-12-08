"""
codon_junction — dinucleotides spanning adjacent codon boundaries (P3-A1).

A per-transcript proxy for codon pair bias: Kunec & Osterrieder (2016)
showed that mammalian codon pair bias largely reflects CpG / UpA at the
P3-A1 junction. The rho columns adapt the Burge et al. (1992) dinucleotide
odds ratio to the junction, with P3- / A1-specific base frequencies as the
expected value. This is not the whole-sequence rho Kunec & Osterrieder
report; see METRICS.md, "Provenance". The freq columns are the primary
features; rho is exploratory (METRICS.md says why).

For a CDS of N in-frame sense codons (terminal stop removed) there
are N - 1 codon junctions; junction i is the dinucleotide formed by
position 3 of codon i (P3) and position 1 of codon i+1 (A1). Example:
GCC-GAA gives the junction dinucleotide CG.

Reads `extracted_CDS.fa` only (never UTRs). Wide output, one row per
manifest transcript:

  transcript_id            manifest ID, verbatim
  gene_id                  normalised; joinable across metrics
  cds_junc_n_valid         junctions used (both bases in ACGU); NA if the
                           CDS is absent, not a multiple of 3, or has
                           fewer than 2 sense codons
  cds_junc_freq_<XY>  x16  count(P3 == X and A1 == Y) / n_valid
  cds_junc_rho_<XY>   x16  freq(XY) / (f_P3(X) * f_A1(Y)), where f_P3 and
                           f_A1 are base frequencies at P3 / A1 over the
                           valid junctions

<XY> runs over the 16 dinucleotides in alphabetical order, spelled with U
(project convention, METRICS.md): AA, AC, AG, AU, CA, ..., UU.

Rules:
  - Sequence normalised to upper case, U and T equivalent.
  - CDS length not a multiple of 3 → all NA (no trimming).
  - The final codon is removed if it is a stop (TAA / TAG / TGA). Internal
    in-frame stops (e.g. selenocysteine UGA) are kept as ordinary codons:
    they are decoded, so the junctions either side of them are real.
  - A junction with any non-ACGU base (N, IUPAC codes) is dropped from both
    numerator and denominator; it does not remove the whole codon.
  - Fewer than 2 sense codons → all NA.
  - n_valid == 0 → all 32 feature columns NA (n_valid reported as 0).
  - rho(XY) is NA when f_P3(X) == 0 or f_A1(Y) == 0.

Transcripts in `manifest.tsv` without an `extracted_CDS.fa` record
(non-coding etc.) get an NA row, so the table covers the manifest universe.

No config options and no reference data.
"""

from __future__ import annotations

import csv
import logging
from collections import Counter
from pathlib import Path
from typing import Iterable, Optional

from lib.gff import normalise_id, split_composite_fasta_id, strip_prefix

log = logging.getLogger('metrics.codon_junction')

OUTPUT_FILENAME = 'codon_junction.tsv'

_NA = 'NA'
_REGION = 'CDS'
_BASES = 'ACGT'
_STOP_CODONS = frozenset({'TAA', 'TAG', 'TGA'})

# Internal (T) form and output (U) label for each of the 16 dinucleotides.
DINUCLEOTIDES: tuple[str, ...] = tuple(a + b for a in _BASES for b in _BASES)
_LABEL = {d: d.replace('T', 'U') for d in DINUCLEOTIDES}

FREQ_COLUMNS = tuple(f'cds_junc_freq_{_LABEL[d]}' for d in DINUCLEOTIDES)
RHO_COLUMNS = tuple(f'cds_junc_rho_{_LABEL[d]}' for d in DINUCLEOTIDES)
HEADER = (('transcript_id', 'gene_id', 'cds_junc_n_valid')
          + FREQ_COLUMNS + RHO_COLUMNS)


# ---------------------------------------------------------------------------
# Plugin contract
# ---------------------------------------------------------------------------

def get_input_paths(paths, metric_config) -> Iterable[Path]:
    return [
        paths.extract_dir / 'extracted_CDS.fa',
        paths.manifest_tsv,
    ]


def compute(paths, metric_config, output_path: Path) -> None:
    cds_fa = paths.extract_dir / 'extracted_CDS.fa'

    manifest = _read_manifest(paths.manifest_tsv)
    manifest_index = _build_manifest_index(manifest)
    log.info("Manifest: %d transcripts.", len(manifest))

    features_by_tid: dict[str, Optional[dict]] = {}
    n_records = 0
    n_unmatched = 0
    sample_unmatched: list[str] = []
    n_not_mod3 = 0
    n_too_short = 0

    for record_id, seq in _iter_fasta(cds_fa):
        n_records += 1
        tid = _resolve_to_manifest_tid(record_id, manifest_index)
        if tid is None:
            n_unmatched += 1
            if len(sample_unmatched) < 5:
                sample_unmatched.append(record_id)
            continue
        if tid in features_by_tid:
            log.warning(
                "Duplicate match for manifest transcript %s (FASTA record %s); "
                "keeping first occurrence.", tid, record_id,
            )
            continue
        feats = junction_features(seq)
        if feats is None:
            if len(seq) % 3:
                n_not_mod3 += 1
            else:
                n_too_short += 1
        features_by_tid[tid] = feats

    if n_unmatched:
        log.warning("%d/%d FASTA record(s) did not match manifest; sample: %s",
                    n_unmatched, n_records, sample_unmatched)
    if n_not_mod3:
        log.warning("%d CDS record(s) not a multiple of 3; written as NA.",
                    n_not_mod3)
    if n_too_short:
        log.warning("%d CDS record(s) with fewer than 2 sense codons; "
                    "written as NA.", n_too_short)

    output_path.parent.mkdir(parents=True, exist_ok=True)
    with open(output_path, 'w', newline='') as f:
        writer = csv.writer(f, delimiter='\t', lineterminator='\n')
        writer.writerow(HEADER)
        for row in manifest:
            tid = row['transcript_id']
            writer.writerow(_format_row(tid, row['gene_id'],
                                        features_by_tid.get(tid)))

    n_with_data = sum(1 for v in features_by_tid.values()
                      if v is not None and v['n_valid'] > 0)
    log.info("Wrote %d rows to %s (%d with junction data).",
             len(manifest), output_path.name, n_with_data)


# ---------------------------------------------------------------------------
# Core computation
# ---------------------------------------------------------------------------

def _normalise(seq: str) -> str:
    return seq.upper().replace('U', 'T')


def _sense_codons(seq: str) -> list[str]:
    """In-frame codons of a normalised, length-%3 CDS, terminal stop removed."""
    codons = [seq[i:i + 3] for i in range(0, len(seq), 3)]
    if codons and codons[-1] in _STOP_CODONS:
        codons.pop()
    return codons


def junction_features(seq: str) -> Optional[dict]:
    """Codon-junction counts, frequencies and odds ratios for one CDS.

    Returns None when the junction set is undefined (length not a multiple
    of 3, or fewer than 2 sense codons). Otherwise a dict with:
      n_valid : int
      counts  : {dinucleotide (T form): int}
      freq    : {dinucleotide: float | None}   None when n_valid == 0
      rho     : {dinucleotide: float | None}   None when n_valid == 0 or a
                                               marginal is zero
    """
    seq = _normalise(seq)
    if len(seq) % 3:
        return None
    codons = _sense_codons(seq)
    if len(codons) < 2:
        return None

    counts: Counter[str] = Counter()
    for left, right in zip(codons, codons[1:]):
        p3, a1 = left[2], right[0]
        if p3 in _BASES and a1 in _BASES:
            counts[p3 + a1] += 1

    n_valid = sum(counts.values())
    if n_valid == 0:
        return {
            'n_valid': 0,
            'counts': {d: 0 for d in DINUCLEOTIDES},
            'freq': {d: None for d in DINUCLEOTIDES},
            'rho': {d: None for d in DINUCLEOTIDES},
        }

    p3_counts: Counter[str] = Counter()
    a1_counts: Counter[str] = Counter()
    for d, c in counts.items():
        p3_counts[d[0]] += c
        a1_counts[d[1]] += c

    freq: dict[str, Optional[float]] = {}
    rho: dict[str, Optional[float]] = {}
    for d in DINUCLEOTIDES:
        f = counts[d] / n_valid
        freq[d] = f
        f_p3 = p3_counts[d[0]] / n_valid
        f_a1 = a1_counts[d[1]] / n_valid
        rho[d] = f / (f_p3 * f_a1) if f_p3 > 0 and f_a1 > 0 else None

    return {
        'n_valid': n_valid,
        'counts': {d: counts[d] for d in DINUCLEOTIDES},
        'freq': freq,
        'rho': rho,
    }


def _fmt(x: Optional[float]) -> str:
    return _NA if x is None else f'{x:.6f}'


def _format_row(transcript_id: str, gene_id: str,
                feats: Optional[dict]) -> list[str]:
    if feats is None:
        return [transcript_id, gene_id or _NA] + [_NA] * (len(HEADER) - 2)
    return ([transcript_id, gene_id or _NA, str(feats['n_valid'])]
            + [_fmt(feats['freq'][d]) for d in DINUCLEOTIDES]
            + [_fmt(feats['rho'][d]) for d in DINUCLEOTIDES])


# ---------------------------------------------------------------------------
# Manifest indexing and lookup (same pattern as codon_aa_counts.py /
# sequence_basic.py; candidates for lifting to lib/).
# ---------------------------------------------------------------------------

def _read_manifest(manifest_tsv: Path) -> list[dict]:
    """One {transcript_id, gene_id} per unique transcript, first-seen order.

    The manifest is long (one row per transcript per region); every region
    row carries the same gene_id, so the first non-empty one is taken.
    """
    order: list[str] = []
    gene_by_tid: dict[str, str] = {}
    with open(manifest_tsv, 'r', newline='') as f:
        reader = csv.DictReader(f, delimiter='\t')
        fields = reader.fieldnames or []
        if 'transcript_id' not in fields:
            raise ValueError(
                f"manifest.tsv has no 'transcript_id' column; got {fields}")
        has_gene = 'gene_id' in fields
        for row in reader:
            tid = row.get('transcript_id') or ''
            if not tid:
                continue
            if tid not in gene_by_tid:
                order.append(tid)
                gene_by_tid[tid] = ''
            gid_raw = row.get('gene_id', '') if has_gene else ''
            if gid_raw and not gene_by_tid[tid]:
                gene_by_tid[tid] = normalise_id(gid_raw)
    return [{'transcript_id': t, 'gene_id': gene_by_tid[t]} for t in order]


def _build_manifest_index(manifest: list[dict]) -> dict[str, str]:
    """Map raw / prefix-stripped / normalised forms of each manifest
    transcript_id to the verbatim manifest tid. First write wins."""
    index: dict[str, str] = {}
    for row in manifest:
        tid = row['transcript_id']
        for key in (tid, strip_prefix(tid), normalise_id(tid)):
            if key:
                index.setdefault(key, tid)
    return index


def _resolve_to_manifest_tid(record_id: str,
                             manifest_index: dict[str, str]) -> Optional[str]:
    parsed = split_composite_fasta_id(record_id, region=_REGION)
    candidates: list[str] = []
    if parsed is not None:
        candidates.append(parsed[1])
    candidates.append(record_id)
    for cand in candidates:
        for key in (cand, strip_prefix(cand), normalise_id(cand)):
            if key and key in manifest_index:
                return manifest_index[key]
    return None


def _iter_fasta(fa_path: Path):
    """Yield (record_id, sequence) pairs; record_id is the first header token."""
    header: Optional[str] = None
    chunks: list[str] = []
    with open(fa_path) as f:
        for raw in f:
            line = raw.rstrip('\r\n')
            if not line:
                continue
            if line.startswith('>'):
                if header is not None:
                    yield header, ''.join(chunks)
                header = line[1:].split(None, 1)[0] if line[1:].strip() else ''
                chunks = []
            else:
                chunks.append(line.strip())
        if header is not None:
            yield header, ''.join(chunks)
