"""
gc_by_position — GC content at codon positions 1, 2 and 3 of the CDS.

GC3 is strongly associated with codon optimality and mRNA stability,
largely independently of CAI. GC1 and GC2 are mostly set by amino-acid
composition and are included for completeness and as controls.

Output (<metrics_dir>/gc_by_position.tsv), wide, one row per manifest
transcript:

  transcript_id   manifest ID, verbatim
  gene_id         normalised; joinable across metrics
  cds_n_codons    in-frame sense codons used (terminal stop removed)
  cds_gc1         G+C fraction at codon position 1
  cds_gc2         G+C fraction at codon position 2
  cds_gc3         G+C fraction at codon position 3

Rules (same codon framing as codon_junction):
  - Upper-cased; U and T equivalent.
  - CDS length not a multiple of 3 → all NA (no trimming).
  - The final codon is removed if it is a stop (TAA / TAG / TGA). The
    start codon is included. Internal in-frame stops are kept as codons.
  - Each position's denominator is its ACGU bases: an ambiguous base is
    left out at its own position only. cds_gc<k> is NA if position k
    has no ACGU base.
  - No sense codons → all NA.
  - Manifest transcript with no CDS record → NA row (gene_id kept).

GC3s (GC3 at synonymous sites) is not reported: on human_all it
correlates with GC3 at r = 0.998.

No config options and no reference data.
"""

from __future__ import annotations

import csv
import logging
from pathlib import Path
from typing import Iterable, Optional

from lib.gff import build_manifest_index, read_manifest_genes, read_region_records

log = logging.getLogger('metrics.gc_by_position')

OUTPUT_FILENAME = 'gc_by_position.tsv'

_NA = 'NA'
_REGION = 'CDS'
_STOP_CODONS = frozenset({'TAA', 'TAG', 'TGA'})
HEADER = ('transcript_id', 'gene_id', 'cds_n_codons',
          'cds_gc1', 'cds_gc2', 'cds_gc3')


def get_input_paths(paths, metric_config) -> Iterable[Path]:
    return [paths.extract_dir / 'extracted_CDS.fa', paths.manifest_tsv]


def compute(paths, metric_config, output_path: Path) -> None:
    manifest = read_manifest_genes(paths.manifest_tsv)
    index = build_manifest_index(r['transcript_id'] for r in manifest)
    log.info("Manifest: %d transcripts.", len(manifest))

    feats_by_tid: dict[str, Optional[dict]] = {}
    n_undefined = 0
    for tid, seq in read_region_records(
            paths.extract_dir / 'extracted_CDS.fa', index, _REGION, log):
        feats = gc_by_position(seq)
        if feats is None:
            n_undefined += 1
        feats_by_tid[tid] = feats
    if n_undefined:
        log.warning("%d CDS record(s) not a multiple of 3 or without sense "
                    "codons; written as NA.", n_undefined)

    output_path.parent.mkdir(parents=True, exist_ok=True)
    with open(output_path, 'w', newline='') as f:
        writer = csv.writer(f, delimiter='\t', lineterminator='\n')
        writer.writerow(HEADER)
        for row in manifest:
            tid = row['transcript_id']
            writer.writerow(_format_row(tid, row['gene_id'],
                                        feats_by_tid.get(tid)))
    n_data = sum(1 for v in feats_by_tid.values() if v is not None)
    log.info("Wrote %d rows to %s (%d with data).",
             len(manifest), output_path.name, n_data)


def gc_by_position(seq: str) -> Optional[dict]:
    """{'n_codons': int, 'gc': [gc1, gc2, gc3]} for one CDS, or None when
    the length is not a multiple of 3 or no sense codons remain."""
    seq = seq.upper().replace('U', 'T')
    if len(seq) % 3:
        return None
    codons = [seq[i:i + 3] for i in range(0, len(seq), 3)]
    if codons and codons[-1] in _STOP_CODONS:
        codons.pop()
    if not codons:
        return None
    gc: list[Optional[float]] = []
    for k in range(3):
        bases = [c[k] for c in codons if c[k] in 'ACGT']
        gc.append(sum(b in 'GC' for b in bases) / len(bases) if bases else None)
    return {'n_codons': len(codons), 'gc': gc}


def _fmt(x: Optional[float]) -> str:
    return _NA if x is None else f'{x:.6f}'


def _format_row(tid: str, gene_id: str, feats: Optional[dict]) -> list[str]:
    if feats is None:
        return [tid, gene_id or _NA] + [_NA] * (len(HEADER) - 2)
    return [tid, gene_id or _NA, str(feats['n_codons'])] + [_fmt(g) for g in feats['gc']]
