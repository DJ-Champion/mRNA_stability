"""
dinucleotides — whole-sequence dinucleotide counts, densities and odds
ratios per transcript per region.

For every adjacent base pair in a region (all positions, no reading frame):

  dinuc_count_<XY>    number of XY dinucleotides
  dinuc_density_<XY>  count / n_dinuc (fraction of valid dinucleotide
                      positions; the Burge f_XY)
  dinuc_rho_<XY>      Burge et al. (1992) odds ratio
                      density(XY) / (f(X) * f(Y)), with f(X) the frequency
                      of base X among the region's ACGU bases

Count and density are both kept. Tulloch et al. (2014) varied CpG / UpA
count in a fixed-length insert, so their result is about counts, and
across transcripts of very different lengths count and density are
different features. rho is the established genomic-signature measure
(Karlin & Burge 1995), for comparability with published work.

Single-strand form (mRNA is single-stranded): no reverse-complement
symmetrisation.

Output (<metrics_dir>/dinucleotides.tsv), long format, one row per
(transcript, region) with a FASTA record:

  transcript_id, gene_id, region, length, n_dinuc,
  dinuc_count_<XY> x16, dinuc_density_<XY> x16, dinuc_rho_<XY> x16

<XY> runs over the 16 dinucleotides in alphabetical order, spelled with U
(project convention): AA, AC, AG, AU, CA, ..., UU.

Rules:
  - Upper-cased; U and T equivalent.
  - A dinucleotide with any non-ACGU base is skipped (not counted in
    n_dinuc); base frequencies use ACGU bases only.
  - n_dinuc == 0 (length < 2, or all ambiguous): counts 0, density and
    rho NA.
  - rho_XY NA when base X or Y is absent from the region; rho = 0 (both
    bases present, pair absent) is a real value.
  - The region is used exactly as extracted. The CDS includes its stop
    codon, since the stop is part of the molecule that ZAP / RNase L see.

Plugin config (optional):
  regions: [<list>]   regions to process; each must have
                      extracted_<region>.fa. Default: mRNA, CDS, 5UTR,
                      3UTR, skipping any whose FASTA is absent.

No reference data.
"""

from __future__ import annotations

import csv
import logging
from collections import Counter
from pathlib import Path
from typing import Iterable, Optional

from lib.gff import build_manifest_index, read_manifest_genes, read_region_records

log = logging.getLogger('metrics.dinucleotides')

OUTPUT_FILENAME = 'dinucleotides.tsv'

DEFAULT_REGIONS: tuple[str, ...] = ('mRNA', 'CDS', '5UTR', '3UTR')

_NA = 'NA'
_BASES = 'ACGT'
DINUCLEOTIDES: tuple[str, ...] = tuple(a + b for a in _BASES for b in _BASES)
_LABEL = {d: d.replace('T', 'U') for d in DINUCLEOTIDES}

COUNT_COLUMNS = tuple(f'dinuc_count_{_LABEL[d]}' for d in DINUCLEOTIDES)
DENSITY_COLUMNS = tuple(f'dinuc_density_{_LABEL[d]}' for d in DINUCLEOTIDES)
RHO_COLUMNS = tuple(f'dinuc_rho_{_LABEL[d]}' for d in DINUCLEOTIDES)
HEADER = (('transcript_id', 'gene_id', 'region', 'length', 'n_dinuc')
          + COUNT_COLUMNS + DENSITY_COLUMNS + RHO_COLUMNS)


# ---------------------------------------------------------------------------
# Plugin contract
# ---------------------------------------------------------------------------

def _region_files(paths, metric_config) -> dict[str, Path]:
    explicit = metric_config.get('regions')
    if explicit:
        return {r: paths.extract_dir / f'extracted_{r}.fa' for r in explicit}
    files = {}
    for r in DEFAULT_REGIONS:
        fa = paths.extract_dir / f'extracted_{r}.fa'
        if fa.exists():
            files[r] = fa
        else:
            log.warning("Default region %s skipped: %s not found.", r, fa.name)
    return files


def get_input_paths(paths, metric_config) -> Iterable[Path]:
    return [paths.manifest_tsv, *_region_files(paths, metric_config).values()]


def compute(paths, metric_config, output_path: Path) -> None:
    region_files = _region_files(paths, metric_config)
    manifest = read_manifest_genes(paths.manifest_tsv)
    gene_by_tid = {r['transcript_id']: r['gene_id'] for r in manifest}
    order = {r['transcript_id']: i for i, r in enumerate(manifest)}
    index = build_manifest_index(gene_by_tid)
    log.info("Manifest: %d transcripts. Regions: %s",
             len(manifest), list(region_files))

    output_path.parent.mkdir(parents=True, exist_ok=True)
    n_rows = 0
    with open(output_path, 'w', newline='') as f:
        writer = csv.writer(f, delimiter='\t', lineterminator='\n')
        writer.writerow(HEADER)
        for region, fa in region_files.items():
            records = sorted(read_region_records(fa, index, region, log),
                             key=lambda rec: order[rec[0]])
            for tid, seq in records:
                writer.writerow(_format_row(tid, gene_by_tid[tid], region,
                                            dinucleotide_features(seq)))
            n_rows += len(records)
            log.info("  %s: %d rows", region, len(records))
    log.info("Wrote %d rows to %s.", n_rows, output_path.name)


# ---------------------------------------------------------------------------
# Core computation
# ---------------------------------------------------------------------------

def dinucleotide_features(seq: str) -> dict:
    """Counts, densities and Burge rho for one sequence.

    Returns {'length', 'n_dinuc', 'count': {d: int},
             'density': {d: float|None}, 'rho': {d: float|None}},
    with dinucleotide keys in T form.
    """
    seq = seq.upper().replace('U', 'T')
    base_counts = Counter(b for b in seq if b in _BASES)
    n_bases = sum(base_counts.values())
    counts = Counter(
        seq[i:i + 2] for i in range(len(seq) - 1)
        if seq[i] in _BASES and seq[i + 1] in _BASES
    )
    n_dinuc = sum(counts.values())

    density: dict[str, Optional[float]] = {}
    rho: dict[str, Optional[float]] = {}
    for d in DINUCLEOTIDES:
        if n_dinuc == 0:
            density[d] = rho[d] = None
            continue
        density[d] = counts[d] / n_dinuc
        fx = base_counts[d[0]] / n_bases
        fy = base_counts[d[1]] / n_bases
        rho[d] = density[d] / (fx * fy) if fx > 0 and fy > 0 else None

    return {
        'length': len(seq),
        'n_dinuc': n_dinuc,
        'count': {d: counts[d] for d in DINUCLEOTIDES},
        'density': density,
        'rho': rho,
    }


def _fmt(x: Optional[float]) -> str:
    return _NA if x is None else f'{x:.6f}'


def _format_row(tid: str, gene_id: str, region: str, feats: dict) -> list[str]:
    return ([tid, gene_id or _NA, region, str(feats['length']),
             str(feats['n_dinuc'])]
            + [str(feats['count'][d]) for d in DINUCLEOTIDES]
            + [_fmt(feats['density'][d]) for d in DINUCLEOTIDES]
            + [_fmt(feats['rho'][d]) for d in DINUCLEOTIDES])
