"""Tests for metrics/gc_by_position.py (GC1 / GC2 / GC3 of the CDS).

Layers: hand-computed codons; properties on random CDSs against a
brute-force reference; compute() end to end; and a human population
baseline that skips when the data is absent (BASELINE_EXTRACT_DIR, or
runs/human_all/extracted_regions under the repo root).
"""
from __future__ import annotations

import csv
import math
import os
import random
from pathlib import Path
from statistics import mean, stdev
from types import SimpleNamespace

import pytest

from metrics import gc_by_position as gp  # noqa: E402  (conftest sys.path)

REPO_ROOT = Path(__file__).resolve().parent.parent
STOPS = ('TAA', 'TAG', 'TGA')


def test_hand_example():
    """GCC GAA (+TAA): pos1 G,G = 1; pos2 C,A = 0.5; pos3 C,A = 0.5."""
    f = gp.gc_by_position('GCCGAATAA')
    assert f == {'n_codons': 2, 'gc': [1.0, 0.5, 0.5]}


@pytest.mark.parametrize('stop', STOPS)
def test_terminal_stop_removed(stop):
    assert gp.gc_by_position('GCCGAA' + stop) == gp.gc_by_position('GCCGAA')


def test_start_codon_included():
    """ATG GCC: pos1 A,G = 0.5; pos2 U,C = 0.5; pos3 G,C = 1."""
    assert gp.gc_by_position('ATGGCC')['gc'] == [0.5, 0.5, 1.0]


def test_internal_stop_kept():
    assert gp.gc_by_position('GCCTGAGCCTAA')['n_codons'] == 3


def test_ambiguous_base_only_affects_its_position():
    """GNC AAA: pos2 has only A → 0; pos1 G,A = 0.5; pos3 C,A = 0.5."""
    assert gp.gc_by_position('GNCAAA')['gc'] == [0.5, 0.0, 0.5]


def test_position_with_no_valid_base_is_none():
    assert gp.gc_by_position('GNCANA')['gc'] == [0.5, None, 0.5]


@pytest.mark.parametrize('seq', ['GCCGA', 'GCCG', 'TAA', ''])
def test_undefined_sequences_return_none(seq):
    assert gp.gc_by_position(seq) is None


def test_lowercase_and_u_normalised():
    assert gp.gc_by_position('augggcuaa') == gp.gc_by_position('ATGGGCTAA')


@pytest.mark.parametrize('seed', range(10))
def test_random_cds_matches_brute_force(seed):
    rng = random.Random(seed)
    body = ''.join(rng.choices('ACGT', k=3 * rng.randint(1, 500)))
    seq = 'ATG' + body + 'GCC' + rng.choice(STOPS)
    f = gp.gc_by_position(seq)
    codons = [seq[i:i + 3] for i in range(0, len(seq) - 3, 3)]
    assert f['n_codons'] == len(codons)
    for k in range(3):
        expected = sum(c[k] in 'GC' for c in codons) / len(codons)
        assert math.isclose(f['gc'][k], expected)


def test_compute_end_to_end(tmp_path):
    extract_dir = tmp_path / 'extract'
    extract_dir.mkdir()
    (extract_dir / 'extracted_CDS.fa').write_text(
        '>gene:G1_TX1.1_CDS\nGCCGAA\nTAA\n'
        '>G2_TX2_CDS\nGCCGA\n'                   # not a multiple of 3
    )
    manifest = tmp_path / 'manifest.tsv'
    manifest.write_text(
        'seqname\tgene_id\ttranscript_id\tregion\tlength\n'
        'x\tgene:G1\tTX1.1\tmRNA\t20\n'
        'x\tG2\tTX2\tmRNA\t5\n'
        'x\tG3\tTX3\tmRNA\t50\n'                  # no CDS record
    )
    paths = SimpleNamespace(extract_dir=extract_dir, manifest_tsv=manifest)
    out = tmp_path / 'metrics' / gp.OUTPUT_FILENAME
    gp.compute(paths, {}, out)

    with open(out, newline='') as fh:
        reader = csv.DictReader(fh, delimiter='\t')
        assert tuple(reader.fieldnames) == gp.HEADER
        rows = {r['transcript_id']: r for r in reader}
    assert list(rows) == ['TX1.1', 'TX2', 'TX3']
    assert rows['TX1.1'] == {'transcript_id': 'TX1.1', 'gene_id': 'G1',
                             'cds_n_codons': '2', 'cds_gc1': '1.000000',
                             'cds_gc2': '0.500000', 'cds_gc3': '0.500000'}
    for tid, gid in (('TX2', 'G2'), ('TX3', 'G3')):
        assert rows[tid]['gene_id'] == gid
        assert all(rows[tid][c] == 'NA' for c in gp.HEADER[2:])


def test_human_baseline():
    """human_all: GC1 0.57, GC2 0.43, GC3 0.60 with the widest spread."""
    d = os.environ.get('BASELINE_EXTRACT_DIR')
    fa = (Path(d) if d else REPO_ROOT / 'runs' / 'human_all' / 'extracted_regions') \
        / 'extracted_CDS.fa'
    if not fa.exists():
        pytest.skip(f'baseline CDS FASTA not found: {fa}')
    from lib.gff import iter_fasta
    gc = [[], [], []]
    for _, seq in iter_fasta(fa):
        f = gp.gc_by_position(seq)
        if f is not None:
            for k in range(3):
                gc[k].append(f['gc'][k])
    m = [mean(v) for v in gc]
    s = [stdev(v) for v in gc]
    assert m[1] < m[0] < m[2], m          # GC2 < GC1 < GC3
    assert 0.5 < m[2] < 0.7, m
    assert s[2] > 2 * max(s[0], s[1]), s  # GC3 varies most
