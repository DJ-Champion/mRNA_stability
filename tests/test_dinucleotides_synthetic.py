"""Tests for metrics/dinucleotides.py (whole-sequence dinucleotide counts,
densities and Burge rho per region).

Layers: hand-computed sequences; properties on random sequences against a
brute-force reference; compute() end to end (regions, ordering, config);
and a human population baseline that skips when the data is absent.
Point the baseline at an extracted_regions directory with
BASELINE_EXTRACT_DIR, or it looks for runs/human_all/extracted_regions
under the repo root.
"""
from __future__ import annotations

import csv
import math
import os
import random
from pathlib import Path
from statistics import mean
from types import SimpleNamespace

import pytest

from metrics import dinucleotides as dn  # noqa: E402  (conftest sys.path)

REPO_ROOT = Path(__file__).resolve().parent.parent


def _get(feats, key, label):
    return feats[key][label.replace('U', 'T')]


# --- Hand-computed sequences -----------------------------------------------

def test_acgu():
    """ACGU: bases 1/4 each; dinucs AC, CG, GU (n = 3).
    rho_CG = (1/3) / (1/4 * 1/4) = 16/3; rho_AA = 0 (A present, AA absent)."""
    f = dn.dinucleotide_features('ACGU')
    assert f['length'] == 4 and f['n_dinuc'] == 3
    assert _get(f, 'count', 'CG') == 1
    assert math.isclose(_get(f, 'density', 'CG'), 1 / 3)
    assert math.isclose(_get(f, 'rho', 'CG'), 16 / 3)
    assert _get(f, 'rho', 'AA') == 0.0


def test_expected_uses_whole_sequence_base_frequencies():
    """CGCG: f(C) = f(G) = 1/2 over bases; dinucs CG, GC, CG.
    rho_CG = (2/3) / (1/4) = 8/3. (Dinucleotide first/second-position
    marginals would give a different value: (2/3) / (2/3 * 2/3) = 1.5.)"""
    f = dn.dinucleotide_features('CGCG')
    assert math.isclose(_get(f, 'rho', 'CG'), 8 / 3)
    assert math.isclose(_get(f, 'rho', 'GC'), (1 / 3) / (1 / 4))


def test_ambiguous_dinucleotides_skipped():
    """AANAA: AA, AN, NA, AA → two valid AA; bases A x4."""
    f = dn.dinucleotide_features('AANAA')
    assert f['length'] == 5 and f['n_dinuc'] == 2
    assert _get(f, 'count', 'AA') == 2
    assert _get(f, 'density', 'AA') == 1.0
    assert _get(f, 'rho', 'AA') == 1.0
    assert _get(f, 'rho', 'AC') is None      # C absent
    assert _get(f, 'density', 'AC') == 0.0


@pytest.mark.parametrize('seq', ['', 'A', 'N', 'ANA'])
def test_no_valid_dinucleotides(seq):
    f = dn.dinucleotide_features(seq)
    assert f['n_dinuc'] == 0
    assert all(v == 0 for v in f['count'].values())
    assert all(v is None for v in f['density'].values())
    assert all(v is None for v in f['rho'].values())


def test_cds_stop_codon_included():
    """Whole-sequence metric: the region is used as extracted, stop and all."""
    f = dn.dinucleotide_features('ATGTAA')
    assert _get(f, 'count', 'UA') == 1
    assert f['n_dinuc'] == 5


def test_lowercase_and_u_normalised():
    assert dn.dinucleotide_features('acgu') == dn.dinucleotide_features('ACGT')


# --- Properties on random sequences ----------------------------------------

def _brute_force(seq):
    seq = seq.upper().replace('U', 'T')
    pairs = [seq[i:i + 2] for i in range(len(seq) - 1)]
    pairs = [p for p in pairs if set(p) <= set('ACGT')]
    bases = [b for b in seq if b in 'ACGT']
    out = {}
    for d in dn.DINUCLEOTIDES:
        c = pairs.count(d)
        dens = c / len(pairs)
        fx = bases.count(d[0]) / len(bases)
        fy = bases.count(d[1]) / len(bases)
        out[d] = (c, dens, dens / (fx * fy) if fx and fy else None)
    return len(pairs), out


@pytest.mark.parametrize('seed', range(20))
def test_random_sequence_properties(seed):
    rng = random.Random(seed)
    alphabet, weights = ('ACGTN', [1, 1, 1, 1, 0.05]) if seed % 2 else ('ACGT', None)
    seq = ''.join(rng.choices(alphabet, weights=weights, k=rng.randint(2, 3000)))
    f = dn.dinucleotide_features(seq)

    assert sum(f['count'].values()) == f['n_dinuc']
    assert math.isclose(sum(f['density'].values()), 1.0, abs_tol=1e-6)

    n, expected = _brute_force(seq)
    assert f['n_dinuc'] == n
    for d, (c, dens, rho) in expected.items():
        assert f['count'][d] == c
        assert math.isclose(f['density'][d], dens)
        if rho is None:
            assert f['rho'][d] is None
        else:
            assert math.isclose(f['rho'][d], rho)


# --- End to end -------------------------------------------------------------

def _stage(tmp_path):
    extract_dir = tmp_path / 'extract'
    extract_dir.mkdir()
    (extract_dir / 'extracted_CDS.fa').write_text(
        '>G2_TX2_CDS\nATGGCCTAA\n'
        '>gene:G1_TX1.1_CDS\nATGCG\nTAA\n'       # multi-line; out of manifest order
    )
    (extract_dir / 'extracted_3UTR.fa').write_text(
        '>gene:G1_TX1.1_3UTR\nAUUUA\n'
        '>G9_UNKNOWN_3UTR\nACGT\n'               # not in manifest: dropped
    )
    manifest = tmp_path / 'manifest.tsv'
    manifest.write_text(
        'seqname\tgene_id\ttranscript_id\tregion\tlength\n'
        'x\tgene:G1\tTX1.1\tmRNA\t20\n'
        'x\tgene:G1\tTX1.1\tCDS\t8\n'
        'x\tG2\tTX2\tmRNA\t9\n'
        'x\tG3\tTX3\tmRNA\t50\n'
    )
    return SimpleNamespace(extract_dir=extract_dir, manifest_tsv=manifest)


def _read(path):
    with open(path, newline='') as fh:
        reader = csv.DictReader(fh, delimiter='\t')
        return reader.fieldnames, list(reader)


def test_compute_end_to_end_default_regions(tmp_path):
    paths = _stage(tmp_path)
    # mRNA and 5UTR FASTAs are absent: skipped by default, not required.
    assert list(dn.get_input_paths(paths, {})) == [
        paths.manifest_tsv,
        paths.extract_dir / 'extracted_CDS.fa',
        paths.extract_dir / 'extracted_3UTR.fa',
    ]
    out = tmp_path / 'metrics' / dn.OUTPUT_FILENAME
    dn.compute(paths, {}, out)
    header, rows = _read(out)

    assert header[:5] == ['transcript_id', 'gene_id', 'region', 'length', 'n_dinuc']
    assert len(header) == 5 + 48
    assert 'dinuc_count_UA' in header and 'dinuc_density_CG' in header
    assert 'dinuc_rho_UG' in header
    assert not any('T' in c.split('_')[-1] for c in header[5:])

    # Region order follows DEFAULT_REGIONS; manifest order within a region.
    assert [(r['transcript_id'], r['region']) for r in rows] == [
        ('TX1.1', 'CDS'), ('TX2', 'CDS'), ('TX1.1', '3UTR')]
    cds1 = rows[0]
    assert cds1['gene_id'] == 'G1'
    assert cds1['length'] == '8' and cds1['n_dinuc'] == '7'
    assert cds1['dinuc_count_CG'] == '1'
    utr = rows[2]
    assert utr['dinuc_count_UU'] == '2' and utr['dinuc_count_AU'] == '1'
    assert utr['dinuc_rho_CG'] == 'NA'       # no C or G in AUUUA
    assert utr['dinuc_density_CG'] == '0.000000'


def test_explicit_regions_config(tmp_path):
    paths = _stage(tmp_path)
    cfg = {'regions': ['3UTR', '5UTR']}
    # Explicit regions are all reported, present or not, so the
    # orchestrator's pre-flight check catches a missing one.
    assert list(dn.get_input_paths(paths, cfg)) == [
        paths.manifest_tsv,
        paths.extract_dir / 'extracted_3UTR.fa',
        paths.extract_dir / 'extracted_5UTR.fa',
    ]
    out = tmp_path / 'out.tsv'
    dn.compute(paths, {'regions': ['3UTR']}, out)
    _, rows = _read(out)
    assert [r['region'] for r in rows] == ['3UTR']


# --- Population baseline on real data --------------------------------------

def _baseline_dir() -> Path:
    env = os.environ.get('BASELINE_EXTRACT_DIR')
    if env:
        return Path(env)
    return REPO_ROOT / 'runs' / 'human_all' / 'extracted_regions'


@pytest.mark.parametrize('region,cg_max,ua_max', [
    ('CDS', 0.6, 0.7),
    ('3UTR', 0.4, 0.8),
])
def test_mammalian_baseline(region, cg_max, ua_max):
    """Mean per-transcript Burge rho: CpG and UpA depleted, UpG and CpA
    enriched (human_all: CDS CG 0.47 / UA 0.53; 3'UTR CG 0.25 / UA 0.70)."""
    fa = _baseline_dir() / f'extracted_{region}.fa'
    if not fa.exists():
        pytest.skip(f'baseline FASTA not found: {fa}')
    from lib.gff import iter_fasta
    rhos = {d: [] for d in ('CG', 'TA', 'TG', 'CA')}
    for _, seq in iter_fasta(fa):
        f = dn.dinucleotide_features(seq)
        for d in rhos:
            if f['rho'][d] is not None:
                rhos[d].append(f['rho'][d])
    m = {d: mean(v) for d, v in rhos.items()}
    assert m['CG'] < cg_max, m
    assert m['TA'] < ua_max, m
    assert m['TG'] > 1.1, m
    assert m['CA'] > 1.1, m
