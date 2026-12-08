"""Tests for metrics/codon_junction.py (P3-A1 codon-junction dinucleotides).

Three layers:

* **Hand-computed sequences** — short CDSs whose junctions, frequencies
  and odds ratios are worked out by hand, one rule per test (spec example,
  stop exclusion, internal stops, ambiguous bases, NA cases).
* **Properties on random CDSs** — frequencies sum to 1; appending a
  terminal stop never changes the result; results match a brute-force
  re-implementation.
* **End to end** — `compute()` on a staged manifest + FASTA: header,
  U-spelled column names, NA rows, gene_id normalisation.

Plus a population baseline on real human CDSs (mean rho CG and UA well
below 1, UG and CA above 1), which skips when the data is not present.
Point it at a CDS FASTA with CODON_JUNCTION_BASELINE_CDS, or it looks for
runs/human_all/extracted_regions/extracted_CDS.fa under the repo root.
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

from metrics import codon_junction as cj  # noqa: E402  (conftest sys.path)

REPO_ROOT = Path(__file__).resolve().parent.parent
STOPS = ('TAA', 'TAG', 'TGA')


def _freq(feats, label):
    return feats['freq'][label.replace('U', 'T')]


def _rho(feats, label):
    return feats['rho'][label.replace('U', 'T')]


# --- Hand-computed sequences -----------------------------------------------

def test_spec_example_gcc_gaa():
    """GCC-GAA: one junction, P3 = C, A1 = G → CG."""
    f = cj.junction_features('GCCGAA')
    assert f['n_valid'] == 1
    assert _freq(f, 'CG') == 1.0
    assert all(_freq(f, d) == 0.0 for d in cj.DINUCLEOTIDES if d != 'CG')
    assert _rho(f, 'CG') == 1.0
    # Every other pair has a zero marginal (P3 is only C, A1 is only G).
    assert all(_rho(f, d) is None for d in cj.DINUCLEOTIDES if d != 'CG')


def test_terminal_stop_excluded():
    """GAA|TAA would add an AU junction if the stop were kept."""
    f = cj.junction_features('GCCGAATAA')
    assert f['n_valid'] == 1
    assert _freq(f, 'AU') == 0.0
    assert f == cj.junction_features('GCCGAA')


@pytest.mark.parametrize('stop', STOPS)
def test_each_stop_codon_removed(stop):
    assert cj.junction_features('GCCGAA' + stop)['n_valid'] == 1


def test_non_stop_final_codon_kept():
    f = cj.junction_features('GCCGAAGGG')
    assert f['n_valid'] == 2
    assert _freq(f, 'CG') == 0.5 and _freq(f, 'AG') == 0.5


def test_internal_stop_kept_as_codon():
    """GCC TGA GAA (+TAG): internal UGA stays; junctions CU and AG."""
    f = cj.junction_features('GCCTGAGAATAG')
    assert f['n_valid'] == 2
    assert _freq(f, 'CU') == 0.5 and _freq(f, 'AG') == 0.5


def test_worked_odds_ratios():
    """AAC GAC GAT CAA → junctions CG, CG, UC.

    f_P3: C 2/3, U 1/3.  f_A1: G 2/3, C 1/3.
    rho_CG = (2/3) / (2/3 * 2/3) = 1.5
    rho_UC = (1/3) / (1/3 * 1/3) = 3
    rho_CC = 0 (both marginals non-zero → defined, zero)
    rho_AA = NA (no A at P3, no A at A1)
    """
    f = cj.junction_features('AACGACGATCAA')
    assert f['n_valid'] == 3
    assert math.isclose(_freq(f, 'CG'), 2 / 3)
    assert math.isclose(_freq(f, 'UC'), 1 / 3)
    assert math.isclose(_rho(f, 'CG'), 1.5)
    assert math.isclose(_rho(f, 'UC'), 3.0)
    assert _rho(f, 'CC') == 0.0
    assert _rho(f, 'UG') == 0.0
    assert _rho(f, 'AA') is None
    assert _rho(f, 'CA') is None   # A never at A1


def test_ambiguous_junction_dropped_from_numerator_and_denominator():
    """GCN|GAA|ACC: the NG junction is dropped; AA remains (n_valid 1)."""
    f = cj.junction_features('GCNGAAACC')
    assert f['n_valid'] == 1
    assert _freq(f, 'AA') == 1.0


def test_ambiguous_base_off_junction_ignored():
    """N at codon position 2 is not part of any junction."""
    f = cj.junction_features('GNCGAA')
    assert f['n_valid'] == 1
    assert _freq(f, 'CG') == 1.0


def test_no_valid_junctions_gives_all_na():
    f = cj.junction_features('GCNNAA')
    assert f['n_valid'] == 0
    assert all(v is None for v in f['freq'].values())
    assert all(v is None for v in f['rho'].values())


@pytest.mark.parametrize('seq', [
    'GCCGA',        # not a multiple of 3
    'GCCGAAT',      # not a multiple of 3, not trimmed
    'ATGTAA',       # one sense codon after stop removal
    'ATG',          # one codon
    'TAA',          # stop only
    '',             # empty
])
def test_undefined_sequences_return_none(seq):
    assert cj.junction_features(seq) is None


def test_lowercase_and_u_normalised():
    assert cj.junction_features('gccgaauaa') == cj.junction_features('GCCGAATAA')


# --- Properties on random CDSs ---------------------------------------------

def _random_cds(rng, n_codons, with_n=False):
    alphabet = 'ACGTN' if with_n else 'ACGT'
    weights = [1, 1, 1, 1, 0.05] if with_n else None
    body = ''.join(rng.choices(alphabet, weights=weights, k=3 * n_codons))
    # GCC before the stop: the last sense codon must not itself be a stop,
    # or the stop-removal property test would strip it too.
    return 'ATG' + body + 'GCC' + rng.choice(STOPS)


def _brute_force(seq):
    seq = seq.upper().replace('U', 'T')
    codons = [seq[i:i + 3] for i in range(0, len(seq), 3)]
    if codons[-1] in STOPS:
        codons = codons[:-1]
    juncs = [a[2] + b[0] for a, b in zip(codons, codons[1:])]
    juncs = [j for j in juncs if set(j) <= set('ACGT')]
    n = len(juncs)
    out = {}
    for d in cj.DINUCLEOTIDES:
        f = juncs.count(d) / n
        fp3 = sum(j[0] == d[0] for j in juncs) / n
        fa1 = sum(j[1] == d[1] for j in juncs) / n
        out[d] = (f, f / (fp3 * fa1) if fp3 and fa1 else None)
    return n, out


@pytest.mark.parametrize('seed', range(20))
def test_random_cds_properties(seed):
    rng = random.Random(seed)
    seq = _random_cds(rng, rng.randint(2, 400), with_n=seed % 2 == 1)
    f = cj.junction_features(seq)

    assert math.isclose(sum(f['freq'].values()), 1.0, abs_tol=1e-6)

    # Removing the terminal stop never changes anything.
    assert f == cj.junction_features(seq[:-3])

    n, expected = _brute_force(seq)
    assert f['n_valid'] == n
    for d, (ef, er) in expected.items():
        assert math.isclose(f['freq'][d], ef)
        if er is None:
            assert f['rho'][d] is None
        else:
            assert math.isclose(f['rho'][d], er)


# --- End to end -------------------------------------------------------------

def test_compute_end_to_end(tmp_path):
    extract_dir = tmp_path / 'extract'
    extract_dir.mkdir()
    (extract_dir / 'extracted_CDS.fa').write_text(
        '>gene:G1_TX1.1_CDS\nGCCGAA\nTAA\n'      # multi-line record
        '>G2_TX2_CDS\nGCCGA\n'                   # not a multiple of 3
        '>G4_TX4_CDS\nAACGACGATCAATGA\n'
    )
    manifest = tmp_path / 'manifest.tsv'
    manifest.write_text(
        'seqname\tgene_id\ttranscript_id\tregion\tlength\n'
        'x\tgene:G1\tTX1.1\tmRNA\t20\n'
        'x\tgene:G1\tTX1.1\tCDS\t9\n'
        'x\tG2\tTX2\tmRNA\t5\n'
        'x\tG3\tTX3\tmRNA\t50\n'                  # non-coding: no CDS record
        'x\tG4\tTX4\tmRNA\t15\n'
    )
    paths = SimpleNamespace(extract_dir=extract_dir, manifest_tsv=manifest)
    out = tmp_path / 'metrics' / cj.OUTPUT_FILENAME

    assert list(cj.get_input_paths(paths, {})) == [
        extract_dir / 'extracted_CDS.fa', manifest]
    cj.compute(paths, {}, out)

    with open(out, newline='') as fh:
        reader = csv.DictReader(fh, delimiter='\t')
        header = reader.fieldnames
        rows = {r['transcript_id']: r for r in reader}

    assert header[:3] == ['transcript_id', 'gene_id', 'cds_junc_n_valid']
    assert len(header) == 3 + 32
    assert 'cds_junc_freq_UA' in header and 'cds_junc_rho_UG' in header
    assert not any('T' in c.split('_')[-1] for c in header[3:])

    assert list(rows) == ['TX1.1', 'TX2', 'TX3', 'TX4']   # manifest order
    assert rows['TX1.1']['gene_id'] == 'G1'
    assert rows['TX1.1']['cds_junc_n_valid'] == '1'
    assert rows['TX1.1']['cds_junc_freq_CG'] == '1.000000'
    assert rows['TX1.1']['cds_junc_rho_CG'] == '1.000000'
    assert rows['TX1.1']['cds_junc_rho_AA'] == 'NA'

    for tid in ('TX2', 'TX3'):
        assert all(rows[tid][c] == 'NA' for c in header[2:]), tid
    assert rows['TX3']['gene_id'] == 'G3'

    assert rows['TX4']['cds_junc_n_valid'] == '3'
    assert rows['TX4']['cds_junc_rho_CG'] == '1.500000'
    assert rows['TX4']['cds_junc_rho_UC'] == '3.000000'


# --- Population baseline on real data --------------------------------------

def _baseline_fasta() -> Path:
    env = os.environ.get('CODON_JUNCTION_BASELINE_CDS')
    if env:
        return Path(env)
    return REPO_ROOT / 'runs' / 'human_all' / 'extracted_regions' / 'extracted_CDS.fa'


def test_mammalian_baseline():
    """Mean per-transcript rho: CG and UA well below 1, UG and CA above 1."""
    fa = _baseline_fasta()
    if not fa.exists():
        pytest.skip(f'baseline CDS FASTA not found: {fa}')

    rhos = {d: [] for d in ('CG', 'TA', 'TG', 'CA')}
    for _, seq in cj._iter_fasta(fa):
        f = cj.junction_features(seq)
        if f is None:
            continue
        for d in rhos:
            if f['rho'][d] is not None:
                rhos[d].append(f['rho'][d])
    assert all(len(v) > 1000 for v in rhos.values())

    means = {d: mean(v) for d, v in rhos.items()}
    assert means['CG'] < 0.6, means
    assert means['TA'] < 0.75, means
    assert means['TG'] > 1.1, means
    assert means['CA'] > 1.1, means
