"""Tests of cahf (pytest scripts/cahf). Fast tests need numpy and scipy only; the paper test reads
heff/examples; the ATOMCI tests run the installed ATOMCI ($ATOMCI_HOME) and acfs (c/build) and are skipped
without them. All systems are small (B, Cr ions, single configurations; < 1 min each on a laptop)."""
import json
import os
import re
import shutil
import struct
import subprocess

import numpy as np
import pytest

import cahf

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
HEFF = os.path.join(REPO, 'heff')
CR_BAS = os.path.join(HEFF, 'basis', 'cr.bas')
B_BAS = os.path.join(HEFF, 'basis', 'b_sapporo_tzp2012d.bas')
DECK_DIR = os.path.join(HEFF, 'examples', 'cr3_n3h1', 'inputs', 'inputs', 'vcm_d3_4Fe_cr15n3')
PAPER_NO = os.path.join(HEFF, 'examples', 'cr3_mrci', 'inputs', 'runs', 'vq_orb_cr15n3', 'be.NO')
ATOMCI_HOME = os.environ.get('ATOMCI_HOME')
ACFS = os.path.join(REPO, 'c', 'build', 'acfs')
have_atomci = bool(ATOMCI_HOME) and os.path.exists(os.path.join(ATOMCI_HOME or '', 'bin', 'atomci')) and \
    os.path.exists(ACFS)


def args(basis, z, configs, weights=None, out=None, deck=None):
    return cahf.argparse.Namespace(basis=basis, z=z, config=configs, weight=weights, virtual=None, gtol=1e-7,
                                   out=out, deck=deck, quiet=True)


# ---------------------------------------------------------------- fast

def test_w3():
    assert cahf.w3(2, 2, 2) == pytest.approx(2 / 35)
    assert cahf.w3(1, 2, 1) == pytest.approx(2 / 15)
    assert cahf.w3(0, 2, 2) == pytest.approx(1 / 5)
    assert cahf.w3(1, 1, 1) == 0.0


def test_parse_config():
    c = cahf.parse_config('[Ar] 3d2 4s1')
    assert c[(3, 2)] == 2 and c[(4, 0)] == 1 and c[(3, 1)] == 6 and len(c) == 7
    with pytest.raises(ValueError):
        cahf.parse_config('3d11')


def test_model_coefficients():
    md = cahf.Model([cahf.parse_config('[Ar] 3d4'), cahf.parse_config('[Ar] 3d3 4s1')], [1, 1])
    i4s, i3d = md.shells.index((4, 0)), md.shells.index((3, 2))
    assert md.A[i4s] == 0.5 and md.A[i3d] == 3.5
    assert md.B[i3d] == pytest.approx(0.5 * 6 + 0.5 * 3)      # <q(q-1)/2>
    assert md.C[i3d, i4s] == pytest.approx(0.5 * 3)             # <q_3d q_4s>
    assert not md.closed[i4s] and md.closed[md.shells.index((1, 0))]


@pytest.mark.skipif(not os.path.exists(B_BAS), reason='heff/basis missing')
def test_b_2p_equals_atomci_mcscf():
    """B 2s2 2p: the configuration average is the 2P term; ATOMCI 1.1.0 MCSCF of one CSF gives -24.52559000."""
    res, _ = cahf.run(args(B_BAS, 5, ['1s2 2s2 2p1']))
    assert res['E_average'] == pytest.approx(-24.52559000, abs=2e-8)


@pytest.mark.skipif(not os.path.exists(DECK_DIR), reason='heff/examples missing')
def test_patch_deck():
    deck = open(os.path.join(DECK_DIR, 'be.deck')).read()
    nbf = [10, 8, 6, 4, 3, 2]
    basvc = ''.join(' 0.0\n' * n * n + ' )\n' for n in nbf)
    out, notes = cahf.patch_deck(deck, basvc, nbf)
    assert re.search(r'(?i)itvci=0', out) and '&BASVC' in out and not re.search(r'(?im)^\s*&get', out)
    assert 'STATUS=OLD' not in [l for l in out.splitlines() if l.startswith('OPEN UNIT=27')][0]
    with pytest.raises(ValueError):
        cahf.patch_deck(deck, basvc, [10, 8, 6, 4, 3])


# ---------------------------------------------------------------- the paper's orbitals

def read_be_no(path, nbf):
    b = open(path, 'rb').read()
    rec, i = [], 0
    while i < len(b):
        n = struct.unpack('<i', b[i:i + 4])[0]
        rec.append(b[i + 4:i + 4 + n])
        i += 8 + n
    return {l: np.frombuffer(rec[1 + l][4:], '<f8').reshape(n, n).T for l, n in enumerate(nbf)}


@pytest.mark.skipif(not os.path.exists(PAPER_NO), reason='heff/examples missing')
def test_reproduces_paper_orbitals_cr3_d3():
    """[Ar] 3d3, Z = 24, Sapporo-QZP-2012-diffuse, default virtuals = the orbitals of the heff/ work (cr15n3)."""
    res, st = cahf.run(args(CR_BAS, 24, ['[Ar] 3d3']))
    R = read_be_no(PAPER_NO, st.bs.nbf)
    for l in R:
        C = st.C[l]
        sg = np.sign(np.sum(C * R[l], 0))
        assert np.abs(C * sg - R[l]).max() < 5e-6, l          # the paper's set was converged to 1e-10 Eh


# ---------------------------------------------------------------- with ATOMCI and acfs

def term_average(text):
    L = 'SPDFGHIK'
    num = den = 0.0
    for line in text.splitlines():
        m = re.match(r'^(\d)([A-Z])\s+\d+\s+(-?\d+\.\d+)', line)
        if m:
            g = int(m.group(1)) * (2 * L.index(m.group(2)) + 1)
            num += g * float(m.group(3))
            den += g
    return num / den, den


@pytest.mark.skipif(not have_atomci, reason='needs ATOMCI_HOME and c/build/acfs')
@pytest.mark.parametrize('configs, cfgs', [
    (['[Ar] 3d3'], ['28*2 29*6 30*3']),
    (['[Ar] 3d4', '[Ar] 3d3 4s1'], ['28*2 29*6 30*4', '7*1 28*2 29*6 30*3']),
])
def test_term_average_with_atomci(tmp_path, configs, cfgs):
    """cahf orbitals -> ATOMCI (the heff Cr3+ deck, &BASVC) -> acfs: the (2S+1)(2L+1)-weighted average of the
    LS term energies of each configuration, averaged with the weights, is cahf's E_average (to the grid, 1e-9).
    In the tape's orbital list 7 = 11S (column 4 of s: 4s), 28-30 = 3s 3p 3d."""
    for f in ('be.csf',):
        shutil.copy(os.path.join(DECK_DIR, f), tmp_path)
    shutil.copy(CR_BAS, tmp_path)
    os.symlink(os.path.join(ATOMCI_HOME, 'CFPTBL'), tmp_path / 'CFPTBL')
    deck = open(os.path.join(DECK_DIR, 'be.deck')).read().replace('nrnfg=1,0,1,1,0,1,1,1,', 'nrnfg=1,0,1,1,0,1,0,0,')
    (tmp_path / 'in.deck').write_text(deck)
    res, _ = cahf.run(args(CR_BAS, 24, configs, out=str(tmp_path / 'o'), deck=str(tmp_path / 'in.deck')))
    subprocess.run(os.path.join(ATOMCI_HOME, 'bin', 'atomci'), stdin=open(tmp_path / 'o.deck'),
                   stdout=open(tmp_path / 'be.out', 'w'), stderr=subprocess.STDOUT, cwd=tmp_path, check=True)
    av = []
    for k, c in enumerate(cfgs):
        (tmp_path / f'c{k}.cfg').write_text(c + '\n')
        out = subprocess.run([ACFS, '-', 'fort.15', 'fort.16', 'fort.18', 'fort.21', f'c{k}.cfg', '40', 'noso', 'ls'],
                             cwd=tmp_path, capture_output=True, text=True, check=True).stdout
        av.append(term_average(out)[0])
    assert np.mean(av) == pytest.approx(res['E_average'], abs=2e-9)
