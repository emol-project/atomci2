"""Tests of bse2atomci (pytest scripts/cahf): the Basis Set Exchange file of Cr Sapporo-QZP-2012-diffuse
(GAMESS-US) converts to heff/basis/cr.bas exactly (apart from the title line)."""
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))


def test_cr_matches_heff(tmp_path):
    out = tmp_path / 'cr.bas'
    r = subprocess.run([sys.executable, os.path.join(HERE, 'bse2atomci.py'),
                        os.path.join(HERE, 'testdata', 'cr_sapporo_qzp2012d.gamess'), '-o', str(out)],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert '[10, 8, 6, 4, 3, 2]' in r.stdout
    got = out.read_text().splitlines()
    ref = open(os.path.join(REPO, 'heff', 'basis', 'cr.bas')).read().splitlines()
    assert got[0].startswith('" Cr  Sapporo-QZP-2012-diffuse')
    assert got[1:] == ref[1:]
    assert max(len(l) for l in got) <= 80


def test_sp_shell_split(tmp_path):
    src = tmp_path / 'x.gamess'
    src.write_text('$DATA\nCARBON\nL   2\n1   3.0   0.5   0.4\n2   1.0   0.6   0.7\n$END\n')
    r = subprocess.run([sys.executable, os.path.join(HERE, 'bse2atomci.py'), str(src)], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    lines = r.stdout.splitlines()
    assert lines[1].split()[:2] == ['S', '2'] and lines[4].split()[:2] == ['P', '2']
    assert lines[-1] == ' ))'
