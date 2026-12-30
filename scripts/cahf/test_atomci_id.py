"""Tests of atomci_id (pytest scripts/cahf). The fast tests need Python only (CSF counting, configuration rules,
parsers, errors); the doctor test runs ATOMCI and acfs and is skipped without $ATOMCI_HOME and c/build."""
import json
import os
import subprocess
import sys

import pytest

import atomci_id as A

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPT = os.path.join(HERE, 'atomci_id.py')
REPO = os.path.dirname(os.path.dirname(HERE))
SAPPORO_NBF = [10, 8, 6, 4, 3, 2]


def configs(tmp_path, refs, maxh=4, kd=99, nbf=SAPPORO_NBF):
    d = tmp_path / 'run'
    d.mkdir()
    (d / 'orbitals.json').write_text(json.dumps(dict(nbf=nbf, positions={})))
    r = subprocess.run([sys.executable, SCRIPT, 'configs', '--dir', str(d), '--maxh', str(maxh), '--kd', str(kd)]
                       + sum((['--config', c] for c in refs), []), capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return json.loads((d / 'configs.json').read_text()), r.stdout


def test_shell_terms_d3():
    # d3: 2P 2D(2) 2F 2G 2H 4P 4F
    t = A.shell_terms(2, 3)
    assert t == {(2, 1): 1, (2, 2): 2, (2, 3): 1, (2, 4): 1, (2, 5): 1, (4, 1): 1, (4, 3): 1}
    assert sum((m * (2 * L + 1)) * n for (m, L), n in t.items()) == 120      # C(10, 3) determinants


def test_shell_terms_complement():
    for l, q in ((1, 2), (2, 2), (2, 4), (3, 3)):
        assert A.shell_terms(l, q) == A.shell_terms(l, 4 * l + 2 - q)


@pytest.mark.parametrize('refs,maxh,kd,csf', [
    (['[Ar] 3d3', '[Ar] 3d2 4s1'], 4, 99, {'0': 9090}),                                    # V III (acfs: 9090)
    (['[Ar] 3d6', '[Ar] 3d5 4s1'], 2, 4, {'0': 92626}),                                    # Fe III (acfs: 92626)
    (['[Ar] 3d4', '[Ar] 3d3 4s1', '[Ar] 3d3 4p1'], 4, 99, {'0': 26869, '1': 42774}),       # Mn IV (acfs)
])
def test_level1_csf_counts_match_acfs(tmp_path, refs, maxh, kd, csf):
    cf, out = configs(tmp_path, refs, maxh, kd)
    assert {p: v['csf'] for p, v in cf['csf_counts']['level1'].items()} == csf
    assert 'estimate' in out


def test_default_nlev():
    occ = lambda s: [(k[0], k[1], q) for k, q in A.parse(s).items()]
    assert A.default_nlev([occ('[Ar] 3d4'), occ('[Ar] 3d3 4s1')]) == 10
    assert A.default_nlev([occ('[Ar] 3d3 4p1')]) == 11          # 3D° six times


def test_default_nlev_fine():
    # J blocks hold many LS terms: 3d4 + 3d3 4s has 18 levels of J = 2, 3d3 4p has more
    occ = lambda s: [(k[0], k[1], q) for k, q in A.parse(s).items()]
    perJ = lambda refs: {int(k.split('/')[0]) / 2: v for k, v in A.csf_counts([occ(r) for r in refs])['j_blocks'].items()}
    even, odd = perJ(['[Ar] 3d4', '[Ar] 3d3 4s1']), perJ(['[Ar] 3d3 4p1'])
    assert sum(even.values()) == 34 + 38 and sum(odd.values()) == 110      # Cr III level 0
    assert even[2.0] == 18
    assert A.default_nlev_fine(even) == 21
    assert A.default_nlev_fine(odd) == max(odd.values()) + 3
    assert A.default_nlev_fine({0.5: 2}) == 10


def test_nlev_level0():
    # level 0 must return every level of a configuration, or 'missing' of level 1 is counted against too few
    occ = lambda s: [(k[0], k[1], q) for k, q in A.parse(s).items()]
    assert A.nlev_level0(occ('[Ar] 3d3 4p1')) == 40
    assert A.nlev_level0(occ('[Ar] 3d5 4p1')) == 46
    assert A.nlev_level0(occ('[Ar] 3d5 4s1 4p1')) == 91


def test_missing_refs():
    assert A.missing_refs({'5D': 1, '3P': 4}, {'5D': 1, '3P': 3, '1K': 2}) == {'3P': 1}
    assert A.missing_refs({2.0: 18, 3.0: 14}, {2.0: 18, 3.0: 14}) == {}
    assert A.is_ref({'3d4': 0.40, '3d3 4s1': 0.55, 'other': 0.05}) and not A.is_ref({'3d4': 0.01, 'other': 0.99})


def test_parity_split(tmp_path):
    cf, _ = configs(tmp_path, ['[Ar] 3d3', '[Ar] 3d2 4s1', '[Ar] 3d2 4p1'])
    assert sorted(cf['level1']) == ['0', '1']
    assert [c['parity'] for c in cf['level0']] == [0, 0, 1]


@pytest.mark.parametrize('bad,code', [('[Ar] 3d3x', 2), ('[Kr] 4d1', 2), ('[Ar] 2d1', 2), ('[Ar] 3d11', 2)])
def test_input_errors(tmp_path, bad, code):
    d = tmp_path / 'run'
    d.mkdir()
    (d / 'orbitals.json').write_text(json.dumps(dict(nbf=SAPPORO_NBF, positions={})))
    r = subprocess.run([sys.executable, SCRIPT, 'configs', '--dir', str(d), '--config', bad],
                       capture_output=True, text=True)
    assert r.returncode == code
    assert 'atomci_id: error:' in r.stderr and 'atomci_id: hint:' in r.stderr


def test_missing_tape(tmp_path):
    r = subprocess.run([sys.executable, SCRIPT, 'run', '--dir', str(tmp_path)], capture_output=True, text=True)
    assert r.returncode == 2 and 'atomci_id tape' in r.stderr


def test_transitions_parser():
    text = """Transitions between printed levels (lower -> upper; S = |<||T||>|^2 in a.u., A in s^-1, E1 f of absorption):
J_lo   # J_up   # type     dE(cm-1)         S_length       S_velocity      f_length    f_velocity             A
 1/2   1  1/2   2   M1     5284.183  1.290725834e-02                                               2.568472e-02
 1/2   1  1/2   5   E1    69540.782  3.166052306e-01  6.596532799e-02  3.343891e-02  6.939677e-02  1.078632e+08
 4/2   3  6/2   1   E2    15561.836  1.957607562e+00                                               1.000457e-01
"""
    t = A.transitions(text)
    assert [(x[0], x[1], x[2], x[3], x[4]) for x in t] == [(1, 1, 1, 2, 'M1'), (1, 1, 1, 5, 'E1'), (4, 3, 6, 1, 'E2')]
    assert t[1][5][3] == pytest.approx(3.343891e-02)


def test_levels_parser_integer_and_half_J():
    text = """ 0/2   1  -1147.860095074099718 5D     0.9988
 3/2   2   -942.070369722170540 4P     0.9946  1.7327668055027  -4.0e-04   2.4e-04  -7.4e-05
"""
    lv = A.levels_indexed(text)
    assert lv[0][:4] == (0, 1, -1147.860095074099718, '5D') and lv[0][5] is None
    assert lv[1][0] == 3 and lv[1][5] == pytest.approx(1.7327668055027)


def test_estimate_scales():
    st = dict(csf=26869, ls_blocks={'3F': 2408, '3P': 2299, '1D': 300})
    e10, e40 = A.estimate(st, threads=2, nlev=10), A.estimate(st, threads=2, nlev=40)
    assert e40['ls_s'] > 1.3 * e10['ls_s']
    assert A.estimate(st, threads=4, nlev=10)['ls_s'] < e10['ls_s']


def test_physical_cores():
    assert 1 <= A.physical_cores() <= (os.cpu_count() or 1)


def test_physical_cores_without_sys(monkeypatch):
    # a container without /sys/devices/system/cpu: 2 cores with 2 threads each in /proc/cpuinfo
    import builtins, io
    info = '\n\n'.join(f'processor : {i}\nphysical id\t: 0\ncore id\t\t: {i % 2}\ncpu cores : 2' for i in range(4))
    real = builtins.open

    def no_sys(path):
        raise FileNotFoundError(path)
    monkeypatch.setattr(A.sys, 'platform', 'linux')
    monkeypatch.setattr(A.os, 'listdir', no_sys)
    monkeypatch.setattr(builtins, 'open', lambda f, *a, **k: io.StringIO(info) if f == '/proc/cpuinfo' else real(f, *a, **k))
    assert A.physical_cores() == 2


have_atomci = bool(os.environ.get('ATOMCI_HOME')) and os.path.exists(os.path.join(REPO, 'samples', 'native', 'sc.bas'))


@pytest.mark.skipif(not have_atomci, reason='needs ATOMCI_HOME, the C tools and samples/native')
def test_doctor_run(tmp_path):
    r = subprocess.run([sys.executable, SCRIPT, 'doctor', '--run', '--json'], cwd=tmp_path, capture_output=True, text=True,
                       timeout=600)
    d = json.loads(r.stdout)
    assert d['ok'], d
