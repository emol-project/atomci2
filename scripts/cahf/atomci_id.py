#!/usr/bin/env python3
"""atomci_id: run ATOMCI2 (Fortran ATOMCI + acfs) for the identification of the levels of 3d-element ions.

  atomci_id.py tape    --z Z --basis B.bas --orbitals PREFIX --dir DIR
  atomci_id.py configs --dir DIR --config "[Ar] 3d2 4s1" [--config ...] [--maxh 4] [--kd 99]
  atomci_id.py run     --dir DIR [--level 0|1] [--fine] [--nlev N] [--nlev-fine N] [--emax CM]
  atomci_id.py doctor  [--run] [--json]

tape: an ATOMCI deck for the tape and the integrals of acfs, from the pattern that was tested (heff Cr3+ deck):
  closed 1s 2s 2p, open 3s 3p 3d, and every other basis column a virtual named 11X, 12X, ... (X = S P D F G H).
  An orbital (n, l) of cahf (PREFIX.basvc / .npz, columns occupied in n order) is the column n - l - 1 of l, so
  4s = 11S, 4p = 11P, 4d = 11D, 5s = 12S. acfs takes only the orbital list and the integral addresses from the
  tape and builds its own CSFs, so one tape serves every configuration over these orbitals, of any charge.
  Runs: ATOMCI (AI, WF, TR, EX) -> DIR/fort.15 16 18 21, and DIR/orbitals.json (name -> acfs position).
configs: the configuration lists of level 0 (each configuration of P, separately) and level 1 (from all the
  references of one parity together: 3s3p holes into the valence (<= maxh), 3p -> f, one valence electron ->
  virtual of the same parity of l, two valence electrons -> a pair of one l, using kd virtuals per l) ->
  DIR/configs.json. Configurations are written as "[Ar] 3d2 4s1", "[Ar] 3d1 4s2", "[Ar] 3d2 4p1".
run: acfs; level 0: per configuration, LS terms (noso ls) and levels (so2 ss); level 1: LS terms per parity
  (noso ls), and with --fine also the levels (so2 ss; much slower). Tables in cm-1 relative to the lowest level-0
  term: DIR/level0.txt, DIR/level1.txt. The number of roots follows level 0 (--nlev per LS block, --nlev-fine per
  J block); a note is printed, and 'missing' set in level1.json, if a reference term or level was not found.
doctor: checks Python, numpy, scipy, ATOMCI_HOME, acfs, nfte_dump, cahf; --run adds a calculation of Sc III
  (samples/native/sc.bas, 3d / 4s / 4p) compared with stored results (about a minute).
Outputs: the tables (*.txt) are for people; the same numbers are in level0.json / level1.json (schema 1) for
  programs. configs.json has the CSF counts and a rough time estimate; DIR/run.json records every step
  (versions, inputs with SHA-256, options, host, wall time). Errors: one line, a hint line, exit code 2 (input),
  3 (environment), 4 (a program failed).
Environment: ATOMCI_HOME (bin/atomci, CFPTBL), ACFS (path of acfs and nfte_dump directory; default c/build of the
repository next to this script), OMP_NUM_THREADS.
"""
import argparse, json, os, re, shutil, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
H = 219474.6313632


def load_cahf():
    """cahf.py next to this script (repository), or 'cahf' (installed by make install as $ATOMCI_HOME/bin/cahf)."""
    if os.path.exists(os.path.join(HERE, 'cahf.py')):
        import cahf                       # an ImportError here is cahf's own (numpy, scipy): let it show
        return cahf
    else:
        import importlib.machinery, importlib.util
        f = os.path.join(HERE, 'cahf')
        if not os.path.exists(f):
            sys.exit('cahf.py not found next to atomci_id')
        ld = importlib.machinery.SourceFileLoader('cahf', f)
        m = importlib.util.module_from_spec(importlib.util.spec_from_loader('cahf', ld))
        ld.exec_module(m)
        return m

VERSION = '0.3'
SCHEMA = 1                            # version of the JSON files (level0.json, level1.json, configs.json, run.json)
EXIT_INPUT, EXIT_ENV, EXIT_PROGRAM = 2, 3, 4


def die(msg, hint=None, code=EXIT_INPUT):
    """One error line, one line on what to do next; exit code 2 input, 3 environment, 4 a program failed."""
    print(f'atomci_id: error: {msg}', file=sys.stderr)
    if hint:
        print(f'atomci_id: hint: {hint}', file=sys.stderr)
    sys.exit(code)


def need(path, hint):
    if not os.path.exists(path):
        die(f'{path} not found', hint)
    return path


def sha256(path):
    import hashlib
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


def git_rev():
    for d in (HERE, os.path.join(os.environ.get('ATOMCI_HOME', ''), '..')):
        try:
            r = subprocess.run(['git', '-C', d, 'describe', '--always', '--dirty', '--tags'], capture_output=True,
                               text=True, timeout=10)
            if r.returncode == 0 and r.stdout.strip():
                return r.stdout.strip()
        except Exception:
            pass
    return None


def record(dirn, step, args, t0, **extra):
    """Append one step to DIR/run.json: what was run, with which programs and inputs, and how long it took."""
    import platform, time
    p = os.path.join(dirn, 'run.json')
    try:
        doc = json.load(open(p))
    except Exception:
        doc = {'schema': SCHEMA, 'tool': 'atomci_id', 'steps': []}
    doc['steps'].append(dict(step=step, atomci_id=VERSION, repository=git_rev(),
                             time=time.strftime('%Y-%m-%dT%H:%M:%S%z'), wall_s=round(time.time() - t0, 2),
                             argv=sys.argv[1:], args={k: v for k, v in vars(args).items() if k != 'func'},
                             host=dict(system=platform.system(), machine=platform.machine(), cpus=os.cpu_count(),
                                       omp_num_threads=os.environ.get('OMP_NUM_THREADS'),
                                       python=platform.python_version()), **extra))
    json.dump(doc, open(p, 'w'), indent=1)


# ------------------------------------------------------------------------------------------------ CSF counts
_TERMS = {}


def shell_terms(l, q):
    """{(2S+1, L): multiplicity} of the shell l^q (determinant counting)."""
    import itertools
    key = (l, q)
    if key in _TERMS:
        return _TERMS[key]
    so = [(ml, ms) for ml in range(-l, l + 1) for ms in (1, -1)]
    tab = {}
    for c in itertools.combinations(range(len(so)), q):
        ML = sum(so[i][0] for i in c); MS = sum(so[i][1] for i in c)      # MS in units of 1/2
        tab[(ML, MS)] = tab.get((ML, MS), 0) + 1
    out = {}
    for L in range(l * q, -1, -1):
        for S2 in range(q, -1, -2):
            n = tab.get((L, S2), 0) - tab.get((L + 1, S2), 0) - tab.get((L, S2 + 2), 0) + tab.get((L + 1, S2 + 2), 0)
            if n > 0:
                out[(S2 + 1, L)] = n
    _TERMS[key] = out
    return out


def couple(a, b):
    out = {}
    for (m1, L1), n1 in a.items():
        for (m2, L2), n2 in b.items():
            for S2 in range(abs(m1 - m2), m1 + m2 - 1, 2):
                for L in range(abs(L1 - L2), L1 + L2 + 1):
                    out[(S2 + 1, L)] = out.get((S2 + 1, L), 0) + n1 * n2
    return out


def csf_counts(occs):
    """CSFs per (2S+1, L) and per 2J of a list of configurations (each a list of (n, l, q))."""
    ls = {}
    for occ in occs:
        t = {(1, 0): 1}
        for n, l, q in occ:
            if 0 < q < 4 * l + 2:
                t = couple(t, shell_terms(l, q))
        for k, v in t.items():
            ls[k] = ls.get(k, 0) + v
    j = {}
    for (m, L), v in ls.items():
        S2 = m - 1
        for J2 in range(abs(2 * L - S2), 2 * L + S2 + 1, 2):
            j[J2] = j.get(J2, 0) + v
    return dict(csf=sum(ls.values()), max_ls_block=max(ls.values()), max_j_block=max(j.values()),
                ls_blocks={f'{m}{LETL[L] if L < len(LETL) else "[%d]" % L}': v for (m, L), v in sorted(ls.items())},
                j_blocks={f'{J2}/2': v for J2, v in sorted(j.items())})


LETL = 'SPDFGHIKLMNOQRTUV'


BENCH_REF_S = 1.28        # doctor's benchmark (Sc, [Ar] 3d2 + 3d1 4s1, 3245 CSFs, LS) on the reference machine, 2 threads


def physical_cores():
    """Physical cores (hyper-threads not counted): the number of threads worth giving to acfs."""
    try:
        if sys.platform == 'darwin':
            return int(subprocess.run(['sysctl', '-n', 'hw.physicalcpu'], capture_output=True, text=True).stdout)
        sib = set()
        base = '/sys/devices/system/cpu'
        for d in os.listdir(base):
            f = os.path.join(base, d, 'topology', 'thread_siblings_list')
            if re.match(r'^cpu\d+$', d) and os.path.exists(f):
                sib.add(open(f).read().strip())
        if sib:
            return len(sib)
    except Exception:
        pass
    try:                                              # containers may hide /sys/devices/system/cpu
        ids = set()
        for block in open('/proc/cpuinfo').read().split('\n\n'):
            d = dict(re.findall(r'^(physical id|core id)\s*:\s*(\d+)', block, re.M))
            if len(d) == 2:
                ids.add((d['physical id'], d['core id']))
        if ids:
            return len(ids)
    except Exception:
        pass
    return os.cpu_count() or 1


def threads_used():
    th = int(os.environ.get('OMP_NUM_THREADS') or os.cpu_count() or 1)
    return max(1, min(th, physical_cores()))


def speed_cache():
    import socket
    return os.path.join(os.path.expanduser('~'), '.cache', 'atomci_id', f'speed-{socket.gethostname()}.json')


LOCAL_SPEED = 'atomci_id_speed.json'      # doctor --run writes it in the current directory too (sandboxes may drop ~)


def speed_factor():
    """Time on this machine / time on the reference machine at the same threads (from doctor --run)."""
    v = os.environ.get('ATOMCI_ID_SPEED')
    if v:
        return float(v), 'ATOMCI_ID_SPEED'
    for f in (LOCAL_SPEED, os.path.join('..', LOCAL_SPEED), speed_cache()):
        try:
            return float(json.load(open(f))['speed']), f'doctor --run ({f})'
        except Exception:
            pass
    return None, None


def default_nlev(ref_occs):
    """Roots per LS block that run keeps by default: the number of terms of that LS over the references + 5."""
    cnt = {}
    for occ in ref_occs:
        for k, v in csf_counts([occ])['ls_blocks'].items():
            cnt[k] = cnt.get(k, 0) + v
    return max(10, max(cnt.values(), default=0) + 5)


def default_nlev_fine(levels_per_J):
    """Roots per J block for --fine: the number of level-0 levels of that J in the parity + 3. A J block holds many
    LS terms (3d4 + 3d3 4s has 18 levels of J = 2 but at most 4 terms of one LS), so --nlev is too small for it."""
    return max(10, max(levels_per_J.values(), default=0) + 3)


def nlev_level0(occ):
    """Roots per block at level 0: all of them. 40 is enough for most configurations, but 3d5 4p has 46 levels of
    J = 3 and 3d5 4s 4p 91; a level left out here would also be left out of the count that level 1 is checked with."""
    c = csf_counts([occ])
    return max(40, max(c['ls_blocks'].values(), default=0), max(c['j_blocks'].values(), default=0))


def missing_refs(want, got):
    """{block: number of reference terms (or levels) of level 0 that level 1 did not return}"""
    return {k: n - got.get(k, 0) for k, n in sorted(want.items()) if got.get(k, 0) < n}


def is_ref(cw):
    """a root that belongs to the reference configurations (their weights together above 0.5)"""
    return sum(v for k, v in cw.items() if k != 'other') > 0.5


def estimate(st, threads=None, nlev=10):
    """Wall time (s) of acfs for one CSF list: from runs on the reference machine (2 cores; Ti II, V III, Cr IV,
    Fe III, Mn IV; 5 000 - 93 000 CSFs), scaled to the threads used (physical cores at most) and by the speed
    of this machine measured by doctor --run. Uncertain by a factor of about 3."""
    th = threads or threads_used()
    n = st['csf']
    sp, src = speed_factor()
    sc = 2.0 / max(1, min(th, 16)) * (sp or 1.0)
    # LS: setting up the matrices, plus Davidson for the blocks of 500 CSFs and more, which grows fast with the
    # number of roots (Mn IV even, 26 869 CSFs, 2 threads: 24 / 33 / 64 / 172 s for 1 / 10 / 20 / 40 roots)
    big = sum(v for v in st['ls_blocks'].values() if v >= 500)
    ls = (10.0 * (n / 1e4) ** 1.5 + 11.0 * (big / 23218) * (nlev / 10) ** 1.9) * sc
    # --fine: Cr IV 5 412 CSFs 108 s and Ti III 12 105 ~480 s (macOS, 4 threads); V II 29 157 and 68 947 CSFs
    # ~700 and ~2 600 s (Debian test machine, 2 threads, speed 0.62): about N^1.3 (N^2 overestimated V II 5-7 times)
    fine = 200.0 * (n / 5412) ** 1.3 * sc
    note = (f'speed of this machine x{sp:.2f} ({src})' if sp else
            'machine speed not measured: run atomci_id doctor --run (estimate may be several times off)')
    return dict(threads=th, nlev=nlev, ls_s=round(max(ls, 0.5), 1), fine_s=round(max(fine, 1.0), 1), speed=sp,
                note='rough (factor ~3); ' + note)


def human(t):
    return f'{t:.0f} s' if t < 120 else (f'{t / 60:.0f} min' if t < 7200 else f'{t / 3600:.1f} h')
LET = 'SPDFGH'
NOCC_T = [3, 2, 1, 0, 0, 0]          # template: columns of 1s 2s 3s / 2p 3p / 3d
CORE = {(1, 0), (2, 0), (2, 1)}
OPEN = [(3, 0), (3, 1), (3, 2)]


def acfs_bin(name='acfs'):
    d = os.environ.get('ACFS') or os.path.join(os.path.dirname(os.path.dirname(HERE)), 'c', 'build')
    p = os.path.join(d, name) if os.path.isdir(d) else os.path.join(os.path.dirname(d), name)
    if not os.access(p, os.X_OK):
        die(f'{name} not found at {p}', 'build the C tools (make -C c in the ATOMCI2 checkout) and set ACFS to '
            'the directory with acfs and nfte_dump (c/build)', EXIT_ENV)
    return p


def atomci_home():
    home = os.environ.get('ATOMCI_HOME')
    if not home:
        die('ATOMCI_HOME is not set', 'make install in the ATOMCI2 checkout, then export ATOMCI_HOME=<checkout>/local',
            EXIT_ENV)
    for f in ('bin/atomci', 'CFPTBL'):
        if not os.path.exists(os.path.join(home, f)):
            die(f'{home}/{f} not found', 'ATOMCI_HOME must be the directory of make install (with bin/atomci, CFPTBL)',
                EXIT_ENV)
    return home


def orb_name(n, l):
    col = n - l - 1
    if col < NOCC_T[l]:
        return f'{n}{LET[l]}'
    return f'{11 + col - NOCC_T[l]}{LET[l]}'


# ------------------------------------------------------------------------------------------------ tape
def write_csf(path, nbf):
    rows = []
    for l, nb in enumerate(nbf):
        nv = nb - NOCC_T[l]
        rows.append('  '.join(f'{10 + nv - k}{LET[l]}' for k in range(nv)) if nv > 0 else '')
    w = max(len(r) for r in rows) + 16
    body = [r.rjust(w) for r in rows if r]
    body += ['  3S   3P   3D', '   1S 2S 2P'.ljust(60) + ')', '   1S 2S 2P'.ljust(60) + ')', ' ))',
             '  3S* 2  )  3P* 6  )  3D* 3  ))', ' )']
    open(path, 'w').write('\n'.join(body) + '\n')


def deck_text(z, nbf):
    mp = []
    for l, nb in enumerate(nbf):
        nv = nb - NOCC_T[l]
        mp += list(range(nb, NOCC_T[l], -1))                 # virtuals 1X.. (highest name first)
        mp += {0: [3, 1, 2], 1: [2, 1], 2: [1]}.get(l, [])   # open, then closed
    nb = ','.join(map(str, nbf))
    ind = '\n'.join(f'2,{l},1,{n},' for l, n in enumerate(nbf))
    return f"""OPEN UNIT=10 FILE=./CFPTBL BINARY STATUS=OLD
OPEN UNIT=27 FILE=be.NO BINARY STATUS=OLD
OPEN UNIT=3 FILE=basis.bas STATUS=OLD
OPEN UNIT=2 FILE=be.csf STATUS=UNKNOWN
OPEN UNIT=44 FILE=mcp.dat STATUS=UNKNOWN
END
 &cntl
nrnfg=1,0,1,1,0,1,0,0,
title=' atomci_id tape ',
 /
 &ai
z={z:g},
iunit=3,
ntype=2,
idprnt=0,
 /
 &wf
lrps=4000000,
ispin=4,
iorb=7,
ipar=0,
itnel=21,
iunit=2,
rule=0,
npflg=0,
 /
 &tr
nfaii=18,
itvci=1,
nsym={len(nbf)},
nob={nb},
nbf={nb},
mpob={','.join(map(str, mp))},
 /
 &get
nind={len(nbf)},
ivcs=27,
ind={ind}
 /
 &ex
retry=0,
 /
"""


def cmd_tape(a):
    import numpy as np, time
    t0 = time.time()
    cahf = load_cahf()
    need(a.basis, 'give the basis file in ATOMCI native format (--basis)')
    head = open(a.basis, errors='replace').readline()
    if 'QZP' not in head:
        print(f'note: the first line of {a.basis} does not say Sapporo-QZP ({head.strip()[:70]}); the guidelines and the '
              'benchmarks use Sapporo-QZP-2012-diffuse (heff/basis: v_qzp.bas for V, <el>.bas for Ti, Cr, Mn, Fe, Co)')
    for ext in ('.npz', '.basvc'):
        need(a.orbitals + ext, 'run cahf first: cahf --basis B --z Z --config ... --out PREFIX, then --orbitals PREFIX')
    home = atomci_home()
    os.makedirs(a.dir, exist_ok=True)
    z = np.load(a.orbitals + '.npz')
    nbf = [z[c].shape[0] for c in 'spdfgh' if c in z.files]
    if len(nbf) > 6 or nbf[0] < 3 or nbf[1] < 2 or nbf[2] < 1:
        die('the basis must have l <= 5 and at least 3 s, 2 p, 1 d functions', 'this tool is for 3d elements')
    shutil.copy(a.basis, os.path.join(a.dir, 'basis.bas'))
    cfp = os.path.join(a.dir, 'CFPTBL')
    if not os.path.exists(cfp):
        os.symlink(os.path.join(home, 'CFPTBL'), cfp)
    write_csf(os.path.join(a.dir, 'be.csf'), nbf)
    deck, notes = cahf.patch_deck(deck_text(a.z, nbf), open(a.orbitals + '.basvc').read(), nbf)
    open(os.path.join(a.dir, 'run.deck'), 'w').write(deck)
    with open(os.path.join(a.dir, 'run.deck')) as fi, open(os.path.join(a.dir, 'atomci.out'), 'w') as fo:
        rc = subprocess.run([os.path.join(home, 'bin', 'atomci')], stdin=fi, stdout=fo, stderr=subprocess.STDOUT,
                            cwd=a.dir).returncode
    for f in ('fort.15', 'fort.16', 'fort.18', 'fort.21'):
        if rc or not os.path.exists(os.path.join(a.dir, f)):
            tail = open(os.path.join(a.dir, 'atomci.out'), errors='replace').read()[-600:]
            die(f'ATOMCI failed (exit {rc}, {f} missing or incomplete); end of {a.dir}/atomci.out:\n{tail}',
                'check that --z matches the basis element and that the basis file is the ATOMCI native format',
                EXIT_PROGRAM)
    out = subprocess.run([acfs_bin('nfte_dump'), 'fort.15'], cwd=a.dir, capture_output=True, text=True,
                         check=True).stdout
    nwtn = re.search(r'^NWTN (.*)$', out, re.M).group(1).split()
    # NWTN lists n:2l+1 in tape order; names in the same order as be.csf (virtuals per l, then 3S 3P 3D, core)
    names = []
    for l, nb in enumerate(nbf):
        names += [f'{10 + (nb - NOCC_T[l]) - k}{LET[l]}' for k in range(nb - NOCC_T[l])]
    names += ['3S', '3P', '3D', '1S', '2S', '2P']
    if len(names) != len(nwtn):
        die(f'orbital list mismatch: {len(names)} names, NWTN {len(nwtn)}', 'report this (a bug of atomci_id)',
            EXIT_PROGRAM)
    for nm, t in zip(names, nwtn):
        k, d = t.split(':')
        assert int(d) == 2 * LET.index(nm[-1]) + 1 and int(k) == int(nm[:-1]), (nm, t)
    pos = {nm: i + 1 for i, nm in enumerate(names)}
    json.dump(dict(z=a.z, basis=a.basis, orbitals=a.orbitals, nbf=nbf, positions=pos),
              open(os.path.join(a.dir, 'orbitals.json'), 'w'), indent=1)
    record(a.dir, 'tape', a, t0, basis_sha256=sha256(a.basis), orbitals_sha256=sha256(a.orbitals + '.basvc'),
           nbf=nbf)
    print(f'tape written in {a.dir}: {len(names)} orbitals, nbf {nbf}')


# ------------------------------------------------------------------------------------------------ configs
CORES = {'Ar': '1s2 2s2 2p6 3s2 3p6', 'Ne': '1s2 2s2 2p6'}


def parse(s):
    s = s.strip()
    s0 = s
    m = re.match(r'^\[(\w+)\]\s*(.*)$', s)
    if m:
        if m.group(1) not in CORES:
            die(f'unknown core [{m.group(1)}] in "{s0}"', 'use [Ar] (or [Ne]), e.g. "[Ar] 3d2 4s1"')
        s = CORES[m.group(1)] + ' ' + m.group(2)
    occ = {}
    for t in s.split():
        m = re.match(r'^(\d+)([spdfgh])(\d+)?$', t)
        if not m:
            die(f'cannot read "{t}" in "{s0}"', 'write configurations as "[Ar] 3d2 4s1" (n, l letter, occupation)')
        n, l, q = int(m.group(1)), 'spdfgh'.index(m.group(2)), int(m.group(3) or 1)
        if n <= l or q > 4 * l + 2:
            die(f'impossible shell "{t}" in "{s0}"', 'n > l and at most 4l+2 electrons')
        occ[(n, l)] = occ.get((n, l), 0) + q
    return occ


def label(occ):
    return ' '.join(f'{n}{"spdfgh"[l]}{q}' for (n, l), q in sorted(occ.items(), key=lambda t: (t[0][0], t[0][1]))
                    if q and (n, l) not in CORE and not ((n, l) in OPEN and q == 4 * l + 2))


def parity(occ):
    return sum(l * q for (n, l), q in occ.items()) % 2


def cmd_configs(a):
    import time
    t0 = time.time()
    info = json.load(open(need(os.path.join(a.dir, 'orbitals.json'), 'run atomci_id tape --dir DIR first')))
    nbf = info['nbf']
    refs = [parse(c) for c in a.config]
    ne = {sum(r.values()) for r in refs}
    if len(ne) > 1:
        die(f'the configurations have different numbers of electrons: {sorted(ne)}', 'give configurations of one ion')
    for r in refs:
        for (n, l), q in r.items():
            if q and (l >= len(nbf) or n - l - 1 >= nbf[l]):
                die(f'{n}{"spdfgh"[l]} is outside the basis (nbf {nbf})', 'use a larger basis or drop that configuration')
    valence = sorted({k for r in refs for k, q in r.items() if q and k not in CORE and k not in [(3, 0), (3, 1)]})
    cap = lambda k: 4 * k[1] + 2
    lists = {'level0': [], 'level1': {}}
    for r in refs:
        lists['level0'].append(dict(label=label(r), parity=parity(r), occ=r))
    for par in sorted({parity(r) for r in refs}):
        # valence and virtuals of this parity: an orbital occupied only in references of the other parity
        # (4p for the even block, 4s for the odd one) is a virtual here
        prefs = [r for r in refs if parity(r) == par]
        valence = sorted({k for r in prefs for k, q in r.items() if q and k not in CORE and k not in [(3, 0), (3, 1)]})
        occd = set(valence) | set(OPEN) | CORE
        virt = {l: [(n, l) for n in range(l + 1, l + 1 + nbf[l]) if (n, l) not in occd] for l in range(len(nbf))}
        seen, out = set(), []
        def add(o):
            o = {k: v for k, v in o.items() if v}
            if any(v < 0 or v > cap(k) for k, v in o.items()):
                return
            key = tuple(sorted(o.items()))
            if key not in seen:
                seen.add(key)
                out.append(o)
        for r in [r for r in refs if parity(r) == par]:
            add(dict(r))
            val = [k for k in valence if r.get(k, 0) > 0]
            for a3s in (2, 1, 0):                                   # A: 3s3p holes into 3d
                for b3p in (6, 4, 2):
                    h = 8 - a3s - b3p
                    if 0 < h <= a.maxh:
                        o = dict(r); o[(3, 0)] = a3s; o[(3, 1)] = b3p; o[(3, 2)] = r.get((3, 2), 0) + h
                        add(o)
            for f in virt.get(3, []):                               # B: 3p -> f
                o = dict(r); o[(3, 1)] = 5; o[f] = 1; add(o)
            for v0 in val:                                          # C: singles, parity kept
                for l in range(len(nbf)):
                    if (l - v0[1]) % 2:
                        continue
                    for v in virt[l] + [k for k in valence if k[1] == l and k != v0]:
                        o = dict(r); o[v0] -= 1; o[v] = o.get(v, 0) + 1; add(o)
            pairs = [(x, y) for i, x in enumerate(val) for y in val[i:] if not (x == y and r[x] < 2)]
            for x, y in pairs:                                      # D: pairs into one l
                for l in range(len(nbf)):
                    vs = virt[l][:a.kd]
                    for i, v in enumerate(vs):
                        for w in vs[i:]:
                            o = dict(r); o[x] -= 1; o[y] -= 1
                            o[v] = o.get(v, 0) + 1; o[w] = o.get(w, 0) + 1
                            add(o)
        lists['level1'][str(par)] = out
    # configurations added by hand (outside the rules): --add / --add-file, into level 1 of their parity
    extra = list(a.add or [])
    if a.add_file:
        extra += [l.split('#')[0].strip() for l in open(need(a.add_file, 'a file with one configuration per line'))
                  if l.split('#')[0].strip()]
    added = []
    for c in extra:
        o = {k: v for k, v in parse(c).items() if v}
        if sum(o.values()) != sum(refs[0].values()):
            die(f'added configuration "{c}" has {sum(o.values())} electrons, the references {sum(refs[0].values())}',
                'give configurations of the same ion')
        for (n, l), q in o.items():
            if l >= len(nbf) or n - l - 1 >= nbf[l]:
                die(f'{n}{"spdfgh"[l]} of the added "{c}" is outside the basis (nbf {nbf})', 'drop it or use a larger basis')
        lst = lists['level1'].setdefault(str(parity(o)), [])
        if not any({k: v for k, v in x.items() if v} == o for x in lst):
            lst.append(o)
            added.append(label(o))
    stats = {'level0': [csf_counts([[(k[0], k[1], q) for k, q in x['occ'].items()]]) for x in lists['level0']],
             'level1': {p: csf_counts([[(k[0], k[1], q) for k, q in o.items()] for o in v])
                        for p, v in lists['level1'].items()}}
    est = {p: estimate(st, nlev=default_nlev([[(k[0], k[1], q) for k, q in r.items()] for r in refs if parity(r) == int(p)]))
           for p, st in stats['level1'].items()}
    json.dump({'schema': SCHEMA, 'references': a.config, 'maxh': a.maxh, 'kd': a.kd, 'added': added,
               'csf_counts': stats, 'estimate': est,
               'level0': [dict(label=x['label'], parity=x['parity'], occ=[[k[0], k[1], q] for k, q in x['occ'].items()])
                          for x in lists['level0']],
               'level1': {p: [[[k[0], k[1], q] for k, q in o.items()] for o in v] for p, v in lists['level1'].items()}},
              open(os.path.join(a.dir, 'configs.json'), 'w'))
    record(a.dir, 'configs', a, t0)
    if added:
        print('added by hand (outside the tested rules; say so in the report):', ', '.join(added))
    print('level 0:', ', '.join(f"{x['label']} ({st['csf']} CSFs)" for x, st in zip(lists['level0'], stats['level0'])))
    tot_ls = tot_fine = 0
    for p, v in lists['level1'].items():
        st, e = stats['level1'][p], est[p]
        tot_ls += e['ls_s']; tot_fine += e['fine_s']
        print(f'level 1, parity {"even" if p == "0" else "odd"}: {len(v)} configurations, {st["csf"]} CSFs '
              f'(largest LS block {st["max_ls_block"]}, largest J block {st["max_j_block"]}); '
              f'estimate on {e["threads"]} threads: LS terms {human(e["ls_s"])}, with --fine {human(e["fine_s"])} '
              f'(likely {human(e["fine_s"] / 3)} to {human(e["fine_s"] * 3)}; --fine-parity runs one parity only)')
    print(f'estimate, all parities (rough, factor ~3): run --level 1 about {human(tot_ls)}; '
          f'with --fine about {human(tot_ls + tot_fine)}')
    print('estimate: ' + next(iter(est.values()))['note'] if est else '')
    if tot_ls > 1800 or tot_fine > 1800:
        print('note: a step above 30 min - tell the user before running it; for a quick look use --maxh 2 or --kd 4'
              + ('; with --fine and more than 10000 CSFs set AC_LSJ_DISK=<dir> if memory runs short'
                 if max(st['csf'] for st in stats['level1'].values()) > 10000 else ''))


# ------------------------------------------------------------------------------------------------ run
def cfgline(occ, pos):
    out = []
    for n, l, q in occ:
        if q and (n, l) not in CORE:
            out.append(f'{pos[orb_name(n, l)]}*{q}')
    return ' '.join(out)


def acfs(dirn, lines, nlev, opts, tag):
    p = os.path.join(dirn, f'{tag}.cfg')
    open(p, 'w').write('\n'.join(lines) + '\n')
    env = dict(os.environ)
    env.setdefault('OPENBLAS_NUM_THREADS', '1')   # acfs threads with OpenMP; a threaded OpenBLAS inside it
                                                  # oversubscribes the cores (2x slower on Debian's openblas-pthread)
    r = subprocess.run([acfs_bin(), '-', 'fort.15', 'fort.16', 'fort.18', 'fort.21', f'{tag}.cfg', str(nlev)] + opts
                       + ['info'], cwd=dirn, capture_output=True, text=True, env=env)
    open(os.path.join(dirn, f'{tag}.out'), 'w').write(r.stdout)
    if r.returncode:
        die(f'acfs failed ({tag}, exit {r.returncode}): {r.stderr[-500:]}',
            'out of memory? try a smaller space (configs --maxh 2 --kd 4); otherwise see ' + f'{dirn}/{tag}.out',
            EXIT_PROGRAM)
    if not ACFS_INFO:
        ACFS_INFO.extend(l for l in r.stdout.splitlines()[:3])
    return r.stdout


ACFS_INFO = []


def terms(text):
    return [(m.group(1), float(m.group(3))) for m in
            (re.match(r'^(\d[A-Z])\s+(\d+)\s+(-?\d+\.\d+)', l) for l in text.splitlines()) if m]


def levels(text):
    out = []
    for l in text.splitlines():
        m = re.match(r'^\s*(\d+)/2\s+\d+\s+(-?\d+\.\d+)\s+(\d[A-Z])\s+([\d.]+)\s*([\d.]*)', l)
        if m:
            out.append((int(m.group(1)) / 2, float(m.group(2)), m.group(3), float(m.group(4)),
                        float(m.group(5)) if m.group(5) else None))
    return out


def levels_indexed(text):
    """(2J, #, E, term, weight, g) of the J levels of an acfs output."""
    out = []
    for l in text.splitlines():
        m = re.match(r'^\s*(\d+)/2\s+(\d+)\s+(-?\d+\.\d+)\s+(\d[A-Z])\s+([\d.]+)\s*([-\d.]*)', l)
        if m:
            out.append((int(m.group(1)), int(m.group(2)), float(m.group(3)), m.group(4), float(m.group(5)),
                        float(m.group(6)) if m.group(6) else None))
    return out


def transitions(text):
    """(2J_lo, #lo, 2J_up, #up, type, numbers) of the trans table of an acfs output."""
    out, on = [], False
    for l in text.splitlines():
        if l.startswith('Transitions between printed levels'):
            on = True
            continue
        if not on:
            continue
        t = l.split()
        if len(t) >= 6 and re.match(r'^\d+/2$', t[0]) and re.match(r'^\d+/2$', t[2]):
            out.append((int(t[0][:-2]), int(t[1]), int(t[2][:-2]), int(t[3]), t[4], [float(x) for x in t[5:]]))
    return out


def cmd_e1(a, res, E0, pos, cf):
    """Level 0 with E1: one acfs run over all the reference configurations (both parities; same-parity ones mix),
    so2 ss trans. The parity of each level follows from the multipoles acfs lists for each pair."""
    lines = [cfgline(c['occ'], pos) for c in cf['level0']]
    out = acfs(a.dir, lines, 400, ['so2', 'ss', 'trans'], 'l0_e1')
    lv = levels_indexed(out)
    tr = transitions(out)
    key = lambda j2, k: (j2, k)
    # parity: pairs listed with E1 / M2 / E3 have opposite parity, M1 / E2 / M3 the same
    adj = {}
    for j1, k1, j2, k2, typ, _ in tr:
        flip = typ in ('E1', 'M2', 'E3')
        adj.setdefault(key(j1, k1), []).append((key(j2, k2), flip))
        adj.setdefault(key(j2, k2), []).append((key(j1, k1), flip))
    low = min(lv, key=lambda x: x[2])
    p0 = min((min(e for _, e in tt), p) for _, p, tt, _ in res['level0'] if tt)[1]   # parity of the lowest term
    par = {key(low[0], low[1]): p0}
    stack = [key(low[0], low[1])]
    while stack:
        u = stack.pop()
        for v, flip in adj.get(u, []):
            if v not in par:
                par[v] = par[u] ^ flip
                stack.append(v)
    # configuration of each level: the nearest level-0 level (one configuration alone) of the same J and parity
    single = [(lab, p, J, e) for lab, p, _, lvs in res['level0'] for J, e, *_ in lvs]
    info = {}
    for j2, k, e, n, w, g in lv:
        p = par.get(key(j2, k))
        cand = [(abs(e - e1), lab) for lab, p1, J1, e1 in single if p1 == p and abs(J1 * 2 - j2) < 1e-6]
        info[key(j2, k)] = dict(J=j2 / 2, energy=round((e - E0) * H, 2), term=n, odd=bool(p) if p is not None else None,
                                weight=w, g=g, config=min(cand)[1] if cand else None)
    rows = []
    for j1, k1, j2, k2, typ, x in tr:
        if typ != 'E1' or len(x) < 6:
            continue
        de, sl, sv, fl, fv, A = x[:6]
        lo, up = info[key(j1, k1)], info[key(j2, k2)]
        rows.append(dict(lower=lo, upper=up, sigma_cm=round(de, 3), wavelength_vac_A=round(1e8 / de, 3),
                         S_length=sl, S_velocity=sv, f_length=fl, f_velocity=fv, A_length=A,
                         gf_length=(j1 + 1) * fl, fv_over_fl=(fv / fl) if fl else None))
    rows.sort(key=lambda r: -r['gf_length'])
    j = dict(schema=SCHEMA, kind='lines0', unit='cm-1 (levels), Angstrom (vacuum wavelengths)',
             zero='lowest level-0 LS term (as level0.json)',
             note='E1 at level 0: one CI over the reference configurations (same-parity ones mix), so2 ss. '
                  'Relative strengths only (length vs velocity differ by ~1.4 typically); positions as level 0.',
             levels=sorted(info.values(), key=lambda d: d['energy']), lines=rows)
    json.dump(j, open(os.path.join(a.dir, 'lines0.json'), 'w'), indent=1)
    w = ['# E1 lines at level 0 (one CI over the reference configurations, so2 ss); strongest gf first.',
         '# Relative strengths only: compare f_length and f_velocity (fv/fl far from 1 = unreliable line).',
         '# lambda_vac(A)   sigma(cm-1)  lower: E  J  term  config        upper: E  J  term  config        '
         'gf_l      f_l        f_v        A_l(s-1)']
    for r in rows:
        lo, up = r['lower'], r['upper']
        w.append(f"{r['wavelength_vac_A']:12.3f} {r['sigma_cm']:11.1f}  {lo['energy']:10.1f} {lo['J']:4.1f} "
                 f"{lo['term']}{'°' if lo['odd'] else ' '} {str(lo['config']):12s} {up['energy']:10.1f} {up['J']:4.1f} "
                 f"{up['term']}{'°' if up['odd'] else ' '} {str(up['config']):12s} {r['gf_length']:.3e} "
                 f"{r['f_length']:.3e} {r['f_velocity']:.3e} {r['A_length']:.3e}")
    open(os.path.join(a.dir, 'lines0.txt'), 'w').write('\n'.join(w) + '\n')
    print(f'level 0 E1 -> {a.dir}/lines0.txt, lines0.json ({len(rows)} lines)')


def config_weights(dirn, prefix, cl, refs):
    """Weights of the reference configurations in each level-1 root, from acfs dump= files: {(block, E): {label: w}}.
    block is the LS term ('4F') or 2J (int); the rest of each root (correlation) is under 'other'."""
    import csv
    import numpy as np
    key = lambda occ: frozenset((n, l, q) for n, l, q in occ if q)
    reflab = {key(r['occ']): r['label'] for r in refs}
    cfglab = [reflab.get(key(o), 'other') for o in cl]
    rows = list(csv.DictReader(open(os.path.join(dirn, prefix + '.csf.tsv')), delimiter='\t'))
    csf_lab = np.array([cfglab[int(r['cfg'])] for r in rows])
    labels = sorted(set(cfglab))
    out = {}
    d = os.path.dirname(os.path.join(dirn, prefix))
    base = os.path.basename(prefix)
    for f in os.listdir(d):
        m = re.match(re.escape(base) + r'\.(S(\d+)L(\d+)|J(\d+))\.vec\.npy$', f)
        if not m:
            continue
        tag = m.group(1)
        blk = f'{m.group(2)}{LETL[int(m.group(3))]}' if m.group(2) else int(m.group(4))
        vec = np.load(os.path.join(d, f))
        idx = np.load(os.path.join(d, f'{base}.{tag}.idx.npy'))
        e = np.load(os.path.join(d, f'{base}.{tag}.e.npy'))
        lab = csf_lab[idx]
        for r in range(vec.shape[0]):
            w2 = vec[r] ** 2
            out[(blk, round(float(e[r]), 7))] = {k: round(float(w2[lab == k].sum()), 4) for k in labels
                                                 if w2[lab == k].sum() > 1e-4}
    return out


def lead(cw):
    """The reference configuration of largest weight; 'other' when the references together carry less than half."""
    refs = {k: v for k, v in cw.items() if k != 'other'}
    if not cw:
        return ('-', 0.0)
    if sum(refs.values()) < 0.5:
        return ('other', cw.get('other', 0.0))
    k = max(refs, key=refs.get)
    return (k, refs[k])


def jlevel(J, e, n, wt, g, E0, p):
    return dict(J=J, energy=round((e - E0) * H, 2), term=n, odd=bool(p), weight=wt, g=g)


def cmd_run(a):
    import time
    t0 = time.time()
    info = json.load(open(need(os.path.join(a.dir, 'orbitals.json'), 'run atomci_id tape --dir DIR first')))
    cf = json.load(open(need(os.path.join(a.dir, 'configs.json'), 'run atomci_id configs --dir DIR ... first')))
    pos = info['positions']
    res = {'level0': []}
    for i, c in enumerate(cf['level0']):
        line = cfgline(c['occ'], pos)
        n0 = nlev_level0(c['occ'])
        t = terms(acfs(a.dir, [line], n0, ['noso', 'ls'], f'l0_{i}_ls'))
        lv = levels(acfs(a.dir, [line], n0, ['so2', 'ss'], f'l0_{i}_bp'))
        res['level0'].append((c['label'], c['parity'], t, lv))
    E0 = min(e for _, _, t, _ in res['level0'] for _, e in t)
    star = lambda p: '°' if p else ''
    w = ['# level 0: each configuration alone, average-of-configuration orbitals of all; cm-1 relative to the',
         '# lowest level-0 term. Terms: LS energies (Coulomb). Levels: with spin-orbit (so2 ss); the term is the',
         '# leading LS term of the level, w its weight, g the Lande g_J.']
    for lab, p, t, lv in res['level0']:
        w.append(f'\n## {lab}{"  (odd)" if p else ""}: terms')
        w += [f'{n}{star(p):1s} {(e - E0) * H:10.1f}' for n, e in sorted(t, key=lambda x: x[1])]
        w.append(f'## {lab}: levels   J   energy   term   w   g')
        w += [f'{J:5.1f} {(e - E0) * H:10.1f}  {n}{star(p)}  {wt:.3f}  {g if g is not None else "-"}'
              for J, e, n, wt, g in sorted(lv, key=lambda x: x[1])]
    open(os.path.join(a.dir, 'level0.txt'), 'w').write('\n'.join(w) + '\n')
    j0 = dict(schema=SCHEMA, kind='level0', unit='cm-1', zero='lowest level-0 LS term', zero_hartree=E0,
              note='each configuration alone; terms: LS (Coulomb); levels: so2 ss, leading LS term, its weight, g_J',
              configurations=[dict(label=lab, odd=bool(p),
                                   terms=[dict(term=n, energy=round((e - E0) * H, 2)) for n, e in sorted(t, key=lambda x: x[1])],
                                   levels=[jlevel(*x, E0, p) for x in sorted(lv, key=lambda x: x[1])])
                              for lab, p, t, lv in res['level0']])
    json.dump(j0, open(os.path.join(a.dir, 'level0.json'), 'w'), indent=1)
    print(f'level 0 -> {a.dir}/level0.txt, level0.json')
    if a.e1:
        if len({c['parity'] for c in cf['level0']}) < 2:
            print('note: --e1 needs configurations of both parities; no lines')
        else:
            cmd_e1(a, res, E0, pos, cf)
    if a.level >= 1:
        j1 = dict(schema=SCHEMA, kind='level1', unit='cm-1', zero='lowest level-0 LS term (as level0.json)',
                  zero_hartree=E0, fine=a.fine and a.fine_parity,
                  note='all configurations of one parity together; no configuration labels', parities=[])
        w = ['# level 1: correlated CI of all the configurations of one parity together; LS terms (no spin-orbit);',
             '# cm-1 relative to the lowest level-0 term (same zero as level0.txt, same orbitals). Each root is labelled',
             '# with the reference configuration of largest weight in its eigenvector (level1.json has all weights);',
             '# a weight well below 1 next to another reference means the configurations mix.']
        for p, cl in sorted(cf['level1'].items()):
            lines = [cfgline(o, pos) for o in cl]
            # roots to keep: by default every level-0 term of this parity, with room for correlation
            l0p = [x for x in res['level0'] if x[1] == int(p)]
            cnt = {}
            for _, _, tt, _ in l0p:
                for n, _ in tt:
                    cnt[n] = cnt.get(n, 0) + 1
            nlev = a.nlev or max(10, max(cnt.values(), default=0) + 5)
            span = (max((e for _, _, tt, _ in l0p for _, e in tt), default=E0)
                    - min((e for _, _, tt, _ in l0p for _, e in tt), default=E0)) * H
            emax = a.emax if a.emax is not None else span + 30000.0
            a_emax = emax
            os.makedirs(os.path.join(a.dir, f'l1_p{p}_dump'), exist_ok=True)
            t = terms(acfs(a.dir, lines, nlev, ['noso', 'ls', f'dump=l1_p{p}_dump/ls'], f'l1_p{p}_ls'))
            refs_p = [c for c in cf['level0'] if c['parity'] == int(p)]
            try:
                cws = config_weights(a.dir, f'l1_p{p}_dump/ls', cl, refs_p)
            except Exception as ex:                         # never lose the energies for the labels
                print(f'note: configuration weights not available ({ex})')
                cws = {}
            cw_of = lambda blk, e: cws.get((blk, round(e, 7)), {})
            w.append(f'\n## {"odd" if p == "1" else "even"} parity, {len(cl)} configurations')
            lo = min(e for _, e in t)
            w.append('# term   energy   leading reference configuration and its weight (rest: other configurations)')
            w += [f'{n}{star(int(p)):1s} {(e - E0) * H:10.1f}   {lead(cw_of(n, e))[0]:10s} {lead(cw_of(n, e))[1]:.2f}'
                  for n, e in sorted(t, key=lambda x: x[1]) if (e - lo) * H <= a_emax]
            kept = [(n, e) for n, e in t if (e - lo) * H <= a_emax]
            miss = {}
            if cws:                                        # without weights the roots cannot be told apart
                got = {}
                for n, e in kept:
                    got[n] = got.get(n, 0) + is_ref(cw_of(n, e))
                miss['terms'] = missing_refs(cnt, got)
            jp = dict(odd=p == '1', configurations=len(cl), nlev=nlev, emax=round(a_emax), csf=cf.get('csf_counts', {}).get('level1', {}).get(p, {}).get('csf'),
                      terms=[dict(term=n, energy=round((e - E0) * H, 2), configurations=cw_of(n, e))
                             for n, e in sorted(t, key=lambda x: x[1]) if (e - lo) * H <= a_emax])
            j1['parities'].append(jp)
            if a.fine and (a.fine_parity == 'both' or (a.fine_parity == 'odd') == (p == '1')):
                os.makedirs(os.path.join(a.dir, f'l1_p{p}_dump'), exist_ok=True)
                wantJ = {}
                for _, _, _, l0 in l0p:
                    for x in l0:
                        wantJ[x[0]] = wantJ.get(x[0], 0) + 1
                nlevJ = a.nlev_fine or max(default_nlev_fine(wantJ), a.nlev or 0)
                jp['nlev_fine'] = nlevJ
                lv = levels(acfs(a.dir, lines, nlevJ, ['so2', 'ss', 'dav=500', f'dump=l1_p{p}_dump/bp'], f'l1_p{p}_bp'))
                try:
                    cwj = config_weights(a.dir, f'l1_p{p}_dump/bp', cl, refs_p)
                except Exception as ex:
                    print(f'note: configuration weights not available ({ex})')
                    cwj = {}
                cwl = lambda J, e: cwj.get((int(round(2 * J)), round(e, 7)), {})
                w.append(f'## {"odd" if p == "1" else "even"} parity, level 1 levels   J   energy   term   w   g   '
                         f'leading configuration and weight')
                w += [f'{J:5.1f} {(e - E0) * H:10.1f}  {n}{star(int(p))}  {wt:.3f}  {g if g is not None else "-"}   '
                      f'{lead(cwl(J, e))[0]} {lead(cwl(J, e))[1]:.2f}'
                      for J, e, n, wt, g in sorted(lv, key=lambda x: x[1]) if (e - lo) * H <= a_emax]
                jp['levels'] = [dict(jlevel(*x, E0, int(p)), configurations=cwl(x[0], x[1]))
                                for x in sorted(lv, key=lambda x: x[1]) if (x[1] - lo) * H <= a_emax]
                if cwj:
                    got = {}
                    for x in jp['levels']:
                        got[x['J']] = got.get(x['J'], 0) + is_ref(x['configurations'])
                    miss['levels'] = {f'{J:g}': n for J, n in missing_refs(wantJ, got).items()}
            jp['missing'] = miss
            for what, opt in (('terms', '--nlev'), ('levels', '--nlev-fine')):
                if miss.get(what):
                    k = 'LS' if what == 'terms' else 'J'
                    print(f'note: {"odd" if p == "1" else "even"} parity, level 1: reference {what} of level 0 not found: '
                          + ', '.join(f'{k} {b}: {n}' for b, n in miss[what].items())
                          + f'; raise {opt} or --emax if they lie in the range of interest')
        open(os.path.join(a.dir, 'level1.txt'), 'w').write('\n'.join(w) + '\n')
        json.dump(j1, open(os.path.join(a.dir, 'level1.json'), 'w'), indent=1)
        print(f'level 1 -> {a.dir}/level1.txt, level1.json')
    record(a.dir, 'run', a, t0, acfs=ACFS_INFO[:1])


# ------------------------------------------------------------------------------------------------ doctor
# reference results of the doctor run (Sc III, samples/native/sc.bas, cm-1; VM 2026-11-23)
DOCTOR_REF = {'level0': {'3d1': 0.0, '4s1': 23106.62, '4p1': 58032.5}, 'level1': {'even': -22845.05, 'odd': 36382.84}}


def repo_root():
    for d in (os.path.dirname(os.path.dirname(HERE)), os.path.join(os.environ.get('ATOMCI_HOME', '.'), '..')):
        if os.path.exists(os.path.join(d, 'samples', 'native', 'sc.bas')):
            return os.path.abspath(d)
    return None


def cmd_doctor(a):
    """Check that everything atomci_id needs is there; with --run, a small calculation compared with its reference."""
    import importlib, platform, tempfile, time
    rows, bad = [], 0
    def chk(name, ok, detail, hint=None):
        nonlocal bad
        rows.append(dict(check=name, ok=bool(ok), detail=detail, hint=None if ok else hint))
        bad += not ok
    chk('python >= 3.8', sys.version_info >= (3, 8), platform.python_version(), 'install Python 3.8 or newer')
    for mod in ('numpy', 'scipy'):
        try:
            m = importlib.import_module(mod); chk(mod, True, m.__version__)
        except Exception as e:
            chk(mod, False, str(e), f'python3 -m pip install --user {mod} (or the system package)')
    home = os.environ.get('ATOMCI_HOME')
    chk('ATOMCI_HOME', home and os.path.exists(os.path.join(home, 'bin', 'atomci')) and
        os.path.exists(os.path.join(home, 'CFPTBL')), home or 'not set',
        'make install in the checkout; export ATOMCI_HOME=<checkout>/local')
    d = os.environ.get('ACFS') or os.path.join(os.path.dirname(os.path.dirname(HERE)), 'c', 'build')
    for b in ('acfs', 'nfte_dump'):
        p = os.path.join(d, b) if os.path.isdir(d) else os.path.join(os.path.dirname(d), b)
        chk(b, os.access(p, os.X_OK), p, 'make -C c in the checkout; export ACFS=<checkout>/c/build')
    try:
        load_cahf(); chk('cahf', True, 'importable')
    except SystemExit:
        chk('cahf', False, 'not found next to atomci_id', 'keep cahf.py (or the installed cahf) next to atomci_id')
    except ImportError as e:
        chk('cahf', False, f'found, but it cannot be imported: {e}', 'install numpy and scipy (see above)')
    th = os.environ.get('OMP_NUM_THREADS')
    pc = physical_cores()
    chk('threads', True, f'OMP_NUM_THREADS={th or "unset"}, {os.cpu_count()} CPUs, {pc} physical cores'
        + ('' if th else f' (set OMP_NUM_THREADS={pc})')
        + (f' (more threads than physical cores gain nothing: OMP_NUM_THREADS={pc})' if th and int(th) > pc else ''))
    if a.run and not bad:
        root = repo_root()
        if not root:
            chk('run', False, 'samples/native/sc.bas not found', 'run doctor from the ATOMCI2 checkout (scripts/cahf/atomci_id.py)')
        else:
            t0 = time.time()
            w = tempfile.mkdtemp(prefix='atomci_id_doctor_', dir=os.getcwd())
            bas = os.path.join(root, 'samples', 'native', 'sc.bas')
            cfgs = ['[Ar] 3d1', '[Ar] 4s1', '[Ar] 4p1']
            cahf_path = next(f for f in (os.path.join(HERE, 'cahf.py'), os.path.join(HERE, 'cahf')) if os.path.exists(f))
            steps = [[sys.executable, cahf_path, '--basis', bas, '--z', '21', '--out', os.path.join(w, 'sc'), '--quiet']
                     + sum((['--config', c] for c in cfgs), []),
                     [sys.executable, os.path.abspath(__file__), 'tape', '--z', '21', '--basis', bas,
                      '--orbitals', os.path.join(w, 'sc'), '--dir', os.path.join(w, 'run')],
                     [sys.executable, os.path.abspath(__file__), 'configs', '--dir', os.path.join(w, 'run')]
                     + sum((['--config', c] for c in cfgs), []),
                     [sys.executable, os.path.abspath(__file__), 'run', '--dir', os.path.join(w, 'run'), '--level', '1']]
            for st in steps:
                r = subprocess.run(st, capture_output=True, text=True)
                if r.returncode:
                    chk('run', False, f'{os.path.basename(st[1])} {st[2] if len(st) > 2 else ""} failed: '
                        + (r.stderr or r.stdout)[-400:], f'see {w}')
                    break
            else:
                j0 = json.load(open(os.path.join(w, 'run', 'level0.json')))
                j1 = json.load(open(os.path.join(w, 'run', 'level1.json')))
                got = dict(level0={c['label']: c['terms'][0]['energy'] for c in j0['configurations']},
                           level1={('odd' if p['odd'] else 'even'): p['terms'][0]['energy'] for p in j1['parities']})
                dt = time.time() - t0
                if DOCTOR_REF is None:
                    chk('run', True, f'{dt:.0f} s; no reference stored; got {got}')
                else:
                    diff = max(abs(got[k][x] - DOCTOR_REF[k][x]) for k in DOCTOR_REF for x in DOCTOR_REF[k])
                    chk('run', diff < 1.0, f'{dt:.0f} s; max deviation from the reference {diff:.3f} cm-1 (Sc III, '
                        f'3d / 4s / 4p, level 0 and 1)', f'results differ from the reference: see {w}')
                # speed of this machine: a fixed LS run of acfs, against the reference machine
                rd = os.path.join(w, 'run')
                r = subprocess.run([sys.executable, os.path.abspath(__file__), 'configs', '--dir', rd,
                                    '--config', '[Ar] 3d2', '--config', '[Ar] 3d1 4s1'], capture_output=True, text=True)
                if r.returncode == 0:
                    cfb = json.load(open(os.path.join(rd, 'configs.json')))
                    pos = json.load(open(os.path.join(rd, 'orbitals.json')))['positions']
                    lines = [cfgline(o, pos) for o in cfb['level1']['0']]
                    open(os.path.join(rd, 'bench.cfg'), 'w').write('\n'.join(lines) + '\n')
                    th = threads_used()
                    env = dict(os.environ, OMP_NUM_THREADS=str(th))
                    env.setdefault('OPENBLAS_NUM_THREADS', '1')
                    env.pop('AC_TIME', None)
                    ts = []
                    for _ in range(2):
                        t1 = time.time()
                        subprocess.run([acfs_bin(), '-', 'fort.15', 'fort.16', 'fort.18', 'fort.21', 'bench.cfg', '10',
                                        'noso', 'ls'], cwd=rd, capture_output=True, env=env)
                        ts.append(time.time() - t1)
                    sp = min(ts) / (BENCH_REF_S * 2.0 / th)
                    rec = dict(speed=round(sp, 3), threads=th, bench_s=round(min(ts), 3),
                               time=time.strftime('%Y-%m-%dT%H:%M:%S'))
                    where = []
                    for f in (os.path.abspath(LOCAL_SPEED), speed_cache()):
                        try:
                            os.makedirs(os.path.dirname(f), exist_ok=True)
                            json.dump(rec, open(f, 'w'))
                            if json.load(open(f)).get('speed') == rec['speed']:      # read back: some sandboxes drop writes
                                where.append(f)
                        except Exception:
                            pass
                    saved = (f'saved in {where[0]} (configs reads it when run from this directory or the next one down); '
                             if where else 'could not save it; ') + f'or export ATOMCI_ID_SPEED={sp:.2f}'
                    chk('speed', True, f'{min(ts):.2f} s on {th} threads: this machine is x{sp:.2f} the reference '
                        f'(time); {saved}')
    if a.json:
        print(json.dumps(dict(schema=SCHEMA, ok=not bad, checks=rows), indent=1))
    else:
        for r in rows:
            print(f'{"ok" if r["ok"] else "NG":3s} {r["check"]:14s} {r["detail"]}' + (f'\n    hint: {r["hint"]}' if r['hint'] else ''))
        print('all ok' if not bad else f'{bad} problem(s)')
    sys.exit(0 if not bad else EXIT_ENV)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    sp = ap.add_subparsers(dest='cmd', required=True)
    t = sp.add_parser('tape'); t.add_argument('--z', type=float, required=True); t.add_argument('--basis', required=True)
    t.add_argument('--orbitals', required=True); t.add_argument('--dir', required=True)
    c = sp.add_parser('configs'); c.add_argument('--dir', required=True); c.add_argument('--config', action='append', required=True)
    c.add_argument('--maxh', type=int, default=4); c.add_argument('--kd', type=int, default=99)
    c.add_argument('--add', action='append', help='a configuration to add to level 1 (outside the rules), e.g. "[Ar] 3d3 5s1"')
    c.add_argument('--add-file', help='a file of configurations to add to level 1, one per line')
    r = sp.add_parser('run'); r.add_argument('--dir', required=True); r.add_argument('--level', type=int, default=1)
    r.add_argument('--fine', action='store_true')
    r.add_argument('--fine-parity', choices=['both', 'even', 'odd'], default='both',
                   help='with --fine: spin-orbit at level 1 for this parity only (the other keeps LS terms)')
    r.add_argument('--e1', action='store_true', help='also E1 lines at level 0 (lines0.txt, lines0.json)')
    r.add_argument('--nlev', type=int, default=None,
                   help='level 1: roots per LS block (default: the number of level-0 terms of the block in this parity + 5, at least 10)')
    r.add_argument('--nlev-fine', type=int, default=None,
                   help='level 1 with --fine: roots per J block (default: the number of level-0 levels of that J in this parity + 3, '
                        'at least 10 and at least --nlev)')
    r.add_argument('--emax', type=float, default=None,
                   help='level 1: keep roots up to this far (cm-1) above the lowest (default: the span of the level-0 terms of the parity + 30000)')
    d = sp.add_parser('doctor', help='check the installation; --run: a small calculation against its reference')
    d.add_argument('--run', action='store_true'); d.add_argument('--json', action='store_true')
    ap.add_argument('--version', action='version', version=f'atomci_id {VERSION}')
    a = ap.parse_args()
    {'tape': cmd_tape, 'configs': cmd_configs, 'run': cmd_run, 'doctor': cmd_doctor}[a.cmd](a)


if __name__ == '__main__':
    main()
