#!/usr/bin/env python3
"""cahf: average-of-configuration Hartree-Fock orbitals for ATOMCI (one centre, contracted GTO basis).

ATOMCI's MCSCF optimizes the orbitals of one (L, S) at a time. Orbitals that favour no term of a configuration,
or of several configurations at once, come from the average-of-configuration energy (Slater; Froese Fischer,
The Hartree-Fock Method for Atoms, 1977, ch. 3). For configurations c with weights w_c (sum 1) and shell
occupations q_a^c, the weighted average is one functional of the radial orbitals P_a:

  E = sum_a A_a h_aa + sum_a B_a I_aa + sum_{a<b} C_ab I_ab
  A_a = <q_a>, B_a = <q_a (q_a - 1) / 2>, C_ab = <q_a q_b>          (averages over c with w_c)
  I_aa = F0(aa) - (2l+1)/(4l+1) sum_{k=2,4..2l} w(l k l) F^k(aa)
  I_ab = F0(ab) - 1/2 sum_k w(l_a k l_b) G^k(ab),                     w(l k l') = (l k l'; 0 0 0)^2

It holds for any number of open shells, shells of one l with different occupations, and configurations with
different numbers of electrons (an ensemble). It is minimized over orthonormal orbitals by rotations with the
exact gradient and L-BFGS. Virtual orbitals are then the eigenvectors, in the orthogonal complement of the
occupied orbitals of each l, of an operator chosen per l (see VIRTUAL below).

Usage:
  cahf.py --basis cr.bas --z 24 --config "[Ar] 3d3" [--config "[Ar] 3d2 4s1" ...] [--weight 1 ...]
          [--virtual d=open:3d ...] [--out PREFIX]
Writes PREFIX.json (energy, orbital energies, <r>, the recipe) and PREFIX.basvc (the &BASVC coefficients for
ATOMCI: for each l, every orbital (occupied in n order, then virtuals in energy order) over the normalized
contracted functions of that l, the block closed by ')'). PREFIX.npz holds the same coefficient matrices.
With --deck DECK (a deck that reads its CI orbitals with &TR ITVCI=1 + &GET, as atinpgen writes them),
PREFIX.deck is DECK with &TR ITVCI=0 and the orbitals in &BASVC.

VIRTUAL (per l; default in brackets):
  h        eigenvectors of the bare-nucleus h                         [l with no occupied shell]
  vn       h + sum_b <q_b> G_b: the field of all the electrons          [l whose shells are all closed]
  open:S   h + sum_{b != S} (C_Sb/A_S) G_b + g_S [(2J0_S - K0_S) - (2l+1)/(4l+1) sum_k w(l k l)(2Jk_S - Kk_S)],
           g_S = 2 B_S / A_S: the field of the closed shells and of the other g_S electrons of S
           (the virtual d used for the 3d^N effective Hamiltonians in heff/)          [l with an open shell S, the outermost]
  fock:S   the generalized Fock operator F_S / A_S of the shell S itself
For [Ar] 3d^N in Sapporo-QZP the defaults reproduce the orbitals of the paper (heff/scripts/orbitals).

The radial integrals are done on a logarithmic grid (Simpson), as in heff/atomci_heff (integrals.py, gto.py),
from which read_bas, the one-electron matrices and the radial functions are taken over.
"""
import argparse
import json
import math
import re
import sys

import numpy as np
from scipy.integrate import simpson
from scipy.linalg import expm

LETTERS = 'spdfghik'
CORES = {'He': '1s2', 'Ne': '1s2 2s2 2p6', 'Ar': '1s2 2s2 2p6 3s2 3p6',
         'Kr': '1s2 2s2 2p6 3s2 3p6 3d10 4s2 4p6', 'Xe': '1s2 2s2 2p6 3s2 3p6 3d10 4s2 4p6 4d10 5s2 5p6'}


# ------------------------------------------------------------------------------------------------ basis

def read_bas(path):
    """ATOMCI native GTO basis file -> list of (l, exponents, coefficients) (as heff/atomci_heff/gto.py)."""
    toks = []
    for line in open(path):
        if line[:1] in ('#', '"'):
            continue
        toks += line.split()
    fns, i = [], 0
    while not toks[i].startswith(')'):
        l = 'SPDFGHIK'.index(toks[i].upper())
        n = int(toks[i + 1])
        sc = float(toks[i + 2])
        e = np.array([float(x) for x in toks[i + 3:i + 3 + n]]) * sc * sc
        c = np.array([float(x) for x in toks[i + 3 + n:i + 3 + 2 * n]])
        fns.append((l, e, c))
        i += 3 + 2 * n
    return fns


def _rint(l, p, k):
    m = 2 * l + 2 + k
    return math.gamma((m + 1) / 2) / (2 * p ** ((m + 1) / 2))


def one_electron(fns, l, Z):
    """S, T, V over the normalized contracted functions of symmetry l (analytic)."""
    F = [(e, c) for (ll, e, c) in fns if ll == l]
    out = {}
    for kind in ('S', 'T', 'V'):
        M = np.zeros((len(F), len(F)))
        for i, (ea, ca) in enumerate(F):
            for j, (eb, cb) in enumerate(F):
                s = 0.0
                for a, x in zip(ea, ca):
                    for b, y in zip(eb, cb):
                        p = a + b
                        v = {'S': _rint(l, p, 0), 'T': (2 * l + 3) * a * b / p * _rint(l, p, 0),
                             'V': -Z * _rint(l, p, -1)}[kind]
                        s += x * y * v / math.sqrt(_rint(l, 2 * a, 0) * _rint(l, 2 * b, 0))
                M[i, j] = s
        out[kind] = M
    nrm = np.sqrt(np.diag(out['S']))
    return {k: v / np.outer(nrm, nrm) for k, v in out.items()}


class Basis:
    def __init__(self, path, Z, n=40001, rmin=1e-7, rmax=150.0):
        self.fns = read_bas(path)
        ls = [l for l, _, _ in self.fns]
        self.nbf = [ls.count(l) for l in range(max(ls) + 1)]
        self.Z = Z
        m = {l: one_electron(self.fns, l, Z) for l in range(len(self.nbf))}
        self.S = {l: m[l]['S'] for l in m}
        self.h = {l: m[l]['T'] + m[l]['V'] for l in m}
        self.x = np.linspace(np.log(rmin), np.log(rmax), n)
        self.r = np.exp(self.x)
        dx = self.x[1] - self.x[0]
        w = np.full(n, 2.0)
        w[1::2] = 4.0
        w[0] = w[-1] = 1.0
        self.w = w * dx / 3 * self.r            # int f dr = sum f w
        if n % 2 == 0:
            raise ValueError('the grid needs an odd number of points')
        self.dx12 = dx / 12
        kmax = 2 * 7 + 2
        self.rk = {k: self.r ** k for k in range(kmax)}
        self.rk1 = {k: self.r ** (k + 1) for k in range(kmax)}
        self.rmk = {k: self.r ** (-k) for k in range(kmax)}            # r^(-k-1) * r
        self.rmk1 = {k: self.r ** (-k - 1) for k in range(kmax)}
        self.chi = {}
        for l in range(len(self.nbf)):
            rows = []
            for ll, e, c in self.fns:
                if ll != l:
                    continue
                f = sum(cc * (2 * (2 * a) ** (l + 1.5) / math.gamma(l + 1.5)) ** 0.5 * self.r ** l *
                        np.exp(-a * self.r ** 2) for a, cc in zip(e, c))
                rows.append(f)
            X = np.array(rows)
            X /= np.sqrt(simpson(X ** 2 * self.r ** 3, x=self.x, axis=1))[:, None]
            self.chi[l] = X * self.r            # P = r R

    def Y(self, rho, k):
        """r * int rho(s) r<^k / r>^(k+1) ds (rows allowed)."""
        r = self.r
        inner = self.csimp(rho * self.rk1[k])
        c = self.csimp(rho * self.rmk[k])
        return inner * self.rmk1[k] + (c[..., -1:] - c) * self.rk[k]

    def csimp(self, y):
        """Cumulative Simpson on the uniform x grid, the scheme of scipy.integrate.cumulative_simpson (even
        intervals from the quadratic through i, i+1, i+2; odd ones through i-1, i, i+1), about 9 times faster."""
        a, b, c = y[..., :-2:2], y[..., 1:-1:2], y[..., 2::2]
        I = np.empty(y.shape[:-1] + (y.shape[-1] - 1,))
        I[..., 0::2] = self.dx12 * (5 * a + 8 * b - c)
        I[..., 1::2] = self.dx12 * (-a + 8 * b + 5 * c)
        out = np.zeros(y.shape)
        np.cumsum(I, axis=-1, out=out[..., 1:])
        return out

    def J(self, l, Pb, k):
        X = self.chi[l]
        return (X * (self.Y(Pb * Pb, k) * self.w)) @ X.T

    def K(self, l, Pb, k):
        X = self.chi[l]
        return (X * Pb * self.w) @ self.Y(Pb[None, :] * X, k).T


_W = {}


def w3(l1, k, l2):
    """(l1 k l2; 0 0 0)^2 (Racah's formula)."""
    key = (l1, k, l2)
    if key not in _W:
        J = l1 + k + l2
        if J % 2 or k < abs(l1 - l2) or k > l1 + l2:
            _W[key] = 0.0
        else:
            g = J // 2
            f = math.factorial
            v = (f(J - 2 * l1) * f(J - 2 * k) * f(J - 2 * l2) / f(J + 1)) * \
                (f(g) / (f(g - l1) * f(g - k) * f(g - l2))) ** 2
            _W[key] = v
    return _W[key]


def ks_exch(la, lb):
    return range(abs(la - lb), la + lb + 1, 2)


# ------------------------------------------------------------------------------------------------ configurations

def parse_config(s):
    """'[Ar] 3d2 4s1' -> {(n, l): q}."""
    s = s.strip()
    m = re.match(r'^\[(\w+)\]\s*(.*)$', s)
    if m:
        if m.group(1) not in CORES:
            raise ValueError(f'unknown core [{m.group(1)}]')
        s = CORES[m.group(1)] + ' ' + m.group(2)
    occ = {}
    for t in s.replace(',', ' ').split():
        m = re.match(r'^(\d+)([a-z])(\d+)?$', t)
        if not m:
            raise ValueError(f'bad shell {t!r}')
        n, l, q = int(m.group(1)), LETTERS.index(m.group(2)), int(m.group(3) or 1)
        if n <= l or q > 4 * l + 2 or q < 0:
            raise ValueError(f'bad shell {t!r}')
        occ[(n, l)] = occ.get((n, l), 0) + q
        if occ[(n, l)] > 4 * l + 2:
            raise ValueError(f'shell {t!r} over full')
    return {k: v for k, v in occ.items() if v > 0}


def shell_name(n, l):
    return f'{n}{LETTERS[l]}'


class Model:
    """Shells and the averaged coefficients A, B, C."""

    def __init__(self, configs, weights):
        w = np.array(weights, float)
        if len(w) != len(configs) or np.any(w < 0) or w.sum() <= 0:
            raise ValueError('weights')
        w = w / w.sum()
        keys = sorted({k for c in configs for k in c}, key=lambda t: (t[1], t[0]))
        for l in {k[1] for k in keys}:
            ns = sorted(n for n, ll in keys if ll == l)
            if ns != list(range(l + 1, l + 1 + len(ns))):
                raise ValueError(f'the occupied {LETTERS[l]} shells must be {l + 1}{LETTERS[l]}, '
                                 f'{l + 2}{LETTERS[l]}, ... without gaps (got {ns})')
        self.shells = keys                     # (n, l), sorted by l then n
        self.idx = {k: (k[1], k[0] - k[1] - 1) for k in keys}   # (l, column)
        ns = len(keys)
        q = np.array([[c.get(k, 0) for k in keys] for c in configs], float)
        self.A = w @ q
        self.B = w @ (q * (q - 1) / 2)
        self.C = np.einsum('c,ca,cb->ab', w, q, q)
        self.closed = [all(c.get(k, 0) == 4 * k[1] + 2 for c in configs) for k in keys]
        self.nocc = {}
        for (n, l) in keys:
            self.nocc[l] = self.nocc.get(l, 0) + 1
        self.configs, self.weights = configs, list(w)
        # shells whose rotation leaves E unchanged: same l and identical coefficient rows (e.g. two closed shells)
        self.equiv = {}
        for i in range(ns):
            for j in range(i + 1, ns):
                if keys[i][1] != keys[j][1]:
                    continue
                oth = [m for m in range(ns) if m not in (i, j)]
                same = (abs(self.A[i] - self.A[j]) < 1e-12 and abs(self.B[i] - self.B[j]) < 1e-12 and
                        np.allclose(self.C[i, oth], self.C[j, oth], atol=1e-12))
                # equivalent only if the pair energy is symmetric too: both closed in every configuration
                self.equiv[(i, j)] = same and self.closed[i] and self.closed[j]


# ------------------------------------------------------------------------------------------------ energy, Fock

class State:
    def __init__(self, bs, md, C):
        self.bs, self.md, self.C = bs, md, C
        self.P = [bs.chi[l].T @ C[l][:, j] for (n, l), (l_, j) in zip(md.shells, [md.idx[k] for k in md.shells])]
        self._J, self._K = {}, {}

    def Jm(self, l, b, k):
        key = (l, b, k)
        if key not in self._J:
            self._J[key] = self.bs.J(l, self.P[b], k)
        return self._J[key]

    def Km(self, l, b, k):
        key = (l, b, k)
        if key not in self._K:
            self._K[key] = self.bs.K(l, self.P[b], k)
        return self._K[key]

    def Gm(self, l, b):
        """J0_b - 1/2 sum_k w(l k l_b) K^k_b on symmetry l."""
        lb = self.md.shells[b][1]
        return self.Jm(l, b, 0) - 0.5 * sum(w3(l, k, lb) * self.Km(l, b, k) for k in ks_exch(l, lb))

    def Sm(self, a):
        """J0_a - (2l+1)/(4l+1) sum_{k>0} w(l k l) J^k_a on symmetry l_a."""
        l = self.md.shells[a][1]
        return self.Jm(l, a, 0) - (2 * l + 1) / (4 * l + 1) * sum(w3(l, k, l) * self.Jm(l, a, k)
                                                                  for k in range(2, 2 * l + 1, 2))

    def fock(self, a):
        """F_a with dE/d<phi_a| = 2 F_a phi_a."""
        md, l = self.md, self.md.shells[a][1]
        F = md.A[a] * self.bs.h[l] + 2 * md.B[a] * self.Sm(a)
        for b in range(len(md.shells)):
            if b != a and md.C[a, b] != 0:
                F = F + md.C[a, b] * self.Gm(l, b)
        return F

    def energy(self):
        md, E = self.md, 0.0
        for a, (n, l) in enumerate(md.shells):
            c = self.C[l][:, md.idx[(n, l)][1]]
            E += md.A[a] * c @ self.bs.h[l] @ c + md.B[a] * c @ self.Sm(a) @ c
            for b in range(a + 1, len(md.shells)):
                if md.C[a, b] != 0:
                    E += md.C[a, b] * c @ self.Gm(l, b) @ c
        return E


def rotation_pairs(md, nbf):
    """Non-redundant rotations (l, p, q), p < q columns of l: p occupied; q occupied (not equivalent) or virtual."""
    out = []
    shell_at = {md.idx[k]: i for i, k in enumerate(md.shells)}
    for l in range(len(nbf)):
        no = md.nocc.get(l, 0)
        for p in range(no):
            for q in range(p + 1, nbf[l]):
                if q < no and md.equiv.get((shell_at[(l, p)], shell_at[(l, q)]), False):
                    continue
                out.append((l, p, q))
    return out, shell_at


def grad_diag(st, pairs, shell_at):
    md = st.md
    F = {a: st.fock(a) for a in range(len(md.shells))}
    g, d = np.zeros(len(pairs)), np.zeros(len(pairs))
    for i, (l, p, q) in enumerate(pairs):
        cp, cq = st.C[l][:, p], st.C[l][:, q]
        Fp = F[shell_at[(l, p)]]
        Fq = F.get(shell_at.get((l, q)), None)
        g[i] = 2 * (cq @ Fp @ cp - (cp @ Fq @ cq if Fq is not None else 0.0))
        h = cq @ Fp @ cq - cp @ Fp @ cp
        if Fq is not None:
            h += cp @ Fq @ cp - cq @ Fq @ cq
        d[i] = 2 * h
    return g, d, F


def rotate(C, pairs, x, nbf):
    out = {l: C[l].copy() for l in C}
    for l in range(len(nbf)):
        Kl = np.zeros((nbf[l], nbf[l]))
        for (ll, p, q), v in zip(pairs, x):
            if ll == l:
                Kl[q, p] = v
                Kl[p, q] = -v
        if np.any(Kl):
            out[l] = C[l] @ expm(Kl)      # phi_p -> phi_p + v phi_q, phi_q -> phi_q - v phi_p
    return out


def gen_eig(F, S):
    s, U = np.linalg.eigh(S)
    X = U / np.sqrt(s)
    e, v = np.linalg.eigh(X.T @ F @ X)
    return e, X @ v


def guess(bs, md, iters=30, damp=0.5, log=None):
    """Damped iterations on the field of all the electrons (h + sum_b <q_b> G_b), lowest eigenvectors occupied."""
    C = {l: gen_eig(bs.h[l], bs.S[l])[1] for l in range(len(bs.nbf))}
    occ = sorted(md.nocc)
    Fold, Eold = None, None
    for it in range(iters):
        st = State(bs, md, C)
        E = st.energy()
        if Eold is not None and abs(E - Eold) < 1e-6:
            break
        Eold = E
        F = {l: bs.h[l] + sum(md.A[b] * st.Gm(l, b) for b in range(len(md.shells))) for l in occ}
        if Fold is not None:
            F = {l: (1 - damp) * F[l] + damp * Fold[l] for l in F}
        Fold = F
        for l in occ:
            C[l] = gen_eig(F[l], bs.S[l])[1]
    return C


def optimize(bs, md, C, gtol=1e-7, itmax=500, mem=12, log=print):
    pairs, shell_at = rotation_pairs(md, bs.nbf)
    st = State(bs, md, C)
    E = st.energy()
    g, d, _ = grad_diag(st, pairs, shell_at)
    S_, Y_ = [], []
    for it in range(itmax):
        gmax = float(np.abs(g).max()) if len(g) else 0.0
        if log and (it % 10 == 0 or gmax < gtol):
            log(f'  it {it:3d}  E {E:.12f}  max|g| {gmax:.2e}')
        if gmax < gtol:
            return st, dict(it=it, gmax=gmax, E=E)
        # L-BFGS two-loop, H0 = diagonal of the approximate Hessian
        h0 = 1.0 / np.maximum(np.abs(d), 0.05)
        qv = g.copy()
        al = []
        for s, y in reversed(list(zip(S_, Y_))):
            a = (s @ qv) / (y @ s)
            al.append(a)
            qv -= a * y
        z = h0 * qv
        for (s, y), a in zip(zip(S_, Y_), reversed(al)):
            b = (y @ z) / (y @ s)
            z += s * (a - b)
        step = -z
        if step @ g >= 0:                     # not a descent direction: restart from the diagonal
            S_, Y_ = [], []
            step = -h0 * g
        mx = np.abs(step).max()
        if mx > 0.5:
            step *= 0.5 / mx
        # the energy (~1e3 Eh) carries rounding noise of ~1e-12 relative: a rise below `noise` is accepted
        noise = 1e-12 * max(1.0, abs(E))
        t = 1.0
        for _ in range(8):
            Cn = rotate(st.C, pairs, t * step, bs.nbf)
            stn = State(bs, md, Cn)
            En = stn.energy()
            if En <= E + 1e-4 * t * (step @ g) or En - E < noise:
                break
            t *= 0.5
        else:
            if gmax < 10 * gtol:
                if log:
                    log(f'  line search stalled at max|g| {gmax:.2e} (rounding noise); accepted')
                return st, dict(it=it, gmax=gmax, E=E)
            if not S_:
                raise RuntimeError(f'line search failed at max|g| {gmax:.2e}')
            S_, Y_ = [], []
            continue
        gn, dn, _ = grad_diag(stn, pairs, shell_at)
        s, y = t * step, gn - g                # the local coordinates of the new point are taken as those of the old
        if y @ s > 1e-14:
            S_.append(s)
            Y_.append(y)
            if len(S_) > mem:
                S_.pop(0)
                Y_.pop(0)
        st, E, g, d = stn, En, gn, dn
    raise RuntimeError(f'not converged in {itmax} iterations (max|g| {np.abs(g).max():.2e})')


# ------------------------------------------------------------------------------------------------ virtuals

def default_virtuals(md, lmax):
    out = {}
    for l in range(lmax + 1):
        sh = [i for i, k in enumerate(md.shells) if k[1] == l]
        open_ = [i for i in sh if not md.closed[i]]
        if open_:
            out[l] = 'open:' + shell_name(*md.shells[open_[-1]])
        elif sh:
            out[l] = 'vn'
        else:
            out[l] = 'h'
    return out


def virtual_operator(st, l, spec):
    md, bs = st.md, st.bs
    if spec == 'h':
        return bs.h[l]
    if spec == 'vn':
        return bs.h[l] + sum(md.A[b] * st.Gm(l, b) for b in range(len(md.shells)))
    kind, _, name = spec.partition(':')
    m = re.match(r'^(\d+)([a-z])$', name)
    if kind not in ('open', 'fock') or not m:
        raise ValueError(f'bad virtual spec {spec!r}')
    key = (int(m.group(1)), LETTERS.index(m.group(2)))
    if key not in md.shells or key[1] != l:
        raise ValueError(f'{spec!r}: {name} is not an occupied shell of symmetry {LETTERS[l]}')
    a = md.shells.index(key)
    if kind == 'fock':
        return st.fock(a) / md.A[a]
    g = 2 * md.B[a] / md.A[a]
    F = bs.h[l].copy()
    for b in range(len(md.shells)):
        if b != a and md.C[a, b] != 0:
            F = F + md.C[a, b] / md.A[a] * st.Gm(l, b)
    T = 2 * st.Jm(l, a, 0) - st.Km(l, a, 0)
    T = T - (2 * l + 1) / (4 * l + 1) * sum(w3(l, k, l) * (2 * st.Jm(l, a, k) - st.Km(l, a, k))
                                            for k in range(2, 2 * l + 1, 2))
    return F + g * T


def complete(st, specs):
    """Canonical occupied orbitals (equivalent groups diagonalize their common operator) and virtuals."""
    md, bs = st.md, st.bs
    C = {l: st.C[l].copy() for l in st.C}
    eps_v, eps_o = {}, {}
    shell_at = {md.idx[k]: i for i, k in enumerate(md.shells)}
    for l in range(len(bs.nbf)):
        no = md.nocc.get(l, 0)
        S = bs.S[l]
        # equivalent occupied groups (closed shells): diagonalize the field of all the electrons there
        grp = [p for p in range(no) if md.closed[shell_at[(l, p)]]]
        if len(grp) > 1 and all(md.equiv.get((shell_at[(l, p)], shell_at[(l, q)]), False)
                                for i, p in enumerate(grp) for q in grp[i + 1:]):
            Fv = virtual_operator(st, l, 'vn')
            X = C[l][:, grp]
            e, v = np.linalg.eigh(X.T @ Fv @ X)
            C[l][:, grp] = X @ v
        # virtuals
        Op = virtual_operator(st, l, specs[l])
        Co = C[l][:, :no]
        Pr = np.eye(bs.nbf[l]) - Co @ Co.T @ S
        Xc = Pr @ C[l][:, no:]
        s, U = np.linalg.eigh(Xc.T @ S @ Xc)
        Xo = Xc @ U / np.sqrt(s)
        e, v = np.linalg.eigh(Xo.T @ Op @ Xo)
        C[l] = np.column_stack([Co, Xo @ v]) if no else Xo @ v
        eps_v[l] = e
    st2 = State(bs, md, C)
    for a, k in enumerate(md.shells):
        l, j = md.idx[k]
        c = C[l][:, j]
        eps_o[shell_name(*k)] = float(c @ st2.fock(a) @ c / md.A[a])
    return st2, eps_o, eps_v


# ------------------------------------------------------------------------------------------------ deck

def _group_span(deck, name):
    """(start, end) of the NAMELIST group &name ... / (case-insensitive), end after the '/'."""
    m = re.search(r'(?im)^\s*&' + name + r'\b', deck)
    if not m:
        return None
    j = m.end()
    q = None
    while j < len(deck):
        ch = deck[j]
        if q:
            if ch == q:
                q = None
        elif ch in "'\"":
            q = ch
        elif ch == '/':
            k = deck.find('\n', j)
            return m.start(), (len(deck) if k < 0 else k + 1)
        j += 1
    raise ValueError(f'&{name} has no closing /')


def patch_deck(deck, basvc, nbf):
    """An ATOMCI deck that takes the CI orbitals from the orbital file (&TR ITVCI=1 + &GET) -> the same deck
    with &TR ITVCI=0 and these orbitals in &BASVC. The columns of cahf (occupied in n order, then virtuals) are
    those of an ATOMCI SCF/MCSCF orbital file, so the deck's MPOB stays valid. Needs NOB = NBF = the basis."""
    sp = _group_span(deck, 'tr')
    if not sp:
        raise ValueError('the deck has no &TR')
    tr = deck[sp[0]:sp[1]]
    def ints(key):
        m = re.search(r'(?i)\b' + key + r'\s*=\s*([\d,\s]+)', tr)
        return [int(x) for x in re.findall(r'\d+', m.group(1))] if m else None
    nob, nbf_d = ints('nob'), ints('nbf')
    if nbf_d is None or nbf_d != list(nbf) or (nob and nob != list(nbf)):
        raise ValueError(f'&TR NBF/NOB {nbf_d}/{nob} do not match the basis {list(nbf)} (NOB = NBF needed)')
    if not re.search(r'(?i)\bitvci\s*=\s*1', tr):
        raise ValueError('&TR does not read the orbital file (ITVCI=1): nothing to replace')
    tr2 = re.sub(r'(?i)(\bitvci\s*=\s*)1', r'\g<1>0', tr, count=1)
    out = deck[:sp[0]] + tr2 + ' &BASVC IUNIT=5, /\n' + basvc + deck[sp[1]:]
    g = _group_span(out, 'get')
    if not g:
        raise ValueError('the deck has no &GET after &TR')
    m = re.search(r'(?i)\bivcs\s*=\s*(\d+)', out[g[0]:g[1]])
    unit = int(m.group(1)) if m else 27
    out = out[:g[0]] + out[g[1]:]
    notes = []
    # the orbital file is no longer read: do not require it to exist
    pat = re.compile(r'(?im)^(OPEN\s+UNIT\s*=\s*' + str(unit) + r'\b[^\n]*?)\s+STATUS\s*=\s*OLD\b')
    if pat.search(out):
        out = pat.sub(r'\1', out)
        notes.append(f'OPEN UNIT={unit}: STATUS=OLD removed (the orbital file is no longer read)')
    c = _group_span(out, 'cntl')
    if c:
        m = re.search(r'(?i)nrnfg\s*=\s*([\d,\s]+)', out[c[0]:c[1]])
        if m and [int(x) for x in re.findall(r'\d+', m.group(1))][1:2] == [1]:
            notes.append('&CNTL NRNFG(2)=1: the MCSCF step still runs, but the CI uses the &BASVC orbitals')
    return out, notes


# ------------------------------------------------------------------------------------------------ output

def write_basvc(path, C, nbf):
    """ATOMCI's reader of &BASVC (readfa in src/readia.fpl) takes fixed-point numbers only (no exponent) on
    lines of at most 80 characters: 15 decimals, three numbers a line."""
    with open(path, 'w') as f:
        for l in range(len(nbf)):
            for j in range(nbf[l]):
                v = [f'{x:.15f}' for x in C[l][:, j]]
                if any(len(t) > 24 for t in v):
                    raise ValueError('a coefficient too large for the &BASVC format')
                for i in range(0, len(v), 3):
                    f.write(' ' + '  '.join(f'{t:>22s}' for t in v[i:i + 3]) + '\n')
            f.write(' )\n')


def run(args):
    bs = Basis(args.basis, args.z)
    configs = [parse_config(c) for c in args.config]
    weights = args.weight or [1.0] * len(configs)
    md = Model(configs, weights)
    lmax = len(bs.nbf) - 1
    for (n, l) in md.shells:
        if l > lmax or md.idx[(n, l)][1] >= bs.nbf[l]:
            raise ValueError(f'the basis has too few {LETTERS[l]} functions for {shell_name(n, l)}')
    specs = default_virtuals(md, lmax)
    for v in args.virtual or []:
        let, _, spec = v.partition('=')
        specs[LETTERS.index(let)] = spec
    log = (lambda s: print(s, file=sys.stderr)) if not args.quiet else None
    if log:
        log(f'Z {args.z}, basis {args.basis} {bs.nbf}, shells ' +
            ' '.join(f'{shell_name(*k)}:{a:g}' for k, a in zip(md.shells, md.A)))
    C0 = guess(bs, md)
    st, info = optimize(bs, md, C0, gtol=args.gtol, log=log)
    st, eps_o, eps_v = complete(st, specs)
    E = st.energy()
    rexp = {}
    for a, k in enumerate(md.shells):
        P = st.P[a]
        rexp[shell_name(*k)] = float(np.sum(P * P * bs.r * bs.w))
    nelec = float(md.A.sum())
    res = dict(program='cahf', Z=args.z, basis=args.basis, nbf=bs.nbf,
               configs=args.config, weights=md.weights, mean_electrons=nelec,
               shells={shell_name(*k): dict(A=float(md.A[a]), B=float(md.B[a]), closed=md.closed[a])
                       for a, k in enumerate(md.shells)},
               E_average=E, iterations=info['it'], max_gradient=info['gmax'],
               eps_occupied=eps_o, r_mean=rexp, virtual_operator={LETTERS[l]: s for l, s in specs.items()},
               eps_virtual={LETTERS[l]: [float(x) for x in e] for l, e in eps_v.items()})
    if args.out:
        json.dump(res, open(args.out + '.json', 'w'), indent=1)
        write_basvc(args.out + '.basvc', st.C, bs.nbf)
        np.savez(args.out + '.npz', **{LETTERS[l]: st.C[l] for l in st.C})
        if args.deck:
            deck, notes = patch_deck(open(args.deck).read(), open(args.out + '.basvc').read(), bs.nbf)
            open(args.out + '.deck', 'w').write(deck)
            for n in notes:
                print('note:', n, file=sys.stderr)
    return res, st


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--basis', required=True, help='ATOMCI native GTO basis file')
    ap.add_argument('--z', type=float, required=True, help='nuclear charge')
    ap.add_argument('--config', action='append', required=True, help='e.g. "[Ar] 3d2 4s1"; repeat to average')
    ap.add_argument('--weight', action='append', type=float, help='weight of each --config (default equal)')
    ap.add_argument('--virtual', action='append', help='l=spec, e.g. d=open:3d, s=vn, f=h (see VIRTUAL)')
    ap.add_argument('--gtol', type=float, default=1e-7)
    ap.add_argument('--out', help='output prefix (PREFIX.json, .basvc, .npz)')
    ap.add_argument('--deck', help='an ATOMCI deck with &TR ITVCI=1 + &GET (e.g. from atinpgen): write PREFIX.deck '
                                   'with these orbitals in &BASVC instead')
    ap.add_argument('--quiet', action='store_true')
    a = ap.parse_args(argv)
    res, _ = run(a)
    print(json.dumps({k: res[k] for k in ('E_average', 'iterations', 'eps_occupied', 'r_mean')}, indent=1))


if __name__ == '__main__':
    main()
