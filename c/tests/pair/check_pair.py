#!/usr/bin/env python3
"""check_pair.py ac2rdm acpair acorb CFPTBL DIR TMP -- the pair density of ac2rdm
and acpair against formulas that use none of the angular code of ATOMCI2.

  he   He 1S, full CI in s, p, d, f functions: the wavefunction is solved here
       with integrals by quadrature, Psi = sum C^l_ab R_a(r1) R_b(r2) P_l(cos),
       and |Psi|^2 is compared with the tables of acpair point by point
  hf   closed shells (Ne, a small basis; S the overlap of the radial functions):
       A_k = N^2/2 delta_k0 - sum (2l+1)(2l'+1) (l k l'; 000)^2 S^2
  p2   two p electrons in 3P (C) have |Psi|^2 = (3/2) sin^2(theta): A_2 = -1/5
"""
import json
import math
import subprocess
import sys

import numpy as np

ac2rdm, acpair, acorb, cfptbl, data, tmp = sys.argv[1:7]
bad = 0


def check(what, x, tol):
    global bad
    ok = x < tol
    bad += not ok
    print(f"  {what:<66s} {x:8.1e}  {'ok' if ok else 'FAILED (' + str(tol) + ')'}")


def run(*a, rc=0):
    p = subprocess.run([str(x) for x in a], capture_output=True, text=True)
    if (p.returncode != 0) != (rc != 0):
        sys.exit(f"{' '.join(map(str, a))}: exit {p.returncode}\n{p.stdout}{p.stderr}")
    return p


def pair(name, *opt, dense=()):
    d = f"{data}/{name}"
    o = f"{tmp}/{name}"
    run(ac2rdm, cfptbl, d + "/nfte.bin", d + "/nftri.bin", *dense, "-o", o + ".ci")
    run(ac2rdm, cfptbl, d + "/nfte.bin", d + "/nftri.bin", "--csf", 1, "-o", o + ".hf")
    run(acpair, "--ao", d + "/nfaii.head", "--vec", d + "/nftrc2.bin", "--rdm2", o + ".ci", "--ref",
        o + ".hf", "--digits", 16, "-o", o, *opt)
    return json.load(open(o + "_pair_summary.json"))


def table(path):
    lines = [x for x in open(path) if not x.startswith("#") and x.strip()]
    head = lines[0].split()
    a = np.array([[float(y) for y in x.split()] for x in lines[1:]])
    return {h: a[:, i] for i, h in enumerate(head)}


def rules(name, j):
    for s in ("density", "ref"):
        q = j[s]
        check(f"{name} {s}: number of pairs", abs(q["pair_trace_err"]), 1e-11)
        check(f"{name} {s}: E_ee from the orbitals and from the CI", abs(q["e_ee_err"]), 1e-10)


def simpson(y, x):
    return (y[0] + y[-1] + 4 * y[1:-1:2].sum() + 2 * y[2:-1:2].sum()) * (x[1] - x[0]) / 3


def threej2(l, k, m):
    """(l k m; 0 0 0)^2"""
    s = l + k + m
    if s % 2 or k < abs(l - m) or k > l + m:
        return 0.0
    f = math.factorial
    g = s // 2
    return (f(s - 2 * l) * f(s - 2 * k) * f(s - 2 * m) / f(s + 1) *
            (f(g) / (f(g - l) * f(g - k) * f(g - m))) ** 2)


# ---- He --------------------------------------------------------------------
print("He 1S, full CI")
r1 = 0.7
j = pair("he", "--r1", r1, "--radial", "--nr", 41, "--rmax", 4)
rules("he", j)
# the basis of the deck (he/run.bas), normalized on the grid
h = 0.004
x = np.arange(-32.0, 4.0, h)       # the kinetic energy of s needs r down to ~1e-14
r = np.exp(x)
w = h * r
R = {l: [] for l in range(4)}
pts = np.linspace(0.0, 4.0, 41)
Q = {l: [] for l in range(4)}       # at the points of the tables
Q1 = {l: [] for l in range(4)}      # at r1
tok = [t for t in open(f"{data}/he/run.bas").read().split("\n")[1:]]
tok = " ".join(tok).split()
i = 0
while tok[i] in "SPDF":
    l, n = "SPDF".index(tok[i]), int(tok[i + 1])
    al = np.array(tok[i + 3:i + 3 + n], float)
    co = np.array(tok[i + 3 + n:i + 3 + 2 * n], float) * al ** ((2 * l + 3) / 4)
    i += 3 + 2 * n
    fn = [(co[:, None] * np.exp(-al[:, None] * q ** 2)).sum(0) * q ** l for q in (r, pts, np.array([r1]))]
    c = 1 / math.sqrt((w * r ** 2 * fn[0] ** 2).sum())
    R[l].append(c * fn[0]), Q[l].append(c * fn[1]), Q1[l].append(c * fn[2][0])
B = [(l, a) for l in range(4) for a in range(len(R[l]))]
for l in range(4):                  # orthonormal functions of each l
    M = np.array(R[l])
    T = np.linalg.inv(np.linalg.cholesky((M * w * r ** 2) @ M.T))
    R[l], Q[l], Q1[l] = T @ M, T @ np.array(Q[l]), T @ np.array(Q1[l])


def yk(k, f):
    """int f(s) r_<^k / r_>^(k+1) ds, f = R R r^2, trapezoid in ln r with the
    end corrections of a cumulative integral"""
    def cum(g):
        c = np.zeros_like(g)
        # cubic through four points for each step
        d = h / 24 * (-g[:-3] + 13 * g[1:-2] + 13 * g[2:-1] - g[3:])
        c[1] = h / 2 * (g[0] + g[1])
        c[2:-1] = c[1] + np.cumsum(d)
        c[-1] = c[-2] + h / 2 * (g[-1] + g[-2])
        return c
    a = cum(f * r ** (k + 1))
    b = cum(f * r ** (-k))
    return a / r ** (k + 1) + (b[-1] - b) * r ** k


conf = [(l, a, b) for l in range(4) for a in range(len(R[l])) for b in range(len(R[l]))]
nc = len(conf)
D = {(l, a, b): R[l][a] * R[l][b] * r ** 2 for l, a, b in conf}
# one-electron part: -1/2 (R'' ...) by the derivative on the grid
one = {}
for l in range(4):
    u = R[l] * r
    du = np.zeros_like(u)
    du[:, 3:-3] = (45 * (u[:, 4:-2] - u[:, 2:-4]) - 9 * (u[:, 5:-1] - u[:, 1:-5]) + (u[:, 6:] - u[:, :-6])) / (60 * h)
    du /= r
    one[l] = 0.5 * (du * w) @ du.T + (u * w * (l * (l + 1) / (2 * r ** 2) - 2 / r)) @ u.T
H = np.zeros((nc, nc))
Y = {}
for p, (l, a, b) in enumerate(conf):
    for q, (m, c, d) in enumerate(conf):
        v = 0.0
        if l == m:
            v += one[l][a, c] * (b == d) + one[l][b, d] * (a == c)
        # Psi = sum C sqrt(2l+1) P_l(cos) R R / 4 pi
        for k in range(abs(l - m), l + m + 1, 2):
            f = R[l][a] * R[m][c] * r ** 2
            key = (k, l, a, m, c)
            if key not in Y:
                Y[key] = yk(k, f)
            v += math.sqrt((2 * l + 1) * (2 * m + 1)) * threej2(l, k, m) * \
                (w * R[l][b] * R[m][d] * r ** 2 * Y[key]).sum()
        H[p, q] = v
ev, C = np.linalg.eigh(H)
C = C[:, 0]
check("energy", abs(ev[0] - j["density"]["energy_total"]), 1e-9)


def psi(fa, fb, cs):
    """4 pi Psi at radii given by the function values fa[l][a], fb[l][b]"""
    s = 0.0
    for q, (l, a, b) in enumerate(conf):
        s = s + C[q] * math.sqrt(2 * l + 1) * fa[l][a] * fb[l][b] * np.polynomial.legendre.legval(
            cs, [0] * l + [1])
    return s


t = table(f"{tmp}/he_2d_hole.tsv")
n2 = np.round(t["r2_bohr"] / 0.1).astype(int)
cs = np.cos(np.radians(np.linspace(0, 180, 91)))[np.round(t["theta_deg"] / 2).astype(int)]
Qn = {l: [Q[l][a][n2] for a in range(len(R[l]))] for l in range(4)}
p = (r1 * pts[n2] * psi(Q1, Qn, cs)) ** 2
rho = {}
for l in range(4):
    Cl = np.zeros((len(R[l]),) * 2)
    for q, (m, a, b) in enumerate(conf):
        if m == l:
            Cl[a, b] = C[q]
    rho[l] = 2 * Cl @ Cl.T
n1 = sum(r1 ** 2 * Q1[l] @ rho[l] @ Q1[l] for l in range(4))
check("density of the other electron, one at r1 = 0.7 bohr", np.abs(2 * p / n1 - t["rho2_cond"]).max(), 1e-9)
t = table(f"{tmp}/he_radial.tsv")
a, b = np.round(t["r1_bohr"] / 0.1).astype(int), np.round(t["r2_bohr"] / 0.1).astype(int)
g = 0.0
for l in range(4):
    s = 0.0
    for q, (m, x1, x2) in enumerate(conf):
        if m == l:
            s = s + C[q] * Q[l][x1][a] * Q[l][x2][b]
    g = g + (pts[a] * pts[b] * s) ** 2
check("radial pair density", np.abs(g - t["G"]).max(), 1e-9)
t = table(f"{tmp}/he_angular.tsv")
A = np.zeros(7)
for q, (l, a, b) in enumerate(conf):
    for z, (m, c, d) in enumerate(conf):
        for k in range(abs(l - m), l + m + 1, 2):
            A[k] += C[q] * C[z] * math.sqrt((2 * l + 1) * (2 * m + 1)) * threej2(l, k, m) * \
                (w * R[l][a] * R[m][c] * r ** 2).sum() * (w * R[l][b] * R[m][d] * r ** 2).sum()
P = np.polynomial.legendre.legval(t["cos_theta"], (2 * np.arange(7) + 1) * A)
check("distribution of the angle", np.abs(P - t["P_cos_total"]).max(), 1e-9)
check("Hartree-Fock: flat distribution", np.abs(t["P_cos_total"] - t["dP_cos_total"] - 1).max(), 1e-12)

# ---- closed-shell Hartree-Fock ----------------------------------------------
print("closed shells, Hartree-Fock formula")


def occupied(path):
    """the orbitals (l, index) in the file of a single CSF"""
    o = set()
    for x in open(path):
        if x[0] != "#":
            y = x.split()
            o |= {(int(y[2 * q]), int(y[2 * q + 1])) for q in range(4)}
    return sorted(o)


name = "ne"
j = pair(name)
rules(name, j)
A = j["ref"]["A_k"] + [0.0] * 7
occ = occupied(f"{tmp}/{name}.hf")
ls = [l for l, _ in occ]
assert ls == [0, 0, 1]
d = f"{data}/{name}"
run(acorb, "--ao", d + "/nfaii.head", "--vec", d + "/nftrc2.bin", "--grid", "log", "--rmin", 1e-8, "--rmax", 60,
    "--h", 0.01, "--digits", 16, "--columns", "R", "-o", f"{tmp}/orb")
t = table(f"{tmp}/orb_orbitals.tsv")
q = t["r_bohr"]
S = np.array([[(0.01 * q ** 3 * t[f"R_{'SP'[l]}{a}"] * t[f"R_{'SP'[m]}{b}"]).sum() for m, b in occ] for l, a in occ])
check("Ne: overlaps of the orbitals, ns with ns'", np.abs(S[:2, :2] - np.eye(2)).max(), 1e-10)
for k in range(3):
    want = (50.0 if k == 0 else 0.0) - sum(
        (2 * l + 1) * (2 * m + 1) * threej2(l, k, m) * S[a, b] ** 2 for a, l in enumerate(ls) for b, m in enumerate(ls))
    check(f"Ne: A_{k} by the formula", abs(A[k] - want), 1e-9)
t = table(f"{tmp}/{name}_angular.tsv")
for c in ("total", "valence"):
    check(f"Ne: integral of dP over the angle, {c}", abs(simpson(t[f"dP_sin_{c}"], np.radians(t["theta_deg"]))), 1e-6)
check("Ne: 1s closed, so 28 valence pairs", abs(j["density"]["pair_trace_valence"] - 28), 1e-11)
run(ac2rdm, cfptbl, d + "/nfte.bin", d + "/nftri.bin", "--dense", 0, "-o", f"{tmp}/dav")
g = [dict((tuple(x.split()[:9]), float(x.split()[9])) for x in open(f) if x[0] != "#") for f in (f"{tmp}/dav", f"{tmp}/{name}.ci")]
check("Ne: Gamma by Davidson and by LAPACK",
      max(abs(g[0].get(k, 0.0) - g[1].get(k, 0.0)) for k in set(g[0]) | set(g[1])), 1e-7)

# ---- open shells -------------------------------------------------------------
print("open p shells, Hartree-Fock")
j = pair("c")
rules("c 3P", j)
core = "S:" + ",".join(str(a) for l, a in occupied(f"{tmp}/c.hf") if l == 0)
q = pair("c", "--core", core)["ref"]
check("2p2 3P: one pair", abs(q["pair_trace_valence"] - 1), 1e-12)
check("2p2 3P: A_2 = -1/5, P = (3/2) sin^2", abs(q["A_k_valence"][2] + 0.2), 1e-12)

# ---- refusals ----------------------------------------------------------------
print("refusals")
d = f"{data}/c"
a = ["--ao", d + "/nfaii.head", "--vec", d + "/nftrc2.bin", "--rdm2", f"{tmp}/c.ci", "-o", f"{tmp}/x"]
for what, extra, msg in (
        ("--core with an orbital that is not a core orbital", ["--core", "S:1"], "is not a core orbital"),
        ("--core with an orbital that does not exist", ["--core", "S:99"], "not in"),
        ("--ref of another atom", ["--ref", f"{tmp}/he.ci"], "differ"),
        ("--r1 0", ["--r1", "0"], "--r1 is")):
    p = run(acpair, *a, *extra, rc=1)
    check(what, 0.0 if msg in p.stderr else 1.0, 0.5)
p = run(ac2rdm, cfptbl, d + "/nfte.bin", f"{data}/he/nftri.bin", "-o", f"{tmp}/x", rc=1)
check("integrals of another run", 0.0 if "expected" in p.stderr else 1.0, 0.5)
print("pair density " + ("FAILED" if bad else "passed"))
sys.exit(bad != 0)
