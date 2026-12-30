#!/usr/bin/env python3
"""check_acorb.py ACORB ACORB_PY DATA TMP -- the checks of c/tests/acorb/check.sh.

1. acorb (C) and acorb.py (Python) on the same inputs: the same table columns and JSON
   entries, numbers to 1e-11 (relative to max(1, |value|)); the same --list-sets lines.
2. The binary vectors after TR, MCSCF and the natural orbitals are orthonormal (1e-11);
   the input set 1 of the boron IVCS is not, and its norm is reported, not refused.
3. The basis of nfaii.head is that of the text basis file (R(r) to 1e-12).
4. The vectors of the binary files are those printed in run.out (|<bin|txt>| to 1e-7).
5. Occupations from run.out: they add up to the number of electrons (1e-5), and so does
   the density on the grid up to the tail beyond rmax (1e-3).
"""
import importlib.util
import json
import math
import os
import subprocess
import sys

import numpy as np

acorb, acorb_py, data, tmp = sys.argv[1:5]
spec = importlib.util.spec_from_file_location("acorb_mod", acorb_py)
mod = importlib.util.module_from_spec(spec)
sys.modules["acorb_mod"] = mod  # the dataclasses of the module look themselves up there
spec.loader.exec_module(mod)

TOL = 1e-11
nbad = 0


def bad(msg):
    global nbad
    nbad += 1
    print("   WRONG: " + msg)


def run(cmd):
    p = subprocess.run(cmd, capture_output=True, text=True)
    if p.returncode != 0:
        print(p.stdout + p.stderr)
        raise SystemExit(f"check_acorb: failed: {' '.join(cmd)}")
    return p.stdout


def table(path):
    head, rows = None, []
    for line in open(path):
        if line.startswith("#") or not line.strip():
            continue
        f = line.replace(",", "\t").split("\t")
        if head is None:
            head = [x.strip() for x in f]
        else:
            rows.append([float(x) for x in f])
    return head, np.array(rows)


def close(a, b):
    return abs(a - b) <= TOL * max(1.0, abs(b))


def same_json(a, b, where):
    if isinstance(b, dict):
        if not isinstance(a, dict) or set(a) != set(b):
            return bad(f"{where}: keys {sorted(a) if isinstance(a, dict) else a} vs {sorted(b)}")
        for k in b:
            same_json(a[k], b[k], f"{where}.{k}")
    elif isinstance(b, list):
        if not isinstance(a, list) or len(a) != len(b):
            return bad(f"{where}: {a} vs {b}")
        for i, (x, y) in enumerate(zip(a, b)):
            same_json(x, y, f"{where}[{i}]")
    elif isinstance(b, float) or (isinstance(b, int) and not isinstance(b, bool) and isinstance(a, float)):
        if not isinstance(a, (int, float)) or not close(float(a), float(b)):
            bad(f"{where}: C {a!r}, Python {b!r}")
    elif a != b:
        bad(f"{where}: C {a!r}, Python {b!r}")


def compare(name, args, py_extra=(), c_extra=(), files=("orbitals", "summary")):
    """run both programs with args; Python also gets py_extra, C c_extra"""
    pc, pp = os.path.join(tmp, name + "_c"), os.path.join(tmp, name + "_py")
    run([acorb] + args + list(c_extra) + ["--digits", "16", "-o", pc])
    run([sys.executable, acorb_py] + args + list(py_extra) + ["--digits", "16", "-o", pp])
    fmt = "csv" if "csv" in args else "tsv"
    n0 = nbad
    for kind in files:
        if kind == "summary":
            same_json(json.load(open(pc + "_summary.json")), json.load(open(pp + "_summary.json")), name)
            continue
        hc, dc = table(f"{pc}_{kind}.{fmt}")
        hp, dp = table(f"{pp}_{kind}.{fmt}")
        if hc != hp or dc.shape != dp.shape:
            bad(f"{name} {kind}: columns {hc} vs {hp}")
            continue
        d = np.abs(dc - dp) / np.maximum(1.0, np.abs(dp))
        if d.max() > TOL:
            i, j = np.unravel_index(int(d.argmax()), d.shape)
            bad(f"{name} {kind}: {hc[j]} at r = {dp[i, 0]}: C {dc[i, j]!r}, Python {dp[i, j]!r}")
    s = json.load(open(pp + "_summary.json"))
    print(f"   {name}: {len(s['orbitals'])} orbitals, {'/'.join(files)} {'same' if nbad == n0 else 'DIFFERENT'}")
    return pp


def occ_args(summary_path):
    """--occ arguments with the occupations Python read from run.out (all orbitals)"""
    s = json.load(open(summary_path))
    by = {}
    for o in s["orbitals"]:
        by.setdefault(o["sym"], {})[o["index"]] = o["occ"]
    return ["--occ"] + [f"{l}:" + ",".join(repr(v[k]) for k in sorted(v)) for l, v in by.items()]


F = os.path.join(data, "gto_f_anion")
B = os.path.join(data, "sto_boron")
fao, fiv, fvec, fout = (os.path.join(F, x) for x in ("nfaii.head", "ivcs.bin", "nftrc2.bin", "run.out"))
bao, biv, bvec, bout = (os.path.join(B, x) for x in ("nfaii.head", "ivcs.bin", "nftrc2.bin", "run.out"))
grid = ["--rmax", "12", "--nr", "601"]

print("1. acorb and acorb.py")
for iv in (fiv, biv):
    lc = run([acorb, "--ivcs", iv, "--list-sets"])
    lp = run([sys.executable, acorb_py, "--ivcs", iv, "--list-sets"])
    if lc != lp:
        bad(f"--list-sets {iv}:\n{lc}{lp}")
print("   --list-sets: same lines")
compare("f_basis", ["--ao", fao, "--basis-only", "--select", "S:1-4", "P:1-4", "D:1-2"] + grid)
compare("f_hf", ["--ao", fao, "--ivcs", fiv, "--set", "1", "--occ", "S:2,2", "P:6", "--core", "S:1"] + grid,
        files=("orbitals", "density", "summary"))
# the natural orbitals of pass 2 with the occupations of run.out: Python reads them, C gets them
pall = os.path.join(tmp, "f_no_all")
run([sys.executable, acorb_py, "--ao", fao, "--ivcs", fiv, "--set", "3", "--out", fout, "--out-kind", "no",
     "-o", pall] + grid)
occ = occ_args(pall + "_summary.json")
sel = ["--core", "S:1", "--select", "S:1,2,3", "P:1,2,3", "D:1"]
compare("f_no", ["--ao", fao, "--ivcs", fiv, "--set", "3"] + sel + grid,
        py_extra=["--out", fout, "--out-kind", "no"], c_extra=occ, files=("orbitals", "density", "summary"))
compare("f_no_log_csv", ["--ao", fao, "--ivcs", fiv, "--set", "3", "--grid", "log", "--rmin", "1e-4",
                         "--rmax", "20", "--nr", "400", "--format", "csv", "--sign", "outer",
                         "--columns", "rR,P"] + sel,
        py_extra=["--out", fout, "--out-kind", "no"], c_extra=occ, files=("orbitals", "density", "summary"))
compare("f_wrtcp", ["--ao", fao, "--vec", fvec, "--l-max", "2", "--sign", "raw"] + grid)
compare("b_basis", ["--ao", bao, "--basis-only", "--select", "S:1-3", "P:1-3"] + grid)
compare("b_input_set", ["--ao", bao, "--ivcs", biv, "--set", "1", "--select", "S:1,2", "P:1"] + grid)
ball = os.path.join(tmp, "b_no_all")
run([sys.executable, acorb_py, "--ao", bao, "--ivcs", biv, "--set", "2", "--out", bout, "--out-kind", "no",
     "-o", ball] + grid)
compare("b_no", ["--ao", bao, "--ivcs", biv, "--set", "2", "--core", "S:1", "--select", "S:1,2,3", "P:1,2,3",
                 "D:1"] + grid,
        py_extra=["--out", bout, "--out-kind", "no"], c_extra=occ_args(ball + "_summary.json"),
        files=("orbitals", "density", "summary"))
compare("b_wrtcp", ["--ao", bao, "--vec", bvec, "--select", "S:1,2", "P:1,2"] + grid)

print("2. orthonormality")
fb, bb = mod.load_basis_nfaii(fao), mod.load_basis_nfaii(bao)


def ortho(basis, vs):
    worst = 0.0
    for l, c in vs.by_l.items():
        bfs = basis.by_l[l]
        S = np.array([[mod.bfn_moment(x, y, 0) for y in bfs] for x in bfs])
        worst = max(worst, float(np.abs(c.T @ S @ c - np.eye(c.shape[1])).max()))
    return worst


for name, basis, vs in (("F- IVCS set 1 (HF)", fb, mod.load_ivcs_set(fiv, 1, fb)),
                        ("F- IVCS set 2", fb, mod.load_ivcs_set(fiv, 2, fb)),
                        ("F- IVCS set 3 (NO)", fb, mod.load_ivcs_set(fiv, 3, fb)),
                        ("F- nftrc2", fb, mod.load_wrtcp_vec(fvec, fb)),
                        ("B IVCS set 2 (NO)", bb, mod.load_ivcs_set(biv, 2, bb)),
                        ("B nftrc2", bb, mod.load_wrtcp_vec(bvec, bb))):
    w = ortho(basis, vs)
    print(f"   {name}: max |<i|j> - delta| = {w:.1e}")
    if w > TOL:
        bad(f"{name} not orthonormal")
s1 = json.load(open(os.path.join(tmp, "b_input_set_c_summary.json")))
n1 = [o["norm_analytic"] for o in s1["orbitals"]]
print(f"   B IVCS set 1 (input vectors): norms {', '.join(f'{x:.6f}' for x in n1)}, reported")
if all(abs(x - 1.0) < 1e-6 for x in n1):
    bad("the input set of boron was expected not to be normalized")

print("3. binary and text basis")
for name, basis, txt in (("F- GTO", fb, os.path.join(F, "f_qzp_ddh.bas")), ("B STO", bb, os.path.join(B, "boron.basis.txt"))):
    tb = mod.load_basis_text(txt)
    r = np.linspace(0.0, 12.0, 601)
    w = 0.0
    for l, bfs in basis.by_l.items():
        if len(tb.by_l.get(l, [])) != len(bfs):
            bad(f"{name}: {len(tb.by_l.get(l, []))} text functions of l = {l}, {len(bfs)} binary")
            continue
        for x, y in zip(bfs, tb.by_l[l]):
            w = max(w, float(np.abs(mod.eval_bfn(x, r) - mod.eval_bfn(y, r)).max()))
    print(f"   {name}: max |R_bin - R_txt| = {w:.1e}")
    if w > 1e-12:
        bad(f"{name}: binary and text basis differ")

print("4. binary and printed vectors")
for name, basis, vs, out, kind in (("F- HF (MCMAIN)", fb, mod.load_ivcs_set(fiv, 1, fb), fout, "hf"),
                                   ("F- NO (RSMAIN)", fb, mod.load_ivcs_set(fiv, 3, fb), fout, "no"),
                                   ("B NO (RSMAIN)", bb, mod.load_ivcs_set(biv, 2, bb), bout, "no")):
    text = open(out, errors="replace").read()
    tv = mod.parse_mcmain_hf(text) if kind == "hf" else mod.parse_rsmain_no(text, basis)
    w, n = 0.0, 0
    for l, c in tv.by_l.items():
        bfs = basis.by_l[l]
        S = np.array([[mod.bfn_moment(x, y, 0) for y in bfs] for x in bfs])
        cb = vs.by_l[l][:, : c.shape[1]]
        for k in range(c.shape[1]):
            ov = abs(float(cb[:, k] @ S @ c[:, k])) / math.sqrt(float(c[:, k] @ S @ c[:, k]))
            w = max(w, abs(1.0 - ov))
            n += 1
    print(f"   {name}: {n} orbitals, max |1 - |<bin|txt>|| = {w:.1e}")
    if w > 1e-7:
        bad(f"{name}: binary and printed vectors differ")

print("5. electrons")
for name, path, ne in (("F- pass 2 NO", pall, 10.0), ("B NO", ball, 5.0)):
    s = json.load(open(path + "_summary.json"))
    tot = s["total_electrons"]
    line = open(path + "_density.tsv").read().split("integral_on_grid:")[1].split()[0]
    print(f"   {name}: sum of occupations {tot:.8f}, density on the grid to 12 bohr {float(line):.8f}")
    if abs(tot - ne) > 1e-5 or abs(float(line) - ne) > 1e-3:
        bad(f"{name}: not {ne} electrons")

print(f"acorb {'passed' if nbad == 0 else f'FAILED ({nbad})'}")
sys.exit(1 if nbad else 0)
