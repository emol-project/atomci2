#!/usr/bin/env python3
"""acorb.py -- radial functions of ATOMCI2 orbitals as tables for plotting programs.

The companion of the C tool c/build/acorb (c/tools/acorb.c), which reads the binary files.
This script reads the same binary files and in addition the printed output (occupation
numbers of natural orbitals, orbital energies, or the vectors themselves when the binary
files were not kept), text basis files, and subtracts two density tables. Both write the
same files; c/tests/acorb/check.sh compares them. Manual: docs/ORBITAL_EXPORT.md.

Written by the requester as the reference implementation acorb.py (2026-12-12);
changed for ATOMCI2: the generator name, --digits, r printed with --digits on a log grid,
numpy.trapz for numpy < 2.

Extracts radial wavefunctions R(r), r*R(r), radial probability densities P(r) = r^2 |R(r)|^2,
shell-resolved electron densities rho(r), density differences, and exact analytic radial
moments/node diagnostics from ATOMCI2 binary or text outputs into plain-text TSV/CSV and JSON
for external plotting tools (gnuplot, matplotlib, Igor, Origin, Excel, etc.).

Supports BOTH GTO and STO basis sets and ALL ATOMCI2 orbital types:
  1. Contracted/primitive AO basis functions (--basis-only from fort.18 or .bas/.basis.txt)
  2. Multi-set IVCS binary vectors (--ivcs fort.27 / atom.NO, with --list-sets and --set N)
  3. WRTCP binary vectors (--vec fort.21, identical to c/src/ac_basis.c)
  4. Text outputs (--out run.out --out-kind hf|no), standalone or merged with binary vectors
     to attach NO occupation numbers / HF eigenvalues to 64-bit binary coefficients.

Dependencies: Python 3.9+, numpy (no scipy required).
"""

from __future__ import annotations

import argparse
import dataclasses
import json
import math
import os
import re
import struct
import sys
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

_trapz = getattr(np, "trapezoid", None) or np.trapz

ANG_LETTERS = "SPDFGHIKLMNOQRTUVWXYZ"
AC_BASIS_MAXL = 20
AC_BASIS_MAXPRIM = 40


# =============================================================================
# Data structures
# =============================================================================
@dataclasses.dataclass
class BasisFunction:
    l: int
    n: int  # radial power r^(n-1); for standard GTO n = l + 1
    gto: bool
    alphas: List[float]
    coefs: List[float]  # normalized so integral_0^inf R(r)^2 r^2 dr = 1


@dataclasses.dataclass
class BasisSet:
    z: Optional[float]
    gto: bool
    by_l: Dict[int, List[BasisFunction]]  # l -> list of normalized BasisFunction

    @property
    def nl(self) -> int:
        return (max(self.by_l.keys()) + 1) if self.by_l else 0

    def nbf_list(self) -> List[int]:
        return [len(self.by_l.get(l, [])) for l in range(self.nl)]


@dataclasses.dataclass
class VectorSet:
    source: str
    name: str
    nset: Optional[int]
    by_l: Dict[int, np.ndarray]  # l -> ndarray shape (nbf, nob), basis fastest
    occs: Dict[int, List[float]] = dataclasses.field(default_factory=dict)
    evals: Dict[int, List[float]] = dataclasses.field(default_factory=dict)


# =============================================================================
# Analytic radial integrals (matching c/src/ac_basis.c)
# =============================================================================
def _sto_int(q: int, a: float) -> float:
    return math.gamma(q + 1.0) / (a ** (q + 1.0))


def _gto_int(q: int, a: float) -> float:
    return math.gamma(0.5 * (q + 1.0)) / (2.0 * (a ** (0.5 * (q + 1.0))))


def bfn_moment(fi: BasisFunction, fj: BasisFunction, p: int) -> float:
    """Exact analytic integral int_0^inf R_i(r) R_j(r) r^(2+p) dr."""
    q = fi.n + fj.n + p
    int_fn = _gto_int if fi.gto else _sto_int
    s = 0.0
    for a, ca in zip(fi.alphas, fi.coefs):
        for b, cb in zip(fj.alphas, fj.coefs):
            s += ca * cb * int_fn(q, a + b)
    return s


def normalize_bfn(f: BasisFunction) -> BasisFunction:
    norm2 = bfn_moment(f, f, 0)
    if norm2 <= 0.0:
        raise ValueError(f"Non-positive basis function norm^2 = {norm2}")
    inv = 1.0 / math.sqrt(norm2)
    return BasisFunction(
        l=f.l,
        n=f.n,
        gto=f.gto,
        alphas=list(f.alphas),
        coefs=[c * inv for c in f.coefs],
    )


def eval_bfn(f: BasisFunction, r: np.ndarray) -> np.ndarray:
    """Evaluate R(r) of a single normalized basis function on r."""
    s = np.zeros_like(r, dtype=float)
    if f.gto:
        r2 = r * r
        for a, c in zip(f.alphas, f.coefs):
            s += c * np.exp(-a * r2)
    else:
        for a, c in zip(f.alphas, f.coefs):
            s += c * np.exp(-a * r)
    power = f.n - 1
    if power > 0:
        s *= np.power(r, power)
    return s


def mo_moment(bfs: Sequence[BasisFunction], coefs: np.ndarray, p: int) -> float:
    """Exact analytic <phi| r^p |phi> for MO expanded in bfs with coefficients coefs."""
    m = len(bfs)
    s = 0.0
    for mu in range(m):
        cmu = float(coefs[mu])
        if cmu == 0.0:
            continue
        for nu in range(m):
            cnu = float(coefs[nu])
            if cnu == 0.0:
                continue
            s += cmu * cnu * bfn_moment(bfs[mu], bfs[nu], p)
    return s


def mo_overlap(bfs: Sequence[BasisFunction], c1: np.ndarray, c2: np.ndarray) -> float:
    m = len(bfs)
    s = 0.0
    for mu in range(m):
        for nu in range(m):
            s += float(c1[mu]) * float(c2[nu]) * bfn_moment(bfs[mu], bfs[nu], 0)
    return s


# =============================================================================
# Fortran unformatted sequential binary reader (4-byte little-endian markers)
# =============================================================================
def read_ftn_records(path: str):
    """Yield raw byte payloads of Fortran unformatted sequential records."""
    with open(path, "rb") as fp:
        while True:
            hdr = fp.read(4)
            if not hdr:
                return
            if len(hdr) != 4:
                raise RuntimeError(f"{path}: truncated Fortran record length prefix")
            (reclen,) = struct.unpack("<i", hdr)
            if reclen < 0:
                raise RuntimeError(f"{path}: invalid negative record length {reclen}")
            payload = fp.read(reclen)
            if len(payload) != reclen:
                raise RuntimeError(f"{path}: truncated Fortran record payload")
            ftr = fp.read(4)
            if len(ftr) != 4 or struct.unpack("<i", ftr)[0] != reclen:
                raise RuntimeError(f"{path}: Fortran record trailer mismatch")
            yield payload


class _Cursor:
    def __init__(self, buf: bytes):
        self.buf = buf
        self.pos = 0

    def left(self) -> int:
        return len(self.buf) - self.pos

    def raw(self, n: int) -> bytes:
        if self.pos + n > len(self.buf):
            raise RuntimeError("Unexpected end of Fortran record")
        out = self.buf[self.pos : self.pos + n]
        self.pos += n
        return out

    def i32(self, n: int = 1):
        vals = struct.unpack(f"<{n}i", self.raw(4 * n))
        return vals[0] if n == 1 else list(vals)

    def f64(self, n: int = 1):
        vals = struct.unpack(f"<{n}d", self.raw(8 * n))
        return vals[0] if n == 1 else list(vals)


# =============================================================================
# Basis readers: binary NFAII (fort.18) and text (.bas / .basis.txt)
# =============================================================================
def load_basis_nfaii(ao_path: str) -> BasisSet:
    """Load STO or GTO basis from ATOMCI binary NFAII (unit 18 / fort.18).
    Mirrors c/src/ac_basis.c:load_ao() byte-for-byte.
    """
    recs = read_ftn_records(ao_path)
    try:
        rec = next(recs)
    except StopIteration as exc:
        raise RuntimeError(f"{ao_path}: empty file (no NFAII header)") from exc

    c = _Cursor(rec)
    _name = c.raw(33 * 4)
    lmax, nwt, _i1a, _i1b, _loei = c.i32(5)
    if lmax < 1 or lmax > AC_BASIS_MAXL or nwt < 1 or nwt > 150:
        raise RuntimeError(f"{ao_path}: implausible LMAX={lmax}, NWT={nwt}")

    sto_len = 4 * (38 + lmax + 2 * nwt + nwt) + 8 * (2 + nwt)
    gto_len = sto_len + 4 * (lmax + 2 * nwt) + 8 * (2 * 40 * 150)
    if len(rec) not in (sto_len, gto_len):
        raise RuntimeError(
            f"{ao_path}: header length {len(rec)} is neither STO ({sto_len}) nor GTO ({gto_len})"
        )
    is_gto = len(rec) == gto_len
    issh = c.i32(lmax)
    _mpob_mob = c.i32(2 * nwt)
    z, _z0 = c.f64(2)
    npqn = c.i32(nwt)
    del_arr = c.f64(nwt)

    raw_bfs: List[BasisFunction] = []
    if not is_gto:
        order = list(range(nwt))
        for i in range(nwt):
            raw_bfs.append(
                BasisFunction(l=0, n=npqn[i], gto=False, alphas=[del_arr[i]], coefs=[1.0])
            )
    else:
        ifst = c.i32(lmax)
        inxt = c.i32(nwt)
        nterm = c.i32(nwt)
        # CE(40,150) then OE(40,150), Fortran column-major -> 150 blocks of 40 doubles
        ce = [c.f64(40) for _ in range(150)]
        oe = [c.f64(40) for _ in range(150)]
        order = []
        for l in range(lmax):
            idx = ifst[l]
            for _ in range(issh[l]):
                order.append(idx - 1)
                idx = inxt[idx - 1]
        for i in range(nwt):
            nt = nterm[i]
            if nt < 1 or nt > AC_BASIS_MAXPRIM:
                raise RuntimeError(f"{ao_path}: invalid NTERM({i + 1}) = {nt}")
            alphas = [del_arr[i] * oe[i][j] for j in range(nt)]
            # CE are coefficients of normalized primitives; scale by alpha^((2n+1)/4)
            coefs = [ce[i][j] * (alphas[j] ** ((2 * npqn[i] + 1) / 4.0)) for j in range(nt)]
            raw_bfs.append(BasisFunction(l=0, n=npqn[i], gto=True, alphas=alphas, coefs=coefs))

    if c.left() != 0:
        raise RuntimeError(f"{ao_path}: {c.left()} trailing unread bytes in header")

    by_l: Dict[int, List[BasisFunction]] = {}
    pos = 0
    for l in range(lmax):
        lst: List[BasisFunction] = []
        for _ in range(issh[l]):
            src = raw_bfs[order[pos]]
            pos += 1
            bf = BasisFunction(
                l=l, n=src.n, gto=is_gto, alphas=list(src.alphas), coefs=list(src.coefs)
            )
            lst.append(normalize_bfn(bf))
        by_l[l] = lst
    return BasisSet(z=z, gto=is_gto, by_l=by_l)


def load_basis_text(bas_path: str, z: Optional[float] = None) -> BasisSet:
    """Auto-detect and parse ATOMCI text basis file (GTO .bas or STO .basis.txt)."""
    tokens: List[str] = []
    with open(bas_path, encoding="utf-8") as fp:
        for line in fp:
            stripped = line.lstrip()
            if not stripped or stripped[0] in ("#", '"', "!"):
                continue
            tokens.extend(stripped.split())

    if not tokens:
        raise RuntimeError(f"{bas_path}: empty basis file")

    # Detect STO (<n><L> <zeta>) vs GTO (<L> <nterm> <scale> <exps...> <coefs...>)
    first = tokens[0].upper()
    is_sto = bool(re.fullmatch(r"\d+[A-Z]", first))
    by_l: Dict[int, List[BasisFunction]] = {}

    if is_sto:
        i, n = 0, len(tokens)
        while i < n:
            tok = tokens[i]
            if tok.startswith(")"):
                break
            m = re.fullmatch(r"(\d+)([A-Za-z])", tok)
            if not m:
                raise RuntimeError(f"{bas_path}: unexpected STO token '{tok}'")
            pqn = int(m.group(1))
            l = ANG_LETTERS.index(m.group(2).upper())
            zeta = float(tokens[i + 1])
            bf = normalize_bfn(BasisFunction(l=l, n=pqn, gto=False, alphas=[zeta], coefs=[1.0]))
            by_l.setdefault(l, []).append(bf)
            i += 2
        return BasisSet(z=z, gto=False, by_l=by_l)

    # GTO format
    i, n = 0, len(tokens)
    while i < n:
        tok = tokens[i]
        if tok.startswith(")"):
            break
        l = ANG_LETTERS.index(tok.upper())
        nterm = int(tokens[i + 1])
        scale = float(tokens[i + 2])
        s2 = scale * scale
        exps = [s2 * float(tokens[i + 3 + k]) for k in range(nterm)]
        raw_coefs = [float(tokens[i + 3 + nterm + k]) for k in range(nterm)]
        pqn = l + 1
        # raw_coefs multiply normalized primitive GTOs; convert to raw r^(n-1) exp(-a r^2) basis
        coefs = [c * (a ** ((2 * pqn + 1) / 4.0)) for a, c in zip(exps, raw_coefs)]
        bf = normalize_bfn(BasisFunction(l=l, n=pqn, gto=True, alphas=exps, coefs=coefs))
        by_l.setdefault(l, []).append(bf)
        i += 3 + 2 * nterm
    return BasisSet(z=z, gto=True, by_l=by_l)


# =============================================================================
# Vector readers: IVCS (fort.27 / atom.NO), NFTRC2 (fort.21), and text (.out)
# =============================================================================
def list_ivcs_sets(ivcs_path: str) -> List[Dict]:
    """List all VECTOR SET headers in an IVCS binary file (unit 27 / atom.NO)."""
    recs = read_ftn_records(ivcs_path)
    sets: List[Dict] = []
    while True:
        try:
            hdr = next(recs)
        except StopIteration:
            break
        c = _Cursor(hdr)
        name_raw = c.raw(80)
        name = name_raw.decode("ascii", errors="replace").strip()
        nset, nsym = c.i32(2)
        nbf = c.i32(20)[:nsym]
        nob = c.i32(20)[:nsym]
        sets.append({"nset": nset, "nsym": nsym, "name": name, "nbf": nbf, "nob": nob})
        for l in range(nsym):
            if nbf[l] * nob[l] > 0:
                _ = next(recs)
    return sets


def load_ivcs_set(ivcs_path: str, target_set: Optional[int], basis: BasisSet) -> VectorSet:
    """Load VECTOR SET `target_set` (or the last set if None) from an IVCS binary file."""
    recs = read_ftn_records(ivcs_path)
    loaded: Optional[VectorSet] = None
    while True:
        try:
            hdr = next(recs)
        except StopIteration:
            break
        c = _Cursor(hdr)
        name = c.raw(80).decode("ascii", errors="replace").strip()
        nset, nsym = c.i32(2)
        nbf = c.i32(20)[:nsym]
        nob = c.i32(20)[:nsym]

        by_l: Dict[int, np.ndarray] = {}
        for l in range(nsym):
            need = nbf[l] * nob[l]
            if need == 0:
                continue
            rec = next(recs)
            rc = _Cursor(rec)
            m_sym = rc.i32(1)
            if m_sym not in (l, l + 1):
                raise RuntimeError(f"{ivcs_path}: expected symmetry l={l} (or {l + 1}), got {m_sym}")
            if rc.left() != 8 * need:
                raise RuntimeError(
                    f"{ivcs_path}: set {nset} sym {m_sym} expected {8 * need} bytes, got {rc.left()}"
                )
            arr = np.frombuffer(rc.raw(8 * need), dtype="<f8").reshape((nbf[l], nob[l]), order="F").copy()
            by_l[l] = arr

        if target_set is None or nset == target_set:
            # Verify basis dimensions
            for l, arr in by_l.items():
                exp_nbf = len(basis.by_l.get(l, []))
                if arr.shape[0] != exp_nbf:
                    raise RuntimeError(
                        f"{ivcs_path}: set {nset} l={l} NBF={arr.shape[0]} != basis NBF={exp_nbf}"
                    )
            loaded = VectorSet(source=f"ivcs:set={nset}", name=name, nset=nset, by_l=by_l)
            if target_set is not None:
                return loaded

    if loaded is None:
        raise RuntimeError(f"{ivcs_path}: VECTOR SET {target_set} not found")
    return loaded


def load_wrtcp_vec(vec_path: str, basis: BasisSet) -> VectorSet:
    """Load MO coefficients from WRTCP binary file (NFTRC2 / fort.21).
    Mirrors c/src/ac_basis.c:load_vec().
    """
    recs = read_ftn_records(vec_path)
    hdr = next(recs)
    if len(hdr) != 4 * (3 + 20 + 20 + 21):
        raise RuntimeError(f"{vec_path}: header length {len(hdr)} is not WRTCP (256 bytes)")
    c = _Cursor(hdr)
    _ncod, _ltrb, nsym = c.i32(3)
    nbf = c.i32(20)[:nsym]
    nob = c.i32(20)[:nsym]
    if nsym != basis.nl:
        raise RuntimeError(f"{vec_path}: NSYM={nsym} != basis LMAX={basis.nl}")

    by_l: Dict[int, np.ndarray] = {}
    for l in range(nsym):
        exp_nbf = len(basis.by_l.get(l, []))
        if nbf[l] != exp_nbf:
            raise RuntimeError(f"{vec_path}: l={l} NBF={nbf[l]} != basis NBF={exp_nbf}")
        need = nbf[l] * nob[l]
        if need == 0:
            continue
        vals = np.empty(need, dtype=float)
        got = 0
        while got < need:
            rec = next(recs)
            rc = _Cursor(rec)
            nt = rc.i32(1)
            if nt < 1 or got + nt > need or rc.left() != 8 * nt:
                raise RuntimeError(f"{vec_path}: bad WRTCP coefficient chunk at l={l}")
            vals[got : got + nt] = np.frombuffer(rc.raw(8 * nt), dtype="<f8")
            got += nt
        by_l[l] = vals.reshape((nbf[l], nob[l]), order="F").copy()

    return VectorSet(source="wrtcp", name=os.path.basename(vec_path), nset=None, by_l=by_l)


def parse_mcmain_hf(text: str) -> VectorSet:
    """Parse HF Eigen Values and Eigen Vectors from MCMAIN section of ATOMCI text output."""
    if "END OF  MCMAIN" in text:
        mc_block = text.split("END OF  MCMAIN")[0]
    else:
        mc_block = text
    by_l: Dict[int, np.ndarray] = {}
    evals: Dict[int, List[float]] = {}
    sym_blocks = re.split(r"Symmetry\s+(\d+)\s*\n", mc_block)
    for idx in range(1, len(sym_blocks), 2):
        sym = int(sym_blocks[idx])
        l = sym - 1
        body = sym_blocks[idx + 1]
        if "Eigen Values" not in body or "Eigen Vectors" not in body:
            continue
        ev_part = body.split("Eigen Values")[1].split("Eigen Vectors")[0]
        ev_lines = [ln.strip() for ln in ev_part.splitlines() if ln.strip()]
        evals[l] = [float(x) for x in ev_lines[1].split()]

        vec_part = body.split("Eigen Vectors")[1].split("Output vectors")[0]
        v_lines = [ln.strip() for ln in vec_part.splitlines() if ln.strip()]
        n_orb = len(v_lines[0].split())
        rows = []
        for ln in v_lines[1:]:
            toks = ln.split()
            if len(toks) == n_orb:
                try:
                    rows.append([float(x) for x in toks])
                except ValueError:
                    break
            else:
                break
        if rows:
            by_l[l] = np.array(rows, dtype=float)
    if not by_l:
        raise RuntimeError("No MCMAIN HF Eigen Vectors found in text output")
    return VectorSet(source="out:hf", name="MCMAIN HF", nset=None, by_l=by_l, evals=evals)


def parse_rsmain_no(text: str, basis: BasisSet, pass_index: int = -1) -> VectorSet:
    """Parse RSMAIN SECTION 5 'OUTPUT VECTORS IN TERMS OF BF' from ATOMCI text output."""
    marker = "OUTPUT VECTORS IN TERMS OF BF"
    parts = text.split(marker)
    if len(parts) < 2:
        raise RuntimeError(f"Could not find '{marker}' in ATOMCI text output")
    blocks = parts[1:]
    block = blocks[pass_index]
    for stop in ("VECTOR SET", "STORE ", "END OF  RSMAIN", "STEP ", "SECTION "):
        if stop in block:
            block = block.split(stop)[0]

    by_l: Dict[int, np.ndarray] = {}
    occs: Dict[int, List[float]] = {}
    sym_parts = re.split(r"SYM=\s*(\d+)", block)
    for idx in range(1, len(sym_parts), 2):
        sym_num = int(sym_parts[idx])
        l = sym_num - 1
        nbf_sym = len(basis.by_l.get(l, []))
        if nbf_sym == 0:
            raise RuntimeError(f"RSMAIN lists SYM={sym_num} (l={l}), absent from basis")
        lines = sym_parts[idx + 1].splitlines()
        i = 0
        all_occs: List[float] = []
        all_cols: List[np.ndarray] = []
        while i < len(lines):
            ln = lines[i].strip()
            if not ln:
                i += 1
                continue
            toks = ln.split()
            expected_start = len(all_occs) + 1
            if all(re.fullmatch(r"\d+", t) for t in toks) and [int(t) for t in toks] == list(
                range(expected_start, expected_start + len(toks))
            ):
                ncols = len(toks)
                i += 1
                while i < len(lines) and not lines[i].strip():
                    i += 1
                occ_toks = lines[i].split()
                if len(occ_toks) != ncols:
                    raise RuntimeError(f"Expected {ncols} occupations for l={l}, got {occ_toks}")
                all_occs.extend(float(x) for x in occ_toks)
                i += 1
                mat = np.zeros((nbf_sym, ncols), dtype=float)
                for row_k in range(nbf_sym):
                    while i < len(lines) and not lines[i].strip():
                        i += 1
                    row_toks = lines[i].split()
                    if len(row_toks) != ncols + 1 or int(row_toks[0]) != row_k + 1:
                        raise RuntimeError(f"Row mismatch at l={l} row {row_k + 1}: {lines[i]}")
                    mat[row_k, :] = [float(x) for x in row_toks[1:]]
                    i += 1
                all_cols.append(mat)
            else:
                i += 1
        if all_cols:
            by_l[l] = np.hstack(all_cols)
            occs[l] = all_occs
    if not by_l:
        raise RuntimeError("No RSMAIN NO vectors parsed from text output")
    return VectorSet(source="out:no", name="RSMAIN NO", nset=None, by_l=by_l, occs=occs)


# =============================================================================
# Diagnostics, sign convention, selection parsing
# =============================================================================
def apply_sign(R: np.ndarray, r_grid: np.ndarray, mode: str) -> np.ndarray:
    if mode == "raw":
        return R
    u = r_grid * R
    if mode == "peak":
        idx = int(np.argmax(np.abs(u)))
        return -R if u[idx] < 0.0 else R
    if mode == "outer":
        # Make the outermost point where |u| > 0.05 * max(|u|) positive
        umax = float(np.max(np.abs(u)))
        if umax == 0.0:
            return R
        idxs = np.where(np.abs(u) >= 0.05 * umax)[0]
        if len(idxs) > 0 and u[idxs[-1]] < 0.0:
            return -R
        return R
    raise ValueError(f"Unknown sign convention: {mode}")


def compute_diagnostics(
    l: int,
    bfs: Sequence[BasisFunction],
    coefs: np.ndarray,
    r_grid: np.ndarray,
    R: np.ndarray,
) -> Dict:
    norm_an = mo_moment(bfs, coefs, 0)
    r_mean = mo_moment(bfs, coefs, 1)
    r2_mean = mo_moment(bfs, coefs, 2)
    rinv_mean = mo_moment(bfs, coefs, -1)
    r_m3_mean = mo_moment(bfs, coefs, -3) if l >= 1 else None

    P = (r_grid * R) ** 2
    norm_grid = float(_trapz(P, r_grid))
    idx_peak = int(np.argmax(P))
    r_peak = float(r_grid[idx_peak])
    P_peak = float(P[idx_peak])

    # Radial nodes for r > 0.01 bohr, suppressing far-tail noise (|r*R| < 1e-3)
    nodes: List[float] = []
    mask = r_grid > 0.01
    rs = r_grid[mask]
    Rs = R[mask]
    for k in range(len(rs) - 1):
        if Rs[k] == 0.0 and abs(rs[k] * Rs[k]) > 1e-3:
            nodes.append(float(rs[k]))
        elif Rs[k] * Rs[k + 1] < 0.0:
            if max(abs(rs[k] * Rs[k]), abs(rs[k + 1] * Rs[k + 1])) > 1e-3:
                t = abs(Rs[k]) / (abs(Rs[k]) + abs(Rs[k + 1]))
                nodes.append(float(rs[k] + t * (rs[k + 1] - rs[k])))

    tail_prob = {}
    for rc in (1.5, 2.0, 3.0, 4.0):
        m = r_grid >= rc
        tail_prob[f"{rc:.1f}"] = float(_trapz(P[m], r_grid[m])) if np.any(m) else 0.0

    in_out_split = None
    if nodes:
        rn = nodes[-1]
        m_in = r_grid <= rn
        m_out = r_grid >= rn
        in_out_split = {
            "node_r": rn,
            "prob_inner": float(_trapz(P[m_in], r_grid[m_in])) if np.any(m_in) else 0.0,
            "prob_outer": float(_trapz(P[m_out], r_grid[m_out])) if np.any(m_out) else 0.0,
            "r_peak_inner": float(r_grid[m_in][int(np.argmax(P[m_in]))]) if np.any(m_in) else 0.0,
            "r_peak_outer": float(r_grid[m_out][int(np.argmax(P[m_out]))]) if np.any(m_out) else 0.0,
        }

    return {
        "norm_analytic": float(norm_an),
        "norm_grid": norm_grid,
        "r_mean": float(r_mean),
        "r2_mean": float(r2_mean),
        "r_rms": float(math.sqrt(max(0.0, r2_mean))),
        "rinv_mean": float(rinv_mean),
        "r_m3_mean": float(r_m3_mean) if r_m3_mean is not None else None,
        "r_peak": r_peak,
        "P_peak": P_peak,
        "nodes": nodes,
        "in_out_split": in_out_split,
        "tail_prob": tail_prob,
    }


def parse_selection(specs: Optional[List[str]]) -> Optional[Dict[int, List[int]]]:
    """Parse '--select S:1,2 P:1-4 D:1' into {l: [0-based indices]}."""
    if not specs:
        return None
    sel: Dict[int, List[int]] = {}
    for item in specs:
        sym_str, idx_str = item.split(":", 1)
        l = ANG_LETTERS.index(sym_str.strip().upper())
        indices: List[int] = []
        for part in idx_str.split(","):
            part = part.strip()
            if "-" in part:
                a, b = part.split("-", 1)
                indices.extend(range(int(a) - 1, int(b)))
            else:
                indices.append(int(part) - 1)
        sel.setdefault(l, []).extend(indices)
    return sel


def parse_occ_override(specs: Optional[List[str]]) -> Dict[int, List[float]]:
    """Parse '--occ S:2,2 P:6' into {l: [occ_1, occ_2, ...]}."""
    out: Dict[int, List[float]] = {}
    if not specs:
        return out
    for item in specs:
        sym_str, val_str = item.split(":", 1)
        l = ANG_LETTERS.index(sym_str.strip().upper())
        out[l] = [float(x) for x in val_str.split(",") if x.strip()]
    return out


def parse_core_counts(specs: Optional[List[str]]) -> Dict[int, int]:
    """Parse '--core S:1' or '--core S:2 P:1' into {l: n_core_orbitals}."""
    out: Dict[int, int] = {}
    if not specs:
        return out
    for item in specs:
        sym_str, n_str = item.split(":", 1)
        l = ANG_LETTERS.index(sym_str.strip().upper())
        out[l] = int(n_str.strip())
    return out


# =============================================================================
# Density difference utility
# =============================================================================
def run_diff_density(file_a: str, file_b: str, out_path: str, sep: str) -> None:
    def load_table(path: str):
        headers = None
        rows = []
        with open(path, encoding="utf-8") as fp:
            for line in fp:
                s = line.strip()
                if not s or s.startswith("#"):
                    continue
                if headers is None:
                    headers = re.split(r"[\t,]+", s)
                else:
                    rows.append([float(x) for x in re.split(r"[\t,]+", s)])
        return headers, np.array(rows, dtype=float)

    ha, da = load_table(file_a)
    hb, db = load_table(file_b)
    if da.shape[0] != db.shape[0] or not np.allclose(da[:, 0], db[:, 0], atol=1e-10):
        raise RuntimeError("Density grids in A and B do not match")

    r = da[:, 0]
    common_cols = [c for c in ha[1:] if c in hb[1:]]
    out_headers = ["r_bohr"] + [f"d_{c}" for c in common_cols]
    diff_cols = []
    for col in common_cols:
        ia = ha.index(col)
        ib = hb.index(col)
        diff_cols.append(da[:, ia] - db[:, ib])
    mat = np.column_stack([r] + diff_cols)

    integral_tot = float(_trapz(diff_cols[0], r)) if diff_cols else 0.0
    with open(out_path, "w", encoding="utf-8") as fp:
        fp.write("# generator: acorb.py (--diff-density)\n")
        fp.write(f"# diff: {os.path.basename(file_a)} minus {os.path.basename(file_b)}\n")
        fp.write(f"# integral_drho_first_col: {integral_tot:.8f}\n")
        fp.write(sep.join(out_headers) + "\n")
        for row in mat:
            fp.write(sep.join([f"{row[0]:.8f}"] + [f"{v:.10e}" for v in row[1:]]) + "\n")
    print(f"Wrote density difference to {out_path} (cols={common_cols}, int d_col0 = {integral_tot:+.6f})")


# =============================================================================
# Main CLI
# =============================================================================
def build_grid(args: argparse.Namespace) -> np.ndarray:
    if args.grid == "linear":
        if args.dr is not None:
            nr = int(round((args.rmax - args.rmin) / args.dr)) + 1
            return np.linspace(args.rmin, args.rmax, nr)
        return np.linspace(args.rmin, args.rmax, args.nr)
    # log grid: r_k = rmin * exp(k * h)
    rmin = args.rmin if args.rmin > 0.0 else 1e-5
    if args.h is not None:
        n = int(math.floor(math.log(args.rmax / rmin) / args.h)) + 1
        return rmin * np.exp(np.arange(n) * args.h)
    return np.geomspace(rmin, args.rmax, args.nr)


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(
        description="ATOMCI2 standard orbital & radial density extractor (reference implementation)."
    )
    # Basis inputs
    ap.add_argument("--ao", help="ATOMCI binary NFAII file (unit 18 / fort.18; STO or GTO)")
    ap.add_argument("--bas", help="ATOMCI text basis file (GTO .bas or STO .basis.txt)")
    ap.add_argument("--z", type=float, default=None, help="Nuclear charge Z (optional metadata for --bas)")

    # Vector inputs
    ap.add_argument("--basis-only", action="store_true", help="Export basis functions (AO basis) directly")
    ap.add_argument("--ivcs", help="ATOMCI binary IVCS file (unit 27 / atom.NO)")
    ap.add_argument("--list-sets", action="store_true", help="List VECTOR SETs in --ivcs and exit")
    ap.add_argument("--set", type=int, default=None, help="Target VECTOR SET number in --ivcs (default: last)")
    ap.add_argument("--vec", help="ATOMCI binary WRTCP file (unit 21 / fort.21)")
    ap.add_argument("--out", help="ATOMCI text stdout log (standalone vectors or occ/eval attachment)")
    ap.add_argument("--out-kind", choices=["hf", "no"], default="no", help="Section to parse from --out (default: no)")
    ap.add_argument("--pass-index", type=int, default=-1, help="Which RSMAIN SECTION 5 block to read (default: -1 = last)")

    # Density difference mode
    ap.add_argument("--diff-density", nargs=2, metavar=("DENS_A", "DENS_B"), help="Compute DENS_A - DENS_B density table")

    # Grid & formatting
    ap.add_argument("--grid", choices=["linear", "log"], default="linear")
    ap.add_argument("--rmin", type=float, default=0.0)
    ap.add_argument("--rmax", type=float, default=10.0)
    ap.add_argument("--nr", type=int, default=2001)
    ap.add_argument("--dr", type=float, default=None, help="Linear grid step in bohr (overrides --nr)")
    ap.add_argument("--h", type=float, default=None, help="Log grid step in ln(r) (overrides --nr)")
    ap.add_argument("--sign", choices=["peak", "outer", "raw"], default="peak")
    ap.add_argument("--format", choices=["tsv", "csv"], default="tsv")
    ap.add_argument("--columns", default="R,rR,P", help="Comma-separated quantities per orbital: subset of R,rR,P")
    ap.add_argument("--digits", type=int, default=10, help="Significant digits after the point in the tables (default 10)")

    # Selection & occupations
    ap.add_argument("--select", nargs="+", help="Select orbitals, e.g. --select S:1,2 P:1-3 D:1")
    ap.add_argument("--l-max", type=int, default=None, help="Maximum angular momentum l to export")
    ap.add_argument("--occ-min", type=float, default=None, help="Only export orbitals with occ >= threshold")
    ap.add_argument("--occ", nargs="+", help="Explicit orbital occupations for density, e.g. --occ S:2,2 P:6")
    ap.add_argument("--core", nargs="+", help="Core orbital count per l for valence density, e.g. --core S:1")
    ap.add_argument("-o", "--output-prefix", default="acorb_out", help="Output file prefix (or output path for --diff-density)")

    args = ap.parse_args(argv)
    sep = "\t" if args.format == "tsv" else ","
    ext = args.format
    vfmt = f"{{:.{args.digits}e}}"
    rfmt = "{:.8f}" if args.grid == "linear" else vfmt

    if args.diff_density:
        out_path = args.output_prefix
        if not (out_path.endswith(".tsv") or out_path.endswith(".csv")):
            out_path = f"{out_path}.{ext}"
        run_diff_density(args.diff_density[0], args.diff_density[1], out_path, sep)
        return 0

    if args.list_sets:
        if not args.ivcs:
            ap.error("--list-sets requires --ivcs")
        sets = list_ivcs_sets(args.ivcs)
        print(f"IVCS file: {args.ivcs} ({len(sets)} vector set(s))")
        for s in sets:
            syms_str = " ".join(
                f"{ANG_LETTERS[l]}:{s['nob'][l]}/{s['nbf'][l]}" for l in range(s["nsym"])
            )
            print(f"  SET {s['nset']:3d} | {s['name']!r:40s} | {syms_str}")
        return 0

    # 1. Load basis
    if args.ao:
        basis = load_basis_nfaii(args.ao)
    elif args.bas:
        basis = load_basis_text(args.bas, z=args.z)
    else:
        ap.error("Specify --ao <fort.18> or --bas <basis_file>")

    # 2. Load or construct orbital vector set
    if args.basis_only:
        by_l = {l: np.eye(len(bfs), dtype=float) for l, bfs in basis.by_l.items()}
        vset = VectorSet(source="basis", name="Contracted AO Basis", nset=None, by_l=by_l)
    elif args.ivcs:
        vset = load_ivcs_set(args.ivcs, args.set, basis)
    elif args.vec:
        vset = load_wrtcp_vec(args.vec, basis)
    elif args.out:
        txt = open(args.out, encoding="utf-8", errors="replace").read()
        vset = parse_mcmain_hf(txt) if args.out_kind == "hf" else parse_rsmain_no(txt, basis, args.pass_index)
    else:
        ap.error("Specify one of --basis-only, --ivcs, --vec, or --out")

    # Optional: attach occupations/eigenvalues from --out onto binary vectors
    if (args.ivcs or args.vec) and args.out:
        txt = open(args.out, encoding="utf-8", errors="replace").read()
        meta_vs = parse_mcmain_hf(txt) if args.out_kind == "hf" else parse_rsmain_no(txt, basis, args.pass_index)
        for l, arr in vset.by_l.items():
            nob = arr.shape[1]
            if l in meta_vs.occs and len(meta_vs.occs[l]) == nob:
                vset.occs[l] = meta_vs.occs[l]
            if l in meta_vs.evals and len(meta_vs.evals[l]) == nob:
                vset.evals[l] = meta_vs.evals[l]

    # Explicit occupation override
    for l, occ_vals in parse_occ_override(args.occ).items():
        if l in vset.by_l:
            nob = vset.by_l[l].shape[1]
            padded = list(occ_vals) + [0.0] * max(0, nob - len(occ_vals))
            vset.occs[l] = padded[:nob]

    # 3. Build grid & pre-evaluate basis functions on grid
    r_grid = build_grid(args)
    bf_vals: Dict[int, np.ndarray] = {}
    for l, bfs in basis.by_l.items():
        mat = np.zeros((len(bfs), len(r_grid)), dtype=float)
        for mu, bf in enumerate(bfs):
            mat[mu, :] = eval_bfn(bf, r_grid)
        bf_vals[l] = mat

    # 4. Compute all densities (using ALL orbitals with occupations, regardless of --select filter)
    has_density = any(len(v) > 0 for v in vset.occs.values())
    core_counts = parse_core_counts(args.core)
    rho_tot = np.zeros_like(r_grid)
    rho_core = np.zeros_like(r_grid)
    rho_val = np.zeros_like(r_grid)
    rho_by_l: Dict[int, np.ndarray] = {}
    ne_total = 0.0

    if has_density:
        for l in sorted(vset.by_l.keys()):
            if l not in vset.occs:
                continue
            mat_c = vset.by_l[l]
            rho_l = np.zeros_like(r_grid)
            nc = core_counts.get(l, 0)
            for k, occ in enumerate(vset.occs[l]):
                if occ == 0.0:
                    continue
                R_k = mat_c[:, k] @ bf_vals[l]
                P_k = (r_grid * R_k) ** 2
                rho_l += occ * P_k
                rho_tot += occ * P_k
                if k < nc:
                    rho_core += occ * P_k
                else:
                    rho_val += occ * P_k
                ne_total += occ
            rho_by_l[l] = rho_l

    # 5. Select orbitals to export
    sel_map = parse_selection(args.select)
    cols_req = [c.strip() for c in args.columns.split(",") if c.strip()]
    for c_name in cols_req:
        if c_name not in ("R", "rR", "P"):
            ap.error(f"Invalid column '{c_name}'; choose from R, rR, P")

    out_headers = ["r_bohr"]
    out_arrays = [r_grid]
    summary_orbitals: List[Dict] = []

    for l in sorted(vset.by_l.keys()):
        if args.l_max is not None and l > args.l_max:
            continue
        if sel_map is not None and l not in sel_map:
            continue
        ang = ANG_LETTERS[l]
        bfs = basis.by_l[l]
        mat_c = vset.by_l[l]
        nob = mat_c.shape[1]
        idx_list = sel_map[l] if sel_map is not None else list(range(nob))

        for k in idx_list:
            if k < 0 or k >= nob:
                raise RuntimeError(f"Requested orbital {ang}{k + 1} out of range (1..{nob})")
            occ = vset.occs[l][k] if (l in vset.occs and k < len(vset.occs[l])) else None
            ev = vset.evals[l][k] if (l in vset.evals and k < len(vset.evals[l])) else None
            if args.occ_min is not None and (occ is None or occ < args.occ_min):
                continue

            coefs = mat_c[:, k]
            R_raw = coefs @ bf_vals[l]
            R = apply_sign(R_raw, r_grid, args.sign)
            rR = r_grid * R
            P = rR * rR

            label = f"{ang}{k + 1}"
            if "R" in cols_req:
                out_headers.append(f"R_{label}")
                out_arrays.append(R)
            if "rR" in cols_req:
                out_headers.append(f"rR_{label}")
                out_arrays.append(rR)
            if "P" in cols_req:
                out_headers.append(f"P_{label}")
                out_arrays.append(P)

            diag = compute_diagnostics(l, bfs, coefs, r_grid, R)
            entry = {
                "label": label,
                "sym": ang,
                "l": l,
                "index": k + 1,
                "source": vset.source,
                "occ": occ,
                "eval_hartree": ev,
                **diag,
            }
            if args.basis_only:
                bf = bfs[k]
                entry["n_pqn"] = bf.n
                entry["nprim"] = len(bf.alphas)
                entry["alphas"] = bf.alphas
            summary_orbitals.append(entry)

    # 6. Write orbital table
    orb_path = f"{args.output_prefix}_orbitals.{ext}"
    os.makedirs(os.path.dirname(os.path.abspath(orb_path)), exist_ok=True)
    with open(orb_path, "w", encoding="utf-8") as fp:
        fp.write("# generator: acorb.py\n")
        fp.write(
            f"# basis_type: {'GTO' if basis.gto else 'STO'}  Z: {basis.z}  "
            f"source: {vset.source} ({vset.name})\n"
        )
        fp.write(
            f"# sign_convention: {args.sign}  grid: {args.grid} "
            f"rmin={r_grid[0]:.6g} rmax={r_grid[-1]:.6g} nr={len(r_grid)}\n"
        )
        fp.write("# units: r in bohr, R in bohr^(-3/2), rR in bohr^(-1/2), P=r^2*R^2 in bohr^(-1)\n")
        fp.write(sep.join(out_headers) + "\n")
        mat_out = np.column_stack(out_arrays)
        for row in mat_out:
            fp.write(sep.join([rfmt.format(row[0])] + [vfmt.format(v) for v in row[1:]]) + "\n")

    # 7. Write density table if occupations present
    dens_path = None
    if has_density:
        dens_path = f"{args.output_prefix}_density.{ext}"
        d_headers = ["r_bohr", "rho_total"]
        d_arrays = [r_grid, rho_tot]
        if core_counts:
            d_headers.extend(["rho_core", "rho_valence"])
            d_arrays.extend([rho_core, rho_val])
        for l in sorted(rho_by_l.keys()):
            d_headers.append(f"rho_{ANG_LETTERS[l]}")
            d_arrays.append(rho_by_l[l])
        int_ne = float(_trapz(rho_tot, r_grid))
        with open(dens_path, "w", encoding="utf-8") as fp:
            fp.write("# generator: acorb.py\n")
            fp.write(f"# basis_type: {'GTO' if basis.gto else 'STO'}  Z: {basis.z}  source: {vset.source}\n")
            fp.write("# units: r in bohr, rho in bohr^(-1) (integral_0^inf rho(r) dr = N_electrons)\n")
            fp.write(f"# total_electrons_occ_sum: {ne_total:.8f}  integral_on_grid: {int_ne:.8f}\n")
            fp.write(sep.join(d_headers) + "\n")
            mat_d = np.column_stack(d_arrays)
            for row in mat_d:
                fp.write(sep.join([rfmt.format(row[0])] + [vfmt.format(v) for v in row[1:]]) + "\n")

    # 8. Write JSON summary
    sum_path = f"{args.output_prefix}_summary.json"
    summary = {
        "basis_type": "GTO" if basis.gto else "STO",
        "z": basis.z,
        "nbf_by_l": {ANG_LETTERS[l]: len(bfs) for l, bfs in sorted(basis.by_l.items())},
        "source": vset.source,
        "set_name": vset.name,
        "set_number": vset.nset,
        "sign_convention": args.sign,
        "grid": {"type": args.grid, "rmin": float(r_grid[0]), "rmax": float(r_grid[-1]), "nr": len(r_grid)},
        "total_electrons": float(ne_total) if has_density else None,
        "orbitals": summary_orbitals,
    }
    with open(sum_path, "w", encoding="utf-8") as fp:
        json.dump(summary, fp, indent=2)

    print(f"Exported {len(summary_orbitals)} orbitals -> {orb_path}")
    if dens_path:
        print(f"Exported radial density (Ne={ne_total:.6f}) -> {dens_path}")
    print(f"Exported summary diagnostics -> {sum_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
