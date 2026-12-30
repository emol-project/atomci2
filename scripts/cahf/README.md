# cahf — average-of-configuration HF orbitals for ATOMCI

ATOMCI's MCSCF optimizes the orbitals of one (L, S) at a time. For a CI of the
terms of a configuration (or of several configurations at once) that should
favour no term, `cahf` gives the orbitals of the **average-of-configuration**
Hartree–Fock energy, in the same contracted GTO basis, as `&BASVC`
coefficients for ATOMCI.

- Any configurations and weights: open shells of any l, several open shells,
  shells of one l with different occupations (e.g. 1s² 2s² 3s² closed with 4s¹),
  and averages over configurations with different numbers of electrons.
- The weighted average is one functional,
  E = Σ_a ⟨q_a⟩ h_aa + Σ_a ⟨q_a(q_a−1)/2⟩ I_aa + Σ_{a<b} ⟨q_a q_b⟩ I_ab,
  minimized over orthonormal orbitals (rotations, exact gradient, L-BFGS).
- Virtual orbitals per l, chosen with `--virtual` (defaults below). With the
  defaults, `[Ar] 3d^N` gives the orbitals used for the 3dᴺ effective Hamiltonians in `heff/`
  (`heff/scripts/orbitals/phase14a_orb.py`, `phase15f.py`).
- Python 3 with numpy and scipy only. Radial integrals on a logarithmic grid
  (as `heff/atomci_heff`); a Cr ion in Sapporo-QZP takes 10–30 s.

## Use

```sh
cahf --basis cr.bas --z 24 --config "[Ar] 3d3" --out cr3            # Cr3+ 3d3
cahf --basis cr.bas --z 24 --config "[Ar] 3d4" --config "[Ar] 3d3 4s1" --out cr2
cahf ... --deck be.deck --out cr3     # also: be.deck with these orbitals -> cr3.deck
```

(`cahf` is installed by `make install` into `$ATOMCI_HOME/bin`; from the source
tree run `python3 scripts/cahf/cahf.py`.)

Outputs: `PREFIX.json` (average energy, orbital energies, ⟨r⟩, the virtual
operators, the recipe), `PREFIX.basvc` (the `&BASVC` coefficients: for each l,
the occupied orbitals in n order, then the virtuals in energy order, each block
closed by `)`; fixed-point numbers, because ATOMCI's reader takes no
exponents), `PREFIX.npz` (the same matrices).

`--deck DECK`: DECK is an ATOMCI deck whose CI takes its orbitals from the
orbital file (`&TR ITVCI=1` and `&GET`), as `atinpgen` writes it with
NOB = NBF. `PREFIX.deck` is the same deck with `&TR ITVCI=0`, the orbitals in
`&BASVC`, `&GET` removed and `STATUS=OLD` dropped from the orbital file's
`OPEN`. The column order of `cahf` is that of an ATOMCI orbital file, so the
deck's `MPOB` stays valid. Switch off the MCSCF step (`&CNTL NRNFG(2)=0`).

Configurations: `"[Ar] 3d2 4s1"`, `"1s2 2s2 2p1"`; cores `[He] [Ne] [Ar] [Kr]
[Xe]`. The occupied shells of each l must be consecutive from n = l+1.
Weights (`--weight`, one per `--config`) default to equal.

## Virtual orbitals (`--virtual l=spec`)

| spec | operator (in the complement of the occupied orbitals of l) | default for |
|---|---|---|
| `h` | bare-nucleus h | l with no occupied shell |
| `vn` | h + Σ_b ⟨q_b⟩ G_b: the field of all the electrons | l whose shells are all closed |
| `open:S` | h + Σ_{b≠S} (⟨q_S q_b⟩/⟨q_S⟩) G_b + g_S [(2J⁰_S − K⁰_S) − (2l+1)/(4l+1) Σ_k w(lkl)(2J^k_S − K^k_S)], g_S = ⟨q_S(q_S−1)⟩/⟨q_S⟩: the closed shells and the other g_S electrons of S | l with an open shell S (the outermost) |
| `fock:S` | the generalized Fock operator of S, F_S/⟨q_S⟩ | — |

G_b = J⁰_b − ½ Σ_k w(l k l_b) K^k_b, w(l k l′) = (l k l′; 0 0 0)².

## Checks (`pytest scripts/cahf`)

| check | result |
|---|---|
| Cr³⁺ [Ar]3d³, Sapporo-QZP-2012-diffuse: the paper's orbitals (`heff/examples/cr3_mrci/.../vq_orb_cr15n3/be.NO`), all l incl. virtuals | max coefficient deviation 1e-6 (the paper's set converged to 1e-10 Eh) |
| B 2s²2p ²P, Cr⁵⁺ [Ar]3d ²D, Cr⁵⁺ [Ar]4s ²S (average = term): ATOMCI MCSCF of one CSF | equal to 6e-10 Eh |
| Cr³⁺ 3d³; Cr²⁺ 3d³4s; Cr²⁺ ½(3d⁴ + 3d³4s): orbitals → ATOMCI (`--deck`) → `acfs ... noso ls`, the (2S+1)(2L+1)-weighted average of the LS terms | equal to E_average to 6e-10 Eh |

The 6e-10 Eh is the difference between the grid quadrature of `cahf` and
ATOMCI's analytic integrals (always the same sign). The ATOMCI tests need
`ATOMCI_HOME` and `c/build/acfs` and are skipped without them.

## Limits

- Contracted GTO bases in ATOMCI's native format only (no STF).
- Non-relativistic one-electron operator. A CI with DK3 (`&AI NTYPE`) on these
  orbitals is what the paper did; the orbitals are then not the HF of that H.
- Open f shells are allowed by the formulas but were not tested.

## atomci_id

`atomci_id.py` (installed as `$ATOMCI_HOME/bin/atomci_id`) runs the standard level-0 / level-1
calculations of the skill `skills/atomci2-term-id` from cahf orbitals: `tape` (ATOMCI deck, integrals,
`nfte_dump`), `configs` (configuration lists), `run` (`acfs`; `level0.txt`, `level1.txt`; with `--e1` also the
level-0 E1 lines `lines0.txt`). `doctor` checks
the installation (`--run`: a small Sc III calculation against stored results). It needs `ATOMCI_HOME` and
the C tools (`ACFS`, default `c/build` of the checkout).

For programs and agents: `level0.json`, `level1.json` (schema 1) hold the results, `configs.json` the CSF
counts and a rough time estimate, `run.json` a record of every step (versions, input SHA-256, options,
host, wall time). Errors are one line plus a `hint:` line, exit code 2 (input), 3 (environment), 4 (a
program failed). If level 1 does not return every term or level of the reference configurations, `run`
prints a note and sets `missing` in `level1.json`. See `atomci_id.py --help` and the module docstring; tested on Ti II and V III (skill
benchmarks).

## bse2atomci

`bse2atomci.py` (installed as `$ATOMCI_HOME/bin/bse2atomci`) converts a basis set in GAMESS-US format, as
the Basis Set Exchange gives it, to ATOMCI's native GTO format (`heff/basis/*.bas`). Exponents and
coefficients are copied unchanged; L (SP) shells are split. `test_bse2atomci.py` checks that the BSE file
of Cr Sapporo-QZP-2012-diffuse gives `heff/basis/cr.bas` exactly.
