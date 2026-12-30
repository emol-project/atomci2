# ATOMCI2

**ATOMCI2** is a configuration interaction (CI) program for many-electron
atoms. It computes atomic electronic structure in the Russell–Saunders (LS)
coupling scheme, building the CI Hamiltonian matrix from the vacuum
expectation values of tensor operators and their recoupling transformation
coefficients. Its capabilities include full use of atomic symmetry, STF
(l ≤ 9) or GTF (l ≤ 7) basis sets, SCF and MCSCF orbital optimization,
general CI or SD-CI, perturbative configuration selection, and
natural-orbital / first-order density-matrix analysis.

ATOMCI2 is based on **ATOMCI**, the non-relativistic CI program developed at
Hokkaido University by **F. Sasaki, M. Sekiya, T. Noro, K. Ohtsuki, and
Y. Osanai**. Its theoretical basis is described in F. Sasaki,
*Int. J. Quantum Chem.* **8**, 605 (1974), and in Sasaki, Sekiya, Noro,
Ohtsuki & Osanai, *"Non-Relativistic Configuration Interaction Calculations
for Many-Electron Atoms: ATOMCI"*, pp. 163–219 in *Methods and Techniques in
Computational Chemistry (METECC-94)* (ed. E. Clementi, 1993).

The original ATOMCI project continues in ATOMCI2. The first release of
ATOMCI, [emol-project/atomci](https://github.com/emol-project/atomci)
(v1.0.0), is deprecated and no longer supported; maintenance and further
development of ATOMCI are done in this repository.

To ATOMCI, ATOMCI2 adds:

- **an intermediate-coupling CI with the Breit–Pauli terms**: mass velocity,
  Darwin, one- and two-electron spin-orbit, spin-spin, orbit-orbit, and
  contact terms;
- **atomic properties**: g_J with its α² terms, hyperfine constants A and B,
  transitions E1 to M3, isotope-shift parameters, the biorthonormal
  transformation of two states on separate orbitals, and the α² hfs
  correction of S states;
- **matrix elements as expressions** (angular coefficients times symbolic
  integrals);
- **effective Hamiltonians of 3dᴺ ions**, built from the CI matrices and
  projected onto the operators of the parametric theory.

ATOMCI2 has three parts and an application package:

- **the Fortran program ATOMCI**, the same as in emol-project/atomci;
- **the C tools `acatsp` and `acfs`**, which do the Breit–Pauli CI and the
  properties above. `acatsp` runs on ATSP's numerical orbitals, `acfs` on
  the orbitals of a Fortran SCF or MCSCF run over Slater- or Gaussian-type
  functions;
- **the library hexpr-atomci**, the angular engine of the C tools, which
  gives the matrix elements as expressions;
- **the effective-Hamiltonian package `heff/`** (Python), which runs the
  Fortran ATOMCI and reads its CI matrices.

The C code reimplements ATOMCI's angular method (the two papers above) and
was checked against the Fortran, other programs and the literature; the
formulation and the checks are in the [ATOMCI2 technical note](https://doi.org/10.5281/zenodo.24223209).

ATOMCI2 can also be used through an AI coding agent: see
[Use ATOMCI2 with an AI agent](#use-atomci2-with-an-ai-agent).

## Status

ATOMCI builds and runs with gfortran 9 or later and the system BLAS/LAPACK.
The C parts need a C11 compiler with OpenMP and LAPACK, and `heff/` needs
Python 3.9 or later with numpy, scipy and sympy
([`heff/requirements.txt`](heff/requirements.txt)). See
[`INSTALL.md`](INSTALL.md) for details.

## License / attribution

Copyright © Fukashi Sasaki, Masahiro Sekiya, Takeshi Noro, Kazumasa Ohtsuki,
You Osanai, Nobuaki Miura, and Hiroaki Honda, 1990–2003, 2026.

The C port and the spin-dependent extensions were implemented by H. Honda,
with review and supervision by N. Miura.

Permission is granted to use, copy, modify, and redistribute this program and
its documentation, in source or binary form, for **non-commercial research and
educational purposes.** It may not be sold, licensed for a fee, included in a
commercial product, or otherwise commercially exploited, in whole or in part.

The methods and algorithms are free to study and to implement independently:
an independent implementation may use any license, including a commercial one,
and may resemble ATOMCI in structure, as long as it does not copy, translate, or
adapt ATOMCI's code. See Section 3(g) of [`LEGENDS.txt`](LEGENDS.txt).

Any publication based upon results obtained from this material must include the
attribution:

> This work is based, in part, on results from the ATOMCI package.

and cite the two papers listed above. Results of the C tools should also
cite the ATOMCI2 technical note. See [`LEGENDS.txt`](LEGENDS.txt) for the
full terms, including the system BLAS/LAPACK note; please read it, and use ATOMCI only if you agree to
them.

## Quick start

```sh
make
make install prefix=$HOME/atomci-local   # default prefix: ./local
export ATOMCI_HOME=$HOME/atomci-local    # `make install` prints this line

samples/native/run_native.sh             # runs nine examples, prints OK or FAIL
samples/inp/run_inp.sh                   # the same nine from the .inp form
```

[`docs/TUTORIAL.md`](docs/TUTORIAL.md) goes through this step by step and
shows how to run a calculation by hand and check the answer.

The C parts:

```sh
make -C hexpr-atomci && make -C c
bash c/examples/run_examples.sh          # each example: ok or FAIL
```

The examples generate the CFP table in C and need no Fortran file, except
`f2p_acfs` and `tm_acfs`, which first run the Fortran ATOMCI and need
`ATOMCI_HOME` (`make install` above). The input of the C tools is in
[`docs/C_SPIN_MANUAL.md`](docs/C_SPIN_MANUAL.md).

## Use ATOMCI2 with an AI agent

ATOMCI2 comes with an **agent skill** (`skills/atomci2-term-id/`) and command-line tools
(`cahf`, `atomci_id`, `bse2atomci`) so that a coding agent running on your own Mac or Linux machine can
build ATOMCI2, run the calculations, and assign your measured levels of 3d-element ions (charge 1+ to 3+)
to configurations and LS terms. Every assignment comes with a confidence (*certain*, *probable*,
*uncertain*), the alternative when it is not certain, and the measurement that would decide it. The agent
asks you before long calculations and before choices that are yours to make, and keeps a record of each
calculation (`run.json`) so it can be reproduced.

The tests below were run with Claude Code (Claude Opus 5.5 in the four tests where the agent did
everything itself); the programs ran on Intel macOS 14 and Debian 13. Apple Silicon has not been tested. The skill is plain
Markdown, and `AGENTS.md` at the top of the repository points to it, so other coding agents that read
`AGENTS.md` (Codex, for example) can probably use it as well; this has not been tested.

### What you can rely on, and what you cannot

**Reliable.** Which configuration and LS term a level belongs to when its J pattern and fine structure
are distinctive. In five tests against NIST (356 levels of Ti II, Ti III, V II, V III, Mn IV), every one
of the 157 levels the agent marked *certain* was right, and 111 of 119 marked *probable*. Read this with
two cautions. The agent was not given the labels and had no web access, but the NIST labels are public
and the underlying model may have met them in training: see the control below. And 157 of 157 limits
the error rate of *certain* to about 2 %, not to zero.

**How much of this is the calculation?** In a sixth test (Cr III, ATOMCI2 1.2.0; 166 levels with a NIST
term) the same levels were also given, three times, to the same model without any calculation: it was
to use what it remembered and what it knew of atomic structure.

| agree with NIST | all | 3d⁴, 3d³4s | 3d³4p | *certain* | *probable* | *uncertain* |
|---|---|---|---|---|---|---|
| with ATOMCI2 | 157 / 166 | 71 / 71 | 86 / 95 | 65 / 65 | 58 / 58 | 34 / 43 |
| no calculation, run 1 | 141 / 166 | 71 / 71 | 70 / 95 | 5 / 5 | 68 / 68 | 68 / 93 |
| no calculation, run 2 | 146 / 166 | 71 / 71 | 75 / 95 | 8 / 8 | 64 / 68 | 74 / 90 |
| no calculation, run 3 | 139 / 166 | 71 / 71 | 68 / 95 | 6 / 6 | 58 / 62 | 75 / 98 |

So the model alone reaches about 85 % on this well-studied ion, and for 3d⁴ and 3d³4s the agreement
with NIST says nothing about the calculation. What the calculation added is in 3d³4p: 11 to 18 more
levels right, and no level wrong that a run without it had right. It also gave more labels that can be
trusted: all 123 levels marked *certain* or *probable* were right, against 73, 72 and 64 right of 73, 76
and 68. This is one ion. No control was made for the five earlier tests, so an unknown part of their
agreement is memory or general knowledge, and a spectrum that has never been published has not been
tested.

**Not decidable from the calculation alone — the agent says so:**
- **Strongly mixed levels.** When two or three LS terms of the same J lie within a few hundred cm⁻¹,
  each level is a mixture and its single label is a convention; the calculation does not reproduce the
  published label reliably, even with spin–orbit included. A measured g factor decides most of them;
  the agent gives the computed g of each candidate.
- **The configuration of terms of the same LS in overlapping configurations.** In singly charged ions,
  where 3dᴺ and 3dᴺ⁻¹4s lie at the same energies (V II), the computed positions are not accurate enough
  (errors ~10³ cm⁻¹) to say which of two close terms belongs to which configuration.
- **Positions.** Within a configuration the computed terms are good to about 10³ cm⁻¹ after one shift;
  configurations relative to each other are worse. Assignments are made from patterns, never from
  positions alone.

In the first five tests, 36 of the 356 assignments disagreed with NIST, all in the first two cases above; the agent
had marked 28 of them *uncertain* and 8 *probable*, and gave the NIST label as the alternative for 32.
In the sixth, all 9 were *uncertain* 3d³4p levels with the NIST term among the alternatives.
The skill was revised after each of the five tests, so their numbers are those of the tests as they were
run. The sixth used the rules of 1.2.0, which are still the present ones; the matching scripts added in
1.2.1 were made after it and have not been used by a fresh agent in a test. The rules were also applied
to Cr III by an agent that had access to the developers' notes (161 of 166 agree); that run is reported
separately and not counted. What the agents got wrong and what they asked is recorded in
`skills/atomci2-term-id/benchmarks/`.

**Outside the tested range** — neutral atoms, Rydberg series, 4d/5d/4f elements, precise positions,
hyperfine structure — the skill tells the agent to say so and not to report anything as certain.
E1 lines are computed at the simplest level: in V III and Ti III, 54 of 61 transition probabilities
were within a factor 2 of the measured ones (themselves of NIST accuracy class D, ±50 %).

The first five tests together:

| agent's confidence | levels | agree with NIST |
|---|---|---|
| certain | 157 | 157 |
| probable | 119 | 111 |
| uncertain | 80 | 52 |

<details><summary>Per test</summary>

| test | levels | agree | certain | probable | uncertain |
|---|---|---|---|---|---|
| Ti II, computed outputs given to the agent | 37 | 35 | 11 / 11 | 22 / 22 | 2 / 4 |
| V III, computed outputs given to the agent | 77 | 75 | 51 / 51 | 22 / 22 | 2 / 4 |
| Ti III, agent installs and computes everything (macOS) | 26 | 22 | 21 / 21 | 1 / 3 | 0 / 2 |
| Mn IV, agent installs and computes everything (Debian) | 89 | 87 | 47 / 47 | 25 / 25 | 15 / 17 |
| V II, agent installs and computes everything (Debian) | 127 | 101 | 27 / 27 | 41 / 47 | 33 / 53 |
| Cr III, agent installs and computes everything (Debian); not in the sums above | 166 | 157 | 65 / 65 | 58 / 58 | 34 / 43 |

</details>

To start: [`skills/README.md`](skills/README.md) (how to make the skill visible to your agent) and
[`AGENTS.md`](AGENTS.md).

## Effective Hamiltonians of 3dᴺ ions (heff/)

[`heff/`](heff/README.md) holds Python code that builds the spin-free
effective Hamiltonian H_eff of d³ and d⁶ ions from ATOMCI CI matrices,
projects it onto the operators of the parametric theory, and compares the
results with fits of the NIST levels. It runs the Fortran ATOMCI of this
repository and does not modify it. Three small examples run from scratch
with the repository alone:

```sh
make heff-test                           # its tests (~15 s, no external data)
make heff-examples                       # three examples from scratch (after make install; ~8 min)
```

The H_eff data of the production spaces will be published separately;
with them, `make heff-tables` rebuilds the result tables without ATOMCI
(see [`heff/README.md`](heff/README.md)).

## Two input forms

ATOMCI accepts a calculation in either of two forms:

1. **NAMELIST deck** — the program's own input: an `OPEN` header, one
   NAMELIST group per step (`&CNTL`, `&AI`, `&MC`, `&WF`, `&TR`, `&PT`,
   `&EX`, `&CI`, `&RS`) and card data (basis, CSF list, orbitals). For an
   SD-CI the CSF list is written by `atgen` from a short `.atg` input.
   Every calculation ATOMCI can do can be written this way.
2. **`.inp` file** — a short, indented description (atom, basis file,
   core/active/correlating orbitals, references, steps to run) from which
   `atinpgen` writes the deck **and** its CSF list, checking the input
   first. It covers SCF/MCSCF and single- or multi-reference SD-CI, with
   or without perturbative selection, in Gaussian or Slater basis sets,
   over any number of passes (e.g. a second CI on natural orbitals).
   Anything else can still be written in an `.inp` as raw NAMELIST
   blocks.

Every example is shipped in both forms (`samples/native/` and `samples/inp/`,
each a closed set of inputs), with the same answers.

## Known boundaries

- **Four samples make up the regression suite** (`boron`, `boron_nsdim700`,
  `f`, `fpt`; see [INSTALL.md → "Verifying the build"](INSTALL.md#verifying-the-build)).
  `boron_nsdim700` has no historical reference: it exercises a code path
  (direct, non-Davidson diagonalization) the others do not reach, and its
  answer comes from this distribution's own run (gfortran 14).
- **52 Fortran `READ`/`WRITE` statements carry an `ERR=` handler with no
  matching `END=`**, across `src/*.f`. In Fortran, `ERR=` alone does not
  catch end-of-file, so any of these that reach end-of-file stop with a
  runtime error. One is known to do so (`RDCP`, reached via `&GET NIND=0`);
  the others have not been examined.
- **`&TR ITRNS≠2` is not usable.** It selects a one-electron transformation
  path (`TRNONA`/`TRNONE`) that reads a file nothing in the program writes;
  it stops with an end-of-file error in `TRMAIN`.

The C tools:

- **Shells with l > 3 hold at most two electrons.** The C tools use the
  same CFP table as the Fortran
  ([INPUT_MANUAL.md §18](docs/INPUT_MANUAL.md#18-limits-and-pitfalls)).
- **They do not optimize orbitals.** The orbitals are read from ATSP's
  MCHF (`acatsp`) or from a Fortran MCSCF (`acfs`).
- **Relativistic effects are those of the Breit–Pauli Hamiltonian**, to
  order α².

## Documentation

| Document | Contents |
|----------|----------|
| [Program description and input guide](https://doi.org/10.5281/zenodo.24045980) | **Guide of the Fortran ATOMCI** (PDF, on Zenodo): the structure of the program, its input and output, and the test calculations |
| [docs/TUTORIAL.md](docs/TUTORIAL.md) | **Tutorial**: clone, build, install, run the examples in both input forms, check the answers |
| [docs/INPUT_MANUAL.md](docs/INPUT_MANUAL.md) | **Input manual**: the deck, every NAMELIST group a calculation needs, basis and CSF-list formats, `atgen` and `atinpgen` input, output, restarts, limits, worked examples |
| [INSTALL.md](INSTALL.md) | Requirements, build, installation, verifying the build, platform notes |
| [samples/README.md](samples/README.md) | The examples |
| [docs/ATINPUTS_PY.md](docs/ATINPUTS_PY.md) | The `scripts/atinputs` generator (`atinpgen`) in full: `.inp` format, keys, checks, raw blocks and payloads, several passes |
| [docs/FPL_LANGUAGE_SPEC.md](docs/FPL_LANGUAGE_SPEC.md) | Quick reference for FPL, the in-tree Fortran preprocessor language |
| [ATOMCI2 technical note](https://doi.org/10.5281/zenodo.24223209) | **Technical note** (PDF, on Zenodo): the formulation of the C tools (angular algebra, Breit–Pauli terms, properties) and their validation, and the effective Hamiltonians of `heff/` |
| [docs/C_SPIN_MANUAL.md](docs/C_SPIN_MANUAL.md) | **Input manual of the C tools** `acatsp` and `acfs`: options, input files, reading the output, the examples |
| [docs/ORBITAL_EXPORT.md](docs/ORBITAL_EXPORT.md) | `acorb`: the radial functions of the basis, the orbitals and the natural orbitals, and the radial density, as tables for plotting programs |
| [docs/PAIR_DENSITY.md](docs/PAIR_DENSITY.md) | `ac2rdm`, `acpair`: the two-particle density of a CI state, the angle between two electrons and the correlation hole, as tables for plotting programs |
| [docs/C_PERFORMANCE.md](docs/C_PERFORMANCE.md) | Long CSF lists with the C tools: times and memory measured, the settings that matter, what is not done yet |
| [CHANGELOG.md](CHANGELOG.md) | The changes of each release |
| [c/README.md](c/README.md) | The C modules and tools |
| [c/examples/README.md](c/examples/README.md) | The examples of the C tools |
| [c/tests/README.md](c/tests/README.md) | The checks and the comparisons with other programs and the literature |
| [hexpr-atomci/README.md](hexpr-atomci/README.md) | The library hexpr-atomci: build, API, example |
| [heff/README.md](heff/README.md) | The effective-Hamiltonian package: requirements, examples, scripts, tests |
| [scripts/cahf/README.md](scripts/cahf/README.md) | The tools `cahf`, `atomci_id` and `bse2atomci`: orbitals, CSF lists and runs for the identification of levels |
| [skills/README.md](skills/README.md) | The agent skill: what it does and how to make it visible to a coding agent |
| [AGENTS.md](AGENTS.md) | Where a coding agent starts in this repository |

The original 1994 program manual (installation, NAMELIST reference, file
formats) is kept under `docs/` as the `*.002` / `*.doc` / `atomci.tex` files.
