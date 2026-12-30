# Changes

## 1.2.2

The test of the agent skill on Cr III and a control without calculation. The
programs (Fortran ATOMCI, C tools, `scripts/cahf`, `heff/`), the skill's scripts
and its rules are as in 1.2.1.

### New

- README.md and `skills/atomci2-term-id/benchmarks/results.md`: a fresh agent
  with ATOMCI2 1.2.0 agrees with NIST for 157 of 166 levels of Cr III (certain
  65 of 65, probable 58 of 58). The same model without any calculation agrees
  for 141, 146 and 139 in three runs, so part of the agreement in all tests of
  the skill is memory or general knowledge; README.md now says how much. A
  second run on Cr III, by an agent that knew the project, is reported
  separately.

### Changed and corrected

- `benchmarks/matching_cr3/README.md`, `references/matching.md`: the expected
  identification has now been compared with the NIST labels. The file itself is
  unchanged.
- `cahf.py`, `atomci_id.py` and `bse2atomci.py` in `scripts/cahf` are executable
  again (1.2.0 and 1.2.1 had them without the execute bit; the copies made by
  `make install` were not affected).
- `.gitattributes`: GitHub counts `.fpl` as Fortran and leaves out the basis
  files `.bas`.

## 1.2.1

The agent skill gets the step from computed to measured levels. The programs
(Fortran ATOMCI, C tools, `scripts/cahf`, `heff/`) are as in 1.2.0.

### New

- `skills/atomci2-term-id/scripts/`: `match_levels.py` (one shift per
  configuration, optimal assignment per parity and J, from `level1.json` with
  or without `--fine`), `check_assign.py` (offset consistency within each
  term, interval rule, proposed swaps of same-J pairs, comparison with a
  second orbital set, a draft with proposed confidences), `make_answer.py`
  (answer file with checks and counts) and `make_table.py` (per-level table
  for the report). They read only the JSON outputs of `atomci_id run`.
- `skills/atomci2-term-id/references/matching.md`: the procedure for these
  scripts, from the choice of anchors to the report; SKILL.md points to it.
- `skills/atomci2-term-id/benchmarks/matching_cr3/`: Cr III (168 levels), the
  stored level-0/level-1 outputs of two orbital sets, the anchors and the
  expected identification; `check.py` runs the scripts on them in seconds, or
  on your own run of the same calculation.

### Changed

- `references/install.md`: build without `make -j`.

## 1.2.0

An agent skill for the identification of levels, tables of orbitals and pair
densities, less memory for `acfs ... ls`, and the C tools on macOS.

### New

- **Agent skill** `skills/atomci2-term-id`, with `AGENTS.md`: a coding agent on
  the user's machine builds ATOMCI2, runs the calculations and assigns
  measured levels of 3d-element ions to configurations and LS terms. Its
  tools are in `scripts/cahf`: `cahf` (average-of-configuration orbitals),
  `atomci_id` (tape, configuration lists, runs) and `bse2atomci` (basis
  sets). What was tested, and what not, is in README.md.
- `acorb` (C, `c/build/acorb`) and `scripts/acorb/acorb.py`: the radial
  functions R(r), rR(r) and r²R²(r) of the basis functions, of the orbitals of
  TR and of any vector set of the vector file (HF, MCSCF, natural orbitals),
  with the radial density, as tables for plotting programs, and their norms,
  moments and nodes in JSON. `acorb.py` also takes the occupation numbers from
  the printed output and subtracts two densities. `docs/ORBITAL_EXPORT.md`;
  check `make -C c check-acorb`.
- `ac2rdm` and `acpair` (C): the spin-summed two-particle density of a CI
  state from `fort.15` and `fort.16`, and from it the distribution of the angle
  between two electrons, the correlation hole around an electron at a given
  radius and the radial pair density, with differences from a second density
  (Hartree-Fock). `docs/PAIR_DENSITY.md`; check `make -C c check-pair`.
- `acfs ... ls` with `AC_LSJ_DISK=<directory>`: the rows of the Hamiltonian
  matrix are kept in a file, together by total (S, L); each (S, L) block reads
  its own rows. The levels and the files are the same (manual, 4.8).

### Changed and corrected

- `acfs ... ls`: the Hamiltonian matrix of the first pass is freed before the
  second pass (`proj`, `dumpmat`), which never used it. The highest memory of
  `ls` + `proj` is now the larger of the two passes, not their sum.
- The C tools build on macOS (Apple clang without OpenMP, or Homebrew gcc).
- `c/examples/run_examples.sh` no longer needs `bc`, which a minimal Linux
  installation does not have.
- Fortran, `FACTOR` (`src/wt9x.fpl`): the test that a shell before the first
  operator is in the same state in bra and ket compared the bra with itself.
  No result of ATOMCI changes: `SMAT` never asks for such an element. Only a
  program that calls `SHMS` directly could get a nonzero value where 0 is
  right. New check: `make check-l2-spectator`.

## 1.1.2

`acfs` and `acterms` check the configuration list. Nothing else is changed;
standard output and the results of lists that pass are as in 1.1.1.

### Corrected

- **A configuration list with different numbers of electrons was accepted
  without a message.** A closed shell of the tape that a line does not list is
  added full (manual, section 3). So a configuration that empties a closed
  shell must list it as `position*0`; a line that left it out had two (or
  4l+2) electrons too many and did not interact with the rest, and the CI ran
  as if the line were not there. The case reported: N ⁴S, SD-CI with 1s
  correlated, 112 configurations of which 20 have 1s empty; with 1s left out
  of those lines the energy was 4.8 × 10⁻³ hartree too high and A(¹⁴N) −11.11
  instead of −12.47 MHz.
  Every line must now have the same number of electrons; the tools stop at
  the first line that does not, with its number and the two counts. They
  also stop at a position outside the orbital list of the tape (it was
  ignored), at more electrons than the shell holds, and at a position listed
  twice (the last one counted).
  A calculation of 1.1.1 or earlier whose list excites electrons out of a
  closed shell of the tape should be looked at: if a line with that shell
  empty does not list it, the result is that of the list without the line.
  With the new version such a list stops.

### New

- `acfs` prints on standard error how it read the list, in two lines: the
  number of electrons, and for each closed shell of the tape the number of
  lines it was added to. If all lines agree but not with `ITNEL` of the tape,
  it runs and adds a line `acfs: note:` (another ion on the same orbitals, or
  a single line that left out a closed shell).
- The manual, section 3: how to write an excitation out of a closed shell of
  the tape, with an example.

## 1.1.1

One correction, in the input generator `atinputs` (`atinpgen`). The Fortran
ATOMCI, the C tools and `heff/` are as in 1.1.0.

### Corrected

- **The CSF list of `atinputs` left out virtual orbitals** when one symmetry
  had more than 20 of them. The Fortran `atgen` then writes the orbital labels
  of an excitation on two lines; the Python generator wrote only the first,
  with the labels above 30. ATOMCI read the list without an error and ran a
  CI without the other virtual orbitals of that symmetry, so its energy was
  too high. The case found: Lu, all electrons, CISD; a 21st virtual s orbital
  raised the energy by 3.7 × 10⁻³ hartree.
  1.0.0 and 1.1.0 have the fault: a calculation whose CSF list was made with
  `atinputs` and has 21 or more virtual orbitals in one symmetry should be
  repeated. Lists with at most 20 virtual orbitals in every symmetry are not
  affected, nor are lists made with the Fortran `atgen`, nor the C tools
  (`acatsp`, `acfs`).
  The generator now writes both lines, and splits the record of two such
  symmetries as `atgen` does. Four new cases of
  `scripts/atinputs/tests/test_differential_sweep.py` compare with `atgen`
  byte for byte. More than 40 virtual orbitals in one symmetry are beyond
  `atgen` itself; both generators stop there.

## 1.1.0

The Fortran ATOMCI and `heff/` are as in 1.0.0. All changes are in the C
tools (`c/`) and their angular engine (`hexpr-atomci/`): long CSF lists, files
for other programs, and one correction.

### Corrected

- **Davidson could miss a level** in a J block that the Hamiltonian does not
  couple into one piece: a block without spin-dependent terms (`noso`), where
  the total (S, L) are separate, and a list with both parities. The iteration
  starts from as many vectors as levels are wanted and never leaves what the
  Hamiltonian couples to them. The case found: Fe²⁺ 3d⁶, 12436 CSFs, `noso`,
  12 levels per J; the twelfth level of J = 4 came out 6.6 × 10⁻³ hartree too
  high (a ³F level in place of the ¹G below it). 1.0.0 solves J blocks of
  dimension ≥ 500 by the same iteration, so its results for such blocks
  should be repeated. Blocks with a spin-orbit term and one parity are not
  affected by this cause.
  Now the parts that the Hamiltonian does not couple are found from the
  elements of the block, each is solved alone, and the lowest levels of all
  are returned. In addition every Davidson solution is checked against a
  small matrix that proves a miss if its n-th eigenvalue lies below the n-th
  level returned ([manual, 4.9](docs/C_SPIN_MANUAL.md)).

### Long CSF lists

- From 10000 CSFs the reduced matrices and the J blocks are kept sparse.
  Lists of 10⁵ CSFs run on a desktop computer; the times and the memory
  measured are in [docs/C_PERFORMANCE.md](docs/C_PERFORMANCE.md).
- The Coulomb Hamiltonian, H_SO2, H_SS, H_OO and the two-electron parts of
  g_J are computed for all the CSF pairs of two configurations together. The
  angular engine evaluates all the terms of an expression in one descent and
  keeps the shell factors.
- Davidson: a larger subspace with a thick restart, the mean diagonal taken
  out of H, the residual tolerance as an option (`tol=`).
- The g factors of all the J blocks are computed in one pass after the last
  block; the radial integrals of acfs are kept.
- `AC_LSJ_DISK=<directory>` keeps the reduced matrices of the spin-orbit and
  spin-spin terms in a file mapped into memory.
- `acatsp`: only the occupied orbitals are slots of a CSF (`allslots` gives
  the earlier behaviour; the results are the same to rounding). `lagfock`
  diagonalizes the orbitals of `lag=` on a screened operator, which shortens
  the Davidson iteration on long lists.
- `acfs` takes any number of configurations.

### Files for other programs (acfs)

- `info`, `dump=PREFIX`: the CSF list, the eigenvectors, energies and
  residuals of every block as NumPy files, and `meta.json` with the options,
  the conventions and the SHA-256 of the CSF list.
- `ls`: the LS levels of the Coulomb Hamiltonian, one block per (2S+1, L);
  `nlevSL=`, `nlevJ=`.
- `proj`: every other term (H_OO, mass velocity + Darwin, contact, H_SO1,
  H_SO2, H_SS) between the LS levels, each in files of its own, computed in
  a second pass that stores no matrix. `dumpmat`: every term as a sparse
  matrix (short lists).
- `nog`: the J levels without the Zeeman factors.

### Other

- `AC_TIME` reports the phases in more detail, with memory.
- New environment variables: `AC_LSJ_DISK`, `AC_FC_LIMIT_MB`, `AC_G2_PASS`,
  `AC_G_BY_LEVEL`, `AC_BP_BLOCK`, `AC_BP_PAIRWISE`, `AC_DAV_NOCHECK`
  ([manual, 4.8](docs/C_SPIN_MANUAL.md)). None changes a result.
- New checks: `c/tests/s2m4/dump.sh`, `c/tests/s2m4/terms.sh`,
  `c/tests/s2m11/lagfock.sh`.

### Documents

- The [technical note](https://doi.org/10.5281/zenodo.24223209) is revised
  with this release (version 1.1 of the note): the Davidson solver, the
  times of long lists, the options added here and the files for other
  programs. The formulation is unchanged. Version 1.0 of the note describes
  1.0.0.

### Compatibility

- The levels and properties of the examples are those of 1.0.0 to rounding.
- With `proj` or `dumpmat` the mass velocity + Darwin and the contact terms
  are computed as matrices of their own; the J levels then agree with a run
  without these options to 10⁻¹² hartree, not digit for digit.
- The g factors are printed after the last J block (with `nog` each block
  is printed when it is solved).

## 1.0.0

First release of ATOMCI2 (2026-11-15).
