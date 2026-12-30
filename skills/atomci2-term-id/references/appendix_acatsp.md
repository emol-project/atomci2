# Appendix: acatsp, for users who have ATSP

`acatsp` is the other C tool of ATOMCI2 for Breit–Pauli levels. It takes numerical orbitals from ATSP
(the MCHF package of Froese Fischer et al.) instead of the Gaussian orbitals of ATOMCI, and is the
tool for two things `acfs` does not do: the α² hyperfine correction (`hfsrel`, which needs orbitals
with the nuclear cusp) and two states on separate orbital sets (`bio`). The standard procedure of this
skill does not use it, and the benchmarks do not cover it.

Use it only when the user already has ATSP, or asks for one of those two quantities.

- **ATSP** is not part of ATOMCI2. The user installs it; point `ATSP_BIN` to the directory of its
  programs (`hf`, `mchf`). `c/examples/make_orbitals.sh` shows the input of `hf` for each example
  (atom, term, Z, closed shells, open shells, orbitals to vary, four y/n answers) and writes the `.w`
  files; run it to check the ATSP installation.
- **Run**: `acatsp CFPTBL atom.w configs [nlev] [options]` (`CFPTBL` from `$ATOMCI_HOME`, or `-`). The
  configurations are written in ATSP's notation, one per line (`1s(2) 2s(2) 2p(6) 3s(2) 3p(6) 3d(2) 4s(2)`),
  or an ATSP CSF list (`.c`). The options are those of `acfs` (`so2 ss mvd`, `ls`, `trans`, `hfs`, …)
  plus `orth`, `lag=`, `lagfock`, `bio=`, `hfsrel`, `rkrel`.
- **Manual**: `docs/C_SPIN_MANUAL.md` §2 (input) and §4 (options); examples in `c/examples/` (`o2p4`,
  `li`, `he2p`, `sc`, `ti`, `cu`, `hfsrel`).

Report results from `acatsp` as outside the tested range (`beyond_standard.md`): say which orbitals
were used and do not mark assignments "certain" on them alone.
