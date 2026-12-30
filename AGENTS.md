# AGENTS.md — for AI coding agents

This repository is ATOMCI2, configuration-interaction programs for atoms (Fortran ATOMCI and the C tools
`acfs`, `acatsp`, ...). What to read depends on the task.

**A user wants a calculation** (identify or predict levels, terms, g factors of an atom or ion):
read `skills/atomci2-term-id/SKILL.md` and follow it. It says how to build and check the installation
(`atomci_id doctor --run`), which calculations are tested and how accurate they are, how to run them with
`cahf` and `atomci_id` (`scripts/cahf/`), and how to report. Inside its tested range, use the tools as they
are; do not edit the sources or the scripts. Outside it, read `references/beyond_standard.md` of the skill.

**Building**: `INSTALL.md` (or the short version in `skills/atomci2-term-id/references/install.md`).
Check with `bash c/examples/run_examples.sh` and `atomci_id doctor --run`.

**Manuals**: `docs/INPUT_MANUAL.md` (Fortran ATOMCI input), `docs/C_SPIN_MANUAL.md` (`acfs`, `acatsp`:
Breit–Pauli levels, g factors, hyperfine, transitions); the known limits are in `README.md`
("Known boundaries").

**Changing the programs** is for the developers; keep `c/examples/run_examples.sh` passing.
