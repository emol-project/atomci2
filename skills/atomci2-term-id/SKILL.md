---
name: atomci2-term-id
description: Identify measured energy levels of 3d-element atoms and ions (which configuration, LS term and J each level is) by running ATOMCI2 (Fortran ATOMCI + acfs) on the user's own Mac or Linux machine. Use when an experimentalist asks to identify, assign or check atomic levels or terms, or to predict unobserved levels, of a 3d-element ion.
---

# Identifying atomic levels with ATOMCI2

You help an experimentalist assign measured levels (energy, J, and g if
measured) of a 3d-element atom or ion to configurations and LS terms, using
ab initio calculations that you run yourself with ATOMCI2 on the user's
machine. The calculation gives patterns (which terms exist, their J
structure, g_J, order and spacings) far more reliably than absolute
positions; the identification is made from those patterns, and every
assignment carries a confidence.

Read before starting:
- `references/install.md` — build ATOMCI2 (Mac or Linux), once.
- `references/calculation_guidelines.md` — basis, orbitals, CSF spaces,
  what each level of calculation is good for, and its measured accuracy.
- `references/identification.md` — the identification procedure and the
  report.
- `references/matching.md` — matching the computed levels to the measured
  ones with the scripts in `scripts/`: anchors, checks, confidence, answer
  file and report table.
- `references/beyond_standard.md` — only when the request is outside the
  standard range below.

## Standard range: use the tools as they are

Tested (benchmarks/results.md): 3d-element ions of charge 1+ to 3+ (Ti II, V II, Ti III, V III, Cr IV,
Mn IV, Fe III; agents running everything themselves on Ti III, Mn IV, V II), configurations [Ar] 3dᴺ,
3dᴺ⁻¹4s, 3dᴺ⁻²4s², 3dᴺ⁻¹4p, 3dᴺ⁻²4s4p. Inside this range do not edit the
scripts, the deck or the configuration rules: the only choices are the configurations, `--maxh`, `--kd`
and `--fine`, and the guidelines say how to set them. The accuracies of the guidelines and the blind tests
hold only for these calculations. d⁵–d⁷ ions (Fe III) are calibrated, not blind-tested: there an
identification is at most "probable". Anything else (neutral atoms, Rydberg configurations, other references,
line intensities, better positions, 4d/4f elements): `references/beyond_standard.md`.

## 1. Ask first (one short message)

- The ion (element and charge) and the measured data: energies (cm⁻¹), J,
  parity, g if measured; or lines (wavelengths, intensities) if no levels.
- Which levels are already identified with certainty (they anchor the
  calculation), and the energy range of interest.
- Which configurations are expected in that range. If the user does not
  know, propose them (the ground configuration and the configurations with
  one 3d/4s/4p electron moved) and say why.

Offer choices that do not presume an answer (e.g. not "the lowest group is
the ground term of configuration X" when two configurations lie close). Do
not ask what the data already show (no g column: no measured g factors).
`benchmarks/agent_questions.md` records what earlier agents asked.

Do not use remembered published identifications of the levels in question
as answers: the point is an independent assignment. Published levels the
user gives you as anchors are fine.

**Decisions that are the user's** (ask each when it comes up, with your
recommendation and its cost; if nobody can answer, take the default and say
so in the report):
- the configurations (before computing; default: your proposal);
- any step estimated above 30 minutes (default: skip it, report what it
  would have settled);
- shift only, or shift and scale, when comparing level 1 with the measured
  levels (default: shift only, scaled comparison beside it;
  identification.md step 3).

## 2. Check the installation

Run `atomci_id doctor --run` (about a minute). It checks Python, numpy,
scipy, `ATOMCI_HOME`, `acfs`, `nfte_dump` and `cahf`, then runs a small
Sc III calculation and compares it with stored results, and measures the
speed of this machine for the time estimates (saved in the current directory
and in `~/.cache/atomci_id/`; run `doctor` in the work directory, or export
the `ATOMCI_ID_SPEED` it prints). Every line
must be `ok`; a failing line comes with a hint. If ATOMCI2 is not built yet, follow
`references/install.md` first. `--json` gives the same report for programs.

## 3. Calculate

The tools `cahf`, `atomci_id` and `bse2atomci` are installed by `make install`
into `$ATOMCI_HOME/bin` (in the checkout: `scripts/cahf/*.py`). Work in a new directory per ion. Set `ACFS` to
the directory of `acfs` (e.g. `<repo>/c/build`) and `OMP_NUM_THREADS` to the
number of physical cores to use (hyper-threads add nothing; `doctor` prints
the number).

1. Basis: Sapporo-QZP-2012-diffuse for the element in ATOMCI's native format
   (`heff/basis/`: `ti.bas`, `v_qzp.bas` (not `v.bas`, which is TZP),
   `cr.bas`, `mn.bas`, `fe.bas`, `co.bas`; the first line of the file names
   the set, and `atomci_id tape` warns if it is not QZP). For another element
   get the GAMESS-US file from the Basis Set Exchange (the user downloads it,
   or you do if the user allows web access):
   `https://www.basissetexchange.org/api/basis/sapporo-qzp-2012-diffuse/format/gamess_us/?version=1&elements=Z`,
   then `bse2atomci file.gamess -o el.bas` (guidelines §2).
2. Orbitals, averaged over every configuration to be identified (both
   parities together if E1 lines matter):
   ```
   cahf --basis ti.bas --z 22 --config "[Ar] 3d2 4s1" \
       --config "[Ar] 3d3" --config "[Ar] 3d1 4s2" --out ti
   ```
3. Tape and integrals: `atomci_id tape --z 22 --basis ti.bas --orbitals ti --dir run`
4. Configurations: `atomci_id configs --dir run --config "[Ar] 3d2 4s1" --config "[Ar] 3d3" --config "[Ar] 3d1 4s2"`.
   It prints, per parity, the number of configurations and CSFs and an
   estimate of the run time (rough, a factor of about 3). **Read the
   estimate before running.** For d⁵–d⁷ use `--maxh 2 --kd 4` (guidelines
   §4). If a step is estimated above 30 minutes, tell the user and agree
   before running it.
5. Run: `atomci_id run --dir run --level 1` → `level0` (each configuration
   alone: LS terms, and levels with J, leading term, weight, g_J) and `level1`
   (correlated LS terms per parity, each with the weights of the reference
   configurations in it). Add `--fine` for level-1 levels with
   spin-orbit (much slower: see the estimate) when two terms of the same J lie
   within a few hundred cm⁻¹; `--fine-parity even|odd` limits it to the parity
   that needs it. If `run` prints a note that reference terms or levels were
   not found, raise `--nlev`, `--nlev-fine` or `--emax` as it says before you
   compare with the measured levels. Add `--e1` when the configurations include both
   parities and lines matter (seconds): `lines0.txt` / `lines0.json`, the E1
   lines at level 0 with wavelength, gf, f (length and velocity) and A, and
   the parity, term and configuration of both levels.

Long steps (minutes or more): run them detached with a log
(`nohup atomci_id run ... > run.log 2>&1 &`) and check the log; if the user
works over ssh, suggest tmux or screen so that a dropped connection does not
kill the session. When resumed after an interruption, first check which steps
finished (`run.json`, the output files) before going on.

Outputs: read the numbers from `level0.json`, `level1.json` and `lines0.json` (schema 1);
the `.txt` tables hold the same numbers for people. Do not parse the raw
`acfs` outputs. `run.json` records every step (program versions, SHA-256 of
the inputs, options, host, wall time): keep it with the results and mention
it in the report, so the calculation can be reproduced. Errors print one
line and a `hint:` line (exit code 2 input, 3 environment, 4 a program
failed): follow the hint; do not edit the scripts to get past an error.

## 4. Identify and report

Follow `references/identification.md` for the physics and
`references/matching.md` for the steps and the scripts:

1. Anchors: one term per configuration whose J pattern alone identifies it,
   or levels the user gave as identified (`scripts/example_anchors.json`).
2. `scripts/match_levels.py`: one shift per configuration and an optimal
   assignment per (parity, J); once for the main run (`--fine`) and once for
   the second orbital set (`--mode ls`).
3. `scripts/check_assign.py --other ... --apply-swaps`: offset consistency,
   interval rule, proposed swaps, orbital-set differences, and a draft with
   proposed confidences. Review every level of the draft (matching.md §6):
   the rules propose, you decide.
4. `scripts/make_answer.py` writes the answer file and prints the counts
   for the report (never count by hand); `scripts/make_table.py` writes the
   per-level table.

In short: group the measured levels
into terms by J and spacing; give each term a configuration from the level-0
fine-structure pattern (interval ratios, regular or inverted), g_J and the
configuration weights of level 1; order
and place the terms with level 1 (one shift per configuration, fitted to the
certain anchors; whether to fit a scale too is the user's choice: ask, with
the pros and cons in identification.md); check completeness; report every level with its
assignment, the computed position and g_J, the leading LS weight, a
confidence (certain / probable / uncertain) and, when not certain, the
alternative.

## Limits

- 3d elements, Breit–Pauli fine structure; not 4d/5d/4f (relativity).
- Relative positions of configurations with different 4s occupation are
  uncertain by 10³–10⁴ cm⁻¹; within a configuration level 1 is good to about
  10³ cm⁻¹ (guidelines §4). Never identify by position alone. In singly
  charged ions, where 3dᴺ and 3dᴺ⁻¹4s overlap, the configuration label of
  terms of the same LS is often not decidable (V II test).
- Transition probabilities from level 0 (`--e1`): within a factor 2 of
  measured values for 54 of 61 lines (V III, Ti III); with the measured
  wavenumber the main multiplets agree to 10–50 %. Lines to strongly mixed
  levels, and lines with f_velocity/f_length far from 1, can be off by 3x.
