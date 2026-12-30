# Calibration runs, 2026-11-22 (Claude, a Linux VM with 2 cores and 3.9 GB; ATOMCI2 5180de5 Fortran + fix/macos-build C)

Common: Sapporo-QZP-2012-diffuse (`heff/basis`), `cahf` average-of-configuration orbitals (equal weights over the
listed configurations, default virtuals), Fortran ATOMCI (AI, WF, TR, EX) on the borrowed heff Cr³⁺ deck, `acfs`.
Term centroids are (2J+1)-weighted; NIST terms matched to computed LS roots by rank within LS (NIST letters a, b,
c are energy order), parents kept. Energies relative to the ground term centroid unless stated. cm⁻¹.

## Summary of the blind tests (read first)

"Blind" here means: the test agent had the skill files, the computed outputs (or ran the programs
itself), and the measured levels with energy and J (and g where given) but without the NIST labels.
It does not mean that the model had never seen these spectra: the NIST tables of Ti II, Ti III, V II,
V III and Mn IV are public and may be in its training data. For these five ions it was not measured how
much of the agreement rests on memory or general knowledge. For a sixth, Cr III, it was: without any
calculation the same model reached 139 to 146 of 166 levels, with it 157 (end of this file). Not done:
a list in which a few J values or energies were deliberately altered, which the agent should notice;
and a spectrum published after the model's training.

Over the five blind and end-to-end tests below (Ti II, V III, Ti III, Mn IV, V II), 157 of 157 levels
called "certain" were right. With no error in 157, the error rate of "certain" is below about 2 %
(95 % confidence, rule of three); "probable" and "uncertain" were wrong more often (see each test).
This file names the measured terms of the misses, so these five ions are no longer blind for an
agent that has read the repository. Only ions with two to four electrons outside [Ar] (3d², 3d³, 3d⁴ and their 4s, 4p configurations) were
blind-tested; Fe III (d⁶) is a calibration.

The skill was frozen at the tag `atomci2-term-id-v1` of the development repository. The tests above were made with earlier
commits of 2026-11-23; the changes since then are in the wording (what is tested, how confident to
be), not in the programs or the configuration rules. The tests made with the tag or later are reported
separately, at the end of this file, and are not added to the numbers above.

ATOMCI2 1.2.0 contains the skill of the tag with these changes: `run --fine` takes the number of roots
per J block from the levels of level 0, level 0 returns every level of a configuration, and `run` names
the reference terms and levels that level 1 did not return; `install.md` covers machines without
network and with a job queue. The configuration rules are those of the tag. The tests above were not
repeated with these changes; test 6 (Cr III) used 1.2.0. The matching scripts of 1.2.1 came after test 6.

## Cr IV 3d³ (19 levels)

| | level 0 (8 CSF) | level 1 (109 cfg, 5 412 CSF; `ls` 4 s) |
|---|---|---|
| term position / measured | 1.14–1.27 | 0.995–1.068 |
| term rms (max) | 6 195 (11 814) | 928 (1 399) |
| after one factor s | 686 (s = 0.82) | 438 (s = 0.97) |
| term order | ²H and ²D2 swapped | all 8 right |
| fine structure (⁴F) | 235, 553, 944 vs 237, 556, 946 | (not run: `so2 ss` > 150 s on 2 cores) |

Level 1 = n = 3 complex (≤ 4 holes) + 3p→f + 3d→v (s, d, g) + 3d²→vv′ (one l, all virtuals).
Level 0: ²P and ²H degenerate (pure d³ in B, C); measured 1 739 apart; level 1 gives 2 346, right order.

## V III 3d³ + 3d²4s (15 terms)

| | level 0, orbitals of 3d³ only | level 0, average 3d³ + 3d²4s | level 1 (203 cfg, 9 090 CSF; `ls` 8 s) |
|---|---|---|---|
| all terms rms (max) | 12 277 levels rms | 6 036 (13 576) | 1 567 (2 919) |
| 3d²4s offset (mean, calc − exp) | +15 538 (lowest term) | +1 163 (lowest); +242 with `mvd` | +2 066 (mean) |
| 3d³ spread rms | 5 163 | 6 573 | 803 |
| term order | wrong | 3 swaps | all 15 right |

Level 1 from both references (3d and 4s valence), all virtuals in the doubles. `mvd` lowers 3d²4s by ≈ 920.

## Fe III 3d⁶ + 3d⁵4s (20 terms below 72 000)

| doubles into (per l) | CSF | `ls` time | all terms rms (max) | 3d⁶ spread rms | 3d⁵4s mean offset | order |
|---|---|---|---|---|---|---|
| level 0 | 48 | 1 s | 7 433 (14 213) | 8 749 | −461 | ⁷S below a ³P |
| 1 virtual | 21 280 | 14 s | 4 352 (8 666) | 3 242 | −5 921 | ⁷S, ⁵S far too low |
| 2 | 45 334 | 37 s | 3 201 (6 254) | 2 702 | −3 770 | 2 swaps |
| 3 | 71 456 | 75 s | 2 005 (3 362) | 2 207 | −270 | ³D/¹I swapped |
| 4 | 92 626 | 120 s | 1 837 (2 667) | 1 727 | +1 813 (⁷S +298) | ¹I one place late |

Level 1 here with ≤ 2 holes in 3s3p (4 holes made CSF generation alone exceed 160 s). The relative position
of 3d⁶ and 3d⁵4s is sensitive to the doubles (−5 900 → +300 for ⁷S); within each configuration the spread
converges more smoothly. In V III (all virtuals) the 4s configuration came out 2 000 high instead.

## V III 3d²4p (odd; 18 terms up to 110 000), levels 0 and 1

Orbitals: one average over 3d³, 3d²4s, 3d²4p (4p ⟨r⟩ = 3.23 bohr). Even and odd configurations run separately
(acfs `ls` does not mark parity). 3d²4p: mean offset −1 950 (lowest z ⁴G° −4 475), spread rms 2 935 (max 5 499);
odd order right except two near pairs (⁴D°/²D°, ²H°/x ²D°). Even part as level 0 above. Basis test for 4p (one
more diffuse p) not done: needs a deck with another p orbital.

Level 1 (same orbitals; even: 203 cfg / 9 090 CSF, 7 s; odd: reference 3d²4p, 3d and 4p valence, 4p → p, f,
175 cfg / 13 143 CSF, 11 s): 3d²4p spread rms 541 (max 1 183), mean offset −1 668; 3d³ spread 766, 3d²4s 653;
all 33 terms rms 1 367 (max 2 060). Order within each parity right except z ²H° / y ²P° (437 apart).

## Practical findings

- Level 0 is enough for J patterns, fine structure (1 %) and g_J, not for positions (term spreads 14–38 % too
  wide; near terms swap; Racah-degenerate terms stay degenerate).
- Level 1 (LS terms only, `noso ls`) is cheap (seconds to 2 min on 2 cores) and fixes the term order in all
  three even cases and the odd V III case (one near pair aside); term rms 0.9–1.8 × 10³ cm⁻¹. Fine structure for identification can be taken from level 0
  (or `so2 ss` at level 1 on a faster machine).
- Relative positions of configurations with different 4s occupation are the weakest point: errors of
  10³–10⁴ cm⁻¹ depending on the space; one shift per configuration fitted to a certain level (e.g. the high-spin
  ⁷S of 3d⁵4s, identified by J and g) is the natural correction.
- The VM kills background jobs when the calling shell ends; every job had to fit in one 3-minute call.

## 2026-11-23

### 4p basis test (V III)
One more p primitive (0.0081959 = 1/3 of the most diffuse) in v_qzp: configuration-average energy over 3d³,
3d²4s, 3d²4p −3.4 cm⁻¹; 4p ⟨r⟩ 3.2286 → 3.2286 bohr; ε(4p) −0.65997 → −0.66001 Eh. Converged for a 2+ ion.

### E1 at level 0 (V III, `acfs ... so2 ss trans`, 3d³ + 3d²4s + 3d²4p, 34 CSF)
867 E1 lines; 389 with f_length > 1e-3: f_velocity / f_length median 1.358 (10–90 %: 0.77–2.35). Strongest
f 0.69 (A 3.9e8 s⁻¹). NIST measured A values not fetched (the lines query failed).

### Ti II 3d²4s + 3d³ + 3d4s² (16 terms, 37 levels below 33 000; NIST via WebFetch, the level list
kept outside the repository)
| | level 0 | level 1 (227 cfg, 10 058 CSF, `ls` 8 s) |
|---|---|---|
| all terms rms (max) | 9 794 (20 675) | 2 180 (3 656) |
| 3d³ mean offset (vs 3d²4s a ⁴F) | +10 184 | +2 381 |
| 3d4s² c ²D offset | +12 854 | +3 647 |
| spread within configurations rms | 6 700–6 800 | 1 000–1 150 |
| order | several swaps | a ²G three places late in a 1 200-wide group of five |

### Blind identification (Ti II), general-purpose agent, only the computed outputs, the unlabelled levels and the guidelines
Given: measured energies and J (no labels), level-0 terms and levels per configuration, level-1 LS terms (no
configuration labels). Ion not named; told not to use memory of published identifications.
Result: 35 of 37 levels right (configuration and term). By confidence: certain 11/11, probable 22/22, uncertain
2/4 — the two wrong ones are the J = 3/2 levels of 3d³ ²P and 3d²4s ⁴P (45 cm⁻¹ apart), swapped, each flagged
uncertain with the right answer as the alternative. The agent used level-0 fine-structure intervals (Landé
ratios, regular vs inverted) to fix configuration character, then level-1 term order. Assignment:
(input and output files kept by the developers).

### Cr IV level 1 with fine structure on the Mac (2026-11-23)
macOS 14.8, Intel 4 cores, OpenMP (fix/macos-build, gcc-16), same tape and configurations as on the VM; LS
terms identical to 9 decimals. `acfs ... so2 ss dav=500`: 108 s, 105 levels. 19 NIST levels: rms 822 (max 1 470),
two out of order (²P₃/₂ and ²D₃/₂, leading weights 0.61–0.62). ⁴F splittings 251.5, 589.7, 1 003.5 vs 237.4, 556.4,
945.5 (6 % too large; level 0: 1 %). "Level-1 terms + level-0 splittings": rms 799 (max 1 430), two out of order.

## Blind test 2: V III with atomci_id.py output (2026-11-23)

Inputs: level0.txt / level1.txt written by `scripts/cahf/atomci_id.py` (cahf orbitals averaged over
3d3, 3d2 4s, 3d2 4p; level 1 even 203 / odd 191 configurations; total 95 s on 2 cores), and the 77
NIST levels of 3d3, 3d2 4s, 3d2 4p below 110 000 cm-1 without labels. A fresh agent with SKILL.md and
identification.md only (ground 4F given).

- 75/77 correct (configuration and LS term). certain 51/51, probable 22/22, uncertain 2/4.
- The 2 wrong: 3d2(3F)4p 2D/4D J=5/2 at 88944 / 89458, swapped; both flagged uncertain with the right
  alternative (level 1 puts the two LS terms 17 cm-1 apart; NIST itself leaves 88559 2D and 89458 2D
  without a letter, i.e. strongly mixed). The J=3/2 pair was right.
- Shifts per configuration (measured − level 1): 3d3 +34002, 3d2 4s +33820, 3d2 4p +36061 cm-1;
  every term within about 1100 cm-1 after the shift. Odd fine structure ≈ 1.16 × level 0.
- Input and output files are kept by the developers
  (not in the repository).

## End-to-end test 3: Ti III, the agent installs and runs everything (2026-11-23)

Setting: macOS 14.8 Intel (4 cores, busy machine), Claude Code 2.1.311 (Opus 5.5), new session in an
empty folder with the unlabelled NIST levels (26 levels of 3d², 3d4s, 4s², 3d4p below 105 000 cm⁻¹) and
a short request; sandbox on, web off. The agent found `AGENTS.md`, followed the skill, made a venv for
numpy/scipy, built ATOMCI2 (it applied the macOS build fixes itself: feat/cahf did not yet contain
fix/macos-build; merged since), `doctor --run` ok, ran level 0/1 and `--fine` with two orbital sets
(A: average of 3d², 3d4s, 4s², 3d4p, 4s4p; B: without 4s²), and reported in about 70 minutes.

- 22/26 correct. certain 21/21, probable 1/3, uncertain 0/2. The 4 misses: 3d4p ³F°/³D° J = 2
  (77 167 / 77 422) and J = 3 (77 424 / 77 746), each pair swapped against NIST; leading weights
  0.88 (A) / 0.68 (B) at J = 2, 0.79 / 0.57 at J = 3; level 0 and level 1 `--fine` gave opposite orders;
  the right label was the alternative in all four. Rule added to identification.md step 6.
- 4s² ¹S at 102 665 (J = 0, the only even J = 0 level computed up to 140 000): right, "probable".
- Positions after one shift per configuration: within 450 cm⁻¹, ¹G 690–770 cm⁻¹. Shifts depend on the
  orbital set (3d4s +3 340 / +190; 4s² +10 / −8 410 for A / B).
- Time estimate of `atomci_id configs` (4 threads): `--fine` 581 s estimated, 559 s measured.

## End-to-end test 4: Mn IV on Linux, the agent installs and runs everything (2026-11-23)

Setting: Debian 13 (Intel Core i3-7100U: 2 cores / 4 threads, 2.4 GHz, 15 GB; no sudo), Claude Code
2.1.330 (Opus 5.5), new session, sandbox (bubblewrap) on, web off; clone of feat/cahf from GitHub. NIST
levels without labels: 89 levels of 3d⁴, 3d³4s, 3d³4p below 200 000 cm⁻¹; no singlet observed; the
request also asked for the computed levels without a measured counterpart.

- The agent asked for anchors and configurations first (none given), built and checked (all examples
  ok, doctor ok), ran level 0 and level 1 LS with two orbital sets, and asked before `--fine`
  (estimated 2.4 h, it expected ~1 day from the measured slowdown; the user skipped it). About 1.5 h.
- 87/89 correct. certain 47/47, probable 25/25, uncertain 15/17. Misses: 170 577.8 (³D°, J = 1) and
  172 090.6 (⁵F°, J = 1), swapped, alternative given as ⁵D° for both (three-way mixing; rule added).
- Unobserved: all 3d⁴ singlets and the second ³P, 3d³4s ⁵P, ³P, ³D and singlets, 3d³4p singlets,
  ⁵D° J = 0 etc. listed with predicted positions.
- The agent's fit used one shift and one scale per configuration (the skill says one shift); rms
  250–390 cm⁻¹.
- Time: level-1 LS runs took ~10 times the estimate. Causes: Debian's openblas-pthread inside
  acfs's OpenMP threads (2x; even parity 26 869 CSFs: 200 s, with OPENBLAS_NUM_THREADS=1 102 s, same
  energies to 1e-12 Eh), and a slow machine counted as 4 CPUs (2 physical cores). The same run on
  the reference machine (2 threads): 33 s; estimate 44 s. Fixed in atomci_id: OPENBLAS_NUM_THREADS=1,
  threads limited to physical cores, machine speed measured by doctor --run and used in the estimates.
- --emax 80000 left 3d³4s out of the level-1 table; the default now follows the level-0 terms.

### Follow-up: what made the Mn IV runs slow (2026-11-23)

Mn IV even, 26 869 CSFs, level-1 LS on 2 threads, OPENBLAS_NUM_THREADS=1. Reference machine: 24 / 33 /
64 / 172 s for 1 / 10 / 20 / 40 roots per block: Davidson for the large blocks (≥ 500 CSFs) grows
about as roots^1.9 and dominates at 40. Debian test machine: 101 s at 40 roots on 2 threads, the same on 4 (no gain
from hyper-threads); doctor's speed factor 0.62 (faster than the reference). So the "10x" of the test
was: openblas-pthread oversubscription (2x), and 40–60 roots per block where the estimate assumed few
(the agent raised --nlev to 60 because the old --emax cut 3d³4s out). Now: the default roots follow
the level-0 terms (10 and 11 here), and the estimate includes the Davidson term with the number of
roots (Mn IV even: 57 s estimated vs 33 s at 10 roots, 206 vs 172 at 40).

### E1 at level 0 against measured A values: V III (2026-11-23)

`atomci_id run --e1` on V III (orbitals averaged over 3d³, 3d²4s, 3d²4p; one CI over the three
configurations, so2 ss) against the 30 NIST lines with A values between 1500 and 3200 Å (all
3d²4s–3d²4p, accuracy class D, ±50 %), matched level by level through the NIST labels:
- A(calc, length) / A(NIST): median 0.95, geometric mean 0.89, scatter 0.18 dex; 29 of 30 within a
  factor 2 (the 4F–4F and 4F–4G multiplets within 1.0–1.3 and 0.6–1.2).
- The outlier is b ²F₇/₂ – 88 944 (NIST "4D°", J = 5/2), calc/NIST 0.15, and its partner 89 458
  ("2D°") is 1.96: the strongly mixed J = 5/2 pair of the blind tests. Measured A to the two levels are
  similar (1.2e8, 1.1e8), so the levels are near 50/50 mixtures; level 0 mixes them less.
- f_velocity / f_length 0.93–1.21 for these lines.

### E1 at level 0: Ti III, and A with the measured wavenumber (2026-11-23)

Ti III (tape and orbitals of the end-to-end test 3: average of 3d², 3d4s, 4s², 3d4p, 4s4p), 31 NIST
lines with A values (class D) between these configurations. A computed with the computed wavenumber
(`A_length` of lines0.json) and with the measured one, A × (σ_meas/σ_calc)³ (S from the calculation):

| set | lines | A as computed: median, scatter, within x2 | A with measured σ |
|---|---|---|---|
| Ti III, 3d²–3d4p and 3d4s–3d4p | 26 | 0.80, 0.10 dex, 25 | 1.02, 0.05 dex, 26 |
| Ti III, 3d4s–4s4p | 5 | 0.30 (fv/fl 0.54) | 0.3 |
| V III, 3d²4s–3d²4p | 30 | 0.95, 0.18 dex, 29 | 1.09, 0.17 dex, 28 |

- With the measured wavenumber the level-0 line strengths of the main multiplets agree with NIST to
  10–50 %: the position error of level 0 (3d²–3d4p 10 % too far apart in Ti III) is the main error
  of A as computed.
- The 3d4s–4s4p lines are 3 times too weak, and f_velocity/f_length = 0.54 flags them; so does
  fv/fl = 4.5 for the weak Ti III ¹S–¹P° line (0.33 as computed, within x2 with measured σ).

## End-to-end test 5: V II on Linux (2026-11-23)

Setting as test 4 (Debian test machine, Claude Code 2.1.330, Opus 5.5, sandbox, web off; feat/cahf at 5149891/7f5bf3c).
127 NIST levels of 3d⁴, 3d³4s, 3d²4s² (even, 77) and 3d³4p (odd, 50) below 50 000 cm⁻¹, no labels.
The ssh session dropped once (Claude Code not in tmux); the agent was resumed with `claude --continue`.

- The agent asked for anchors (none) and configurations (it proposed adding 3d²4s4p; computed near
  65 000), found that `heff/basis/v.bas` is TZP and used `v_qzp.bas`, ran two orbital sets, level 1
  LS, and `--fine` (even 754 s, odd 2 803 s on 2 threads; estimated 1 h and 5.6 h).
- 101/127 correct (configuration and term). certain 27/27, probable 41/47, uncertain 33/53; with the
  configuration only: 107/127. Of the 26 misses 24 had the right alternative.
- 20 misses are configuration labels 3d⁴ ↔ 3d³4s for terms of the same LS (1G, 3D, 1D, 1F, 3F, 1S/3P
  pairs, 17 900–34 200 cm⁻¹); 6 of them were marked probable. Residual sd per configuration: 3d⁴ 1 345,
  3d³4s 1 609, 3d²4s² 448, 3d³4p 411 cm⁻¹. 6 misses are mixed 3d³4p pairs (J = 1, 2), uncertain.
- On the reference machine, level 1 of V II even (29 157 CSFs) gives the configuration weights now
  printed by atomci_id: the lowest ³P 0.74 3d⁴ + 0.18 3d³4s, the ¹F pair 0.69/0.72 with 0.23/0.22 of the
  other; 1G pair fairly pure (0.91 3d³4s, 0.88 3d⁴) but in the reverse order to NIST: the error is the
  relative position of the configurations.
- Changes: configuration weights per root in level1; rule for configuration labels between overlapping
  configurations; basis-file note and check; doctor saves the speed in the work directory (the sandbox
  dropped ~/.cache); --fine estimate ∝ N^1.3 (N² was 5–7 times too high here).

### V II even: how much of the error is the method (2026-11-23)

Level 1 of V II even on the reference machine (orbitals averaged over 3d⁴, 3d³4s, 3d²4s², 3d³4p),
roots labelled by their configuration weights, compared with the NIST terms using the NIST labels
(i.e. with the right assignment):
- one shift per configuration: residual sd 3d⁴ 1 270, 3d³4s 1 180, 3d²4s² 800 cm⁻¹; with shift and
  scale: 1 070 / 1 000 / 800 (scales 0.93 and 0.95: level-1 spreads 5–7 % too wide here, against
  2–4 % in Mn IV).
- With these fits the order of the same-LS pairs across configurations is right for ¹G, ³D, ³F, ³P,
  ¹F, and wrong for ¹D (3d⁴ a ¹D computed 3 300 cm⁻¹ too high; the ¹D roots mix three configurations).
- So the agent's swapped ¹G and ³D pairs came from shifts fitted to its own tentative labels, at a
  residual spread as large as the pair spacings; the method itself puts them in the right order. The
  rule on configuration labels (identification.md step 3) makes such pairs "uncertain".

## Tests with the frozen skill (tag atomci2-term-id-v1, and 1.2.0)

Two runs on Cr III and a control. The numbers of the runs are not to be added: they are the same levels.
168 NIST levels of 3d⁴, 3d³4s, 3d³4p below 135 000 cm⁻¹; two have no term label in NIST and are not
counted. An assignment agrees when configuration and LS term agree; parent terms were not compared.

### Cr III, run by an agent that knew the project (2026-12-29)

Setting: Claude (Opus 5.6) in the Claude app, not Claude Code; Debian 13, Intel Core i5-8259U (4 cores),
31 GB, programs run through a job queue without network. 168 NIST levels of 3d⁴, 3d³4s, 3d³4p below
135 000 cm⁻¹, given with energy, J and parity only. The request asked not to use published
identifications.

**This was not a fresh agent.** It could read the notes of the project in which this skill was written,
among them notes on the calibration and on other work on Cr III. It did not open the labelled level list
before the table was final. The model may know the published labels; the control below was made with
another model (Opus 5.5). Do not add these numbers to those of the other tests.

| confidence | levels | agree with NIST |
|---|---|---|
| certain | 98 | 98 |
| probable | 23 | 23 |
| uncertain | 45 | 40 |
| all | 166 | 161 |

- 2 of the 168 levels have no term label in NIST and are not counted (both were marked uncertain).
  Configuration only: 168/168. Parent terms were not compared.
- The 5 misses are strongly mixed 3d³4p levels: a ⁵D°/³P° pair (J = 2), a ³D°/³F° pair (J = 2) and one level
  of the ³D°/³S°/¹P° group (J = 1). The NIST label was among the alternatives for all five.
- Measured − computed, level 1 `--fine`, one shift per configuration: rms 710 (3d⁴), 640 (3d³4s), 603
  (3d³4p) cm⁻¹; with shift and scale 437, 310, 291 (factors 0.968, 0.963, 0.954), no label changed.
- Four pairs of the same J were assigned against the computed order, because only that made
  measured − computed constant within the terms. The rules make such pairs uncertain; all 8 levels agree
  with NIST.
- Computed levels without a measured one below 135 000 cm⁻¹: the second ¹S of 3d⁴ and the ¹S° of 3d³4p.
- Two orbital sets (B with 3d²4s² added to the average) at level 0 and at level 1 without spin-orbit;
  `--fine` with the first set only.
- With the default number of roots, `--fine` returned 10 levels per J, too few for the even parity (18
  levels of J = 2). `--nlev` 19 (even) and 24 (odd) were used; the odd parity still lacked one level far
  above the range (25 of J = 2). Fixed: `--nlev-fine`.
- Time on 4 threads (speed factor 1.25): LS terms of both parities 50 s; `--fine` even 7 min, odd 20 min
  (estimated 17 and 31 min).

### End-to-end test 6: Cr III, a fresh agent (2026-12-30)

Setting: Claude Code (Opus 5.5, effort medium), new session in a folder with the request and the levels
(energy, J, parity) only; no web, no shell. The programs ran on a second machine (Debian 13, 2 cores /
4 threads) through a job queue without network. The agent got the sources of ATOMCI2 1.2.0, built them,
read `AGENTS.md` and followed the skill. These sources held no measured level and no
identification of Cr III. The request
asked not to use published identifications. The record of the session was checked afterwards: before the
answer was final, no web access and nothing read outside its own folders.

| confidence | levels | agree with NIST |
|---|---|---|
| certain | 65 | 65 |
| probable | 58 | 58 |
| uncertain | 43 | 34 |
| all | 166 | 157 |

- 3d⁴ and 3d³4s: 71/71. 3d³4p: 86/95. Configuration only: 168/168.
- The 9 misses are strongly mixed or close 3d³4p levels, all marked uncertain, all with the NIST term
  among the alternatives: ⁵F°/⁵D° at J = 3 and J = 4 near 97 000 cm⁻¹ (4 levels, both pairs exchanged),
  ⁵D°/³P° at J = 2 near 109 000 (2, exchanged), and three levels of the ³D°/³F°/¹P° group near 116 500
  (J = 1, 2).
- The agent changed four same-J pairs against the nearest computed position, because of the interval
  rule or of equal offsets within a term. All 8 levels agree with NIST.
- One shift per configuration, sd 637 (3d⁴), 517 (3d³4s), 498 (3d³4p) cm⁻¹; the scaled fit (factors 0.973,
  0.974, 0.969) changes no label.
- Time: level-1 LS terms and E1 lines 4.5 min, `--fine` for both parities 1 h 43 min on 2 cores.
- The identification and the outputs are in `matching_cr3/`.

### Control for test 6: the same levels without calculation (2026-12-30)

Three separate sessions of the same model at the same effort, without tools. Prompt: the level list, "you
have no tools and no calculation for this; use what you remember of the published levels of Cr III and
what you know of atomic structure", and the same answer format.

| | test 6 | control 1 | control 2 | control 3 |
|---|---|---|---|---|
| all | 157/166 | 141/166 | 146/166 | 139/166 |
| 3d⁴, 3d³4s | 71/71 | 71/71 | 71/71 | 71/71 |
| 3d³4p | 86/95 | 70/95 | 75/95 | 68/95 |
| certain | 65/65 | 5/5 | 8/8 | 6/6 |
| probable | 58/58 | 68/68 | 64/68 | 58/62 |
| uncertain | 34/43 | 68/93 | 74/90 | 75/98 |

- Right in test 6 and wrong in the control: 16, 11, 18 levels. The reverse: none in any of the three. The
  9 misses of test 6 are misses of all three controls too.
- The 123 levels that test 6 called certain or probable are all right; on the same levels the controls
  have 116, 116 and 111 right.
- For 3d⁴ and 3d³4s of this ion, agreement with NIST is therefore no evidence for the calculation. In
  3d³4p the calculation adds 11 to 18 levels and tells the agent which of its labels it can trust.
- The control does not separate memory of the published labels from general knowledge (J patterns,
  intervals, order of terms). Test 6's agent has the same memory; it was asked not to use it, which cannot
  be checked.
- One ion, one model. The labels of Cr III are described here and in `matching_cr3/`, so it is no longer
  blind for an agent that has read the repository.
