# Choosing the basis, the orbitals and the CSF space

> From the research records of the 3dᴺ effective-Hamiltonian work in `heff/` and the benchmarks of
> this skill (`../benchmarks/results.md`).
> Marks: **[measured]** = shown in this work in the same kind of space;
> **[general]** = textbook knowledge, not re-measured here. Where something has not been tested,
> the text says so.

The goal of a calculation for term identification is not the best absolute
energy. It is a set of LSJ levels whose **pattern** (which terms, their order,
the J structure inside each term, g_J, the leading LS label and its weight) is
reliable enough to match the measured levels, together with an honest
estimate of how far the computed positions may be off. Every choice below
serves that goal, and every calculation ends with a check that the
identification does not change when the calculation is improved one step
(§6).

## 1. What sets the accuracy (read first)

- The positions of the terms of 3dᴺ are set mainly by the Slater integrals
  F²(3d3d), F⁴(3d3d). Hartree–Fock overestimates them; the spread of the terms
  of a configuration is therefore too wide at the HF level: by 14–38 % in
  Cr IV, V III and Fe III with average-of-configuration orbitals **[measured
  2026-11-22]**. The order of the terms is
  usually right, close-lying terms may swap.
- Correlation shrinks the spread. In this project the effects that matter for
  the 3dᴺ term structure beyond two-body screening are **[measured]**:
  the 3s-hole correlation (3s→3d with 3p²→3d²), lowering the three-body T1 by
  about a quarter of the core contribution; the 3p→f polarization, raising T1
  (+3.7 mEh in Cr³⁺, from the two tightest f of the basis); and 3d→virtual
  excitations. Second-order perturbation theory gets T1 within 10–24 % only by
  a cancellation of the first two; it is not a reliable shortcut.
- Configurations that lie close to each other mix (3dᴺ with 3dᴺ⁻¹4s in III
  spectra; 3dᴺ⁻¹4s with 3dᴺ⁻²4s² in neutrals and I–II spectra). A calculation
  that leaves one of them out can be wrong by more than any correlation
  effect. Include every configuration whose levels overlap the range to be
  identified **[general]**.
- Fine structure: always include the two-electron terms (`so2 ss`). For
  Cr³⁺ 3d³ (single configuration, `cahf` orbitals, level 0) the ζ_d read
  from the computed ⁴F levels by the Landé rule is 550 cm⁻¹ with H_SO1 only
  and 270 cm⁻¹ with `so2 ss`; the measured ⁴F levels (237, 556, 946 cm⁻¹
  above J = 3/2) give 270 cm⁻¹ by the same rule **[measured]**. Without `so2` the J splittings
  are twice too large.

## 2. Basis set

**Default: Sapporo-QZP-2012** (Noro, Sekiya, Koga, Theor. Chem. Acc. 131,
1124 (2012); Basis Set Exchange, data from T. Noro), with its diffuse
functions ("-diffuse") when excited configurations are involved.

What the Sapporo sets are (from the papers):

- Families (Noro et al. 2012): non-relativistic **Sapporo-nZP** for Li–Xe and
  relativistic **Sapporo-DK-nZP** for K–Xe, n = D, T, Q; the relativistic sets
  were made with the third-order Douglas–Kroll Hamiltonian and a Gaussian
  nucleus. Sapporo-DK-nZP for La–Lu: Sekiya, Noro, Koga, Shimazaki, Theor.
  Chem. Acc. 131, 1247 (2012). The atomic calculations of the 2012 paper were
  done with ATOMCI.
- HF part (Noro et al. 2012): the minimal-type segmented Hartree–Fock sets of
  Tatewaki and Koga, with the occupied n′ and n′+1 subshell orbitals
  decontracted (for Sc–Zn: 3s, 3p, 3d, 4s); the inner shells stay minimally
  contracted. In this work the HF energy of the neutral ground terms came out
  22–31 mEh above numerical HF for Ti–Fe, mostly from the inner s; the 3d
  shell is not affected (F², F⁴ of 3d within 0.04 %, the offset the same for
  different states of V²⁺ and V⁺ to 0.02 mEh) **[measured]**. Never quote
  absolute energies.
- Correlating functions (NOSeC, Noro et al. 2012): segmented contractions
  fitted to accurate natural orbitals of large atomic CI. **For the d-block
  atoms the CI correlated the 3s, 3p, 3d and 4s electrons together**, so the
  sets are made for core–valence correlation — what level 1 below needs
  (3s holes, 3p→f).
- The valence functions (4s, 3d) and the s, d correlating functions of Sc–Zn
  go back to Noro, Sekiya, Koga, Matsuyama, Theor. Chem. Acc. 104, 146 (2000):
  fitted to equally weighted natural orbitals of the lowest terms of the
  **neutral 4s²3dᴺ⁻² and 4s3dᴺ⁻¹ configurations** (SDCI with ATOMCI, 4s and 3d
  correlated, frozen core). The separation of the two configurations is
  reproduced at the HF level to 0.4–0.8 mEh (≈ 90–180 cm⁻¹). **3dᴺ (no 4s)
  and ionic configurations were not in the fit** (the paper uses only the two
  neutral configurations; an older remedy was Hay's additional d function,
  optimized for 3dᴺ). The p functions are correlating functions only: the
  valence of the 2012 sets for Sc–Zn ends at 4s (Table 1), so there is no 4p
  valence function. The 3s3p core–valence correlation came in with the 2012
  sets, whose CI correlated 3s and 3p as well. These three statements are
  read from what the papers did, not quoted from them.
- The HF part for K–Kr goes back to the minimal-type sets of Koga, Tatewaki,
  Matsuyama, Satoh, Theor. Chem. Acc. 102, 105 (1999), optimized on the SCF
  total energy; the relativistic version (Noro, Sekiya, Koga, Saito, Chem.
  Phys. Lett. 481, 229 (2009); (8432/74/7) for K–Kr) was optimized with the
  third-order Douglas–Kroll Hamiltonian and a Gaussian nucleus.
- Consequence for ions: the 3d of a 2+ to 5+ ion is more compact than any
  orbital the set was fitted to. In this work the term-structure parameters
  were insensitive to that (below) **[measured]**; the relative position of
  configurations with different 4s/3d occupation in an ion has not been
  checked against a larger basis.
- Sizes for Sc–Zn (Noro et al. 2012, Table 1): DZP [6s4p3d1f], TZP
  [8s6p4d2f1g], QZP [9s7p5d3f2g1h]. QZP reproduces 92–96 % of the correlation
  energy of the accurate NOs of the standard size (Table 3: Sc 91.9, Ti 93.7,
  V 94.7, Cr 95.2, Fe 95.8 %); **for Sc–V the DZP and TZP sets give only
  84–89 %**, so use QZP for the early 3d elements.
- The correlating functions were fitted to neutral atoms. For the ions of
  this project the diffuse functions changed T1 and C by < 0.3 % and
  decontracting the d shell changed T2 by ≤ 0.03 mEh **[measured]**: for term
  identification QZP is more than enough. Higher l (i) shifts T1 by 0.4–0.9 %
  **[measured]**: irrelevant here.

Which set to use:

- **Non-relativistic CI** (the default for 3d ions; scalar relativity enters
  as a nearly constant shift of the configurations): Sapporo-QZP(-diffuse).
- **CI with DK3** (`&AI NTYPE` for DK3): the `heff/` work used the
  non-relativistic Sapporo-QZP-2012 also for its DK3 correction; DK3 moved T1 by −2.4 to
  −3.3 % (an almost constant 0.31–0.39 mEh) and T2 by < 0.011 mEh
  **[measured]** — small for identification. Sapporo-DK-QZP, whose
  contractions were made for DK3, is the consistent choice if absolute
  configuration positions with DK3 matter (not compared in this work).
- **Orbitals empty in the neutral ground state** (4p in 3dᴺ⁻¹4p, 5s, 4d …):
  the valence of the Sapporo sets for Sc–Zn is 3s, 3p, 3d, 4s; a 4p is then
  built from the correlating p functions, which were not made for it. Sekiya
  et al. (La–Lu) added the SCF orbital of the excited state (5d) for this
  reason. Use the diffuse set and check by adding one more diffuse p (and s,
  d) primitive that the levels of the odd configurations do not move. For
  V III 3d²4p **[measured 2026-11-23]** a p primitive of exponent 1/3 of the
  most diffuse one changed the configuration-average energy by 3 cm⁻¹ and
  the 4p ⟨r⟩ (3.23 bohr) not at all: for 2+ and higher ions the QZP-diffuse
  set is enough; repeat the test for neutrals and 1+ ions, whose 4p is
  larger.
- 4f elements and anything heavier: outside this skill (Breit–Pauli is not
  enough for their fine structure).
- cc-pVTZ (used by `samples/native` for Sc, Ti, Cu) is acceptable for a first
  look (level 0) **[general]**.

Files: converted Sapporo-QZP(-diffuse) for Ti, V, Cr, Mn, Fe, Co (and B, Be,
N) are in `heff/basis/` (`cr.bas` = QZP-2012-diffuse, `cr.without-diffuse.bas`,
…; for V the QZP set is `v_qzp.bas`, while `v.bas` is TZP: check the first line of the file). For another element the GAMESS-US format is taken from the
Basis Set Exchange (by the user, or by the agent if the user allows web access) and
converted to ATOMCI's native format (each function: l letter, number of
primitives, scale 1.0, exponents, coefficients; the list ends with `))`;
`heff/basis/README.md`). `scripts/cahf/bse2atomci.py` (installed as `bse2atomci`) does the conversion:
it reproduces `heff/basis/cr.bas` exactly from the BSE file, and Ni converted this way ran through
cahf, the tape and level 0.
Check a converted file by an AI-only ATOMCI run (NWT, LMAXX) and the smallest
eigenvalue of the overlap of each l (1.5e-4 for the s of the Cr QZP-diffuse
set **[measured]**).

## 3. Orbitals

**Default: average-of-configuration HF with `cahf`** (`scripts/cahf`), in the
chosen basis, for exactly the configurations whose levels are to be
identified, with equal weights:

```sh
cahf --basis cr.bas --z 24 --config "[Ar] 3d3" --out cr3                  # Cr IV ground configuration
cahf --basis fe.bas --z 26 --config "[Ar] 3d6" --config "[Ar] 3d5 4s1" --out fe2   # Fe III, both parities even
```

Why: orbitals optimized for one term (ATOMCI's MCSCF, as in
`samples/native`) favour that term; the other terms of the configuration come
out too high, and the spread is distorted **[general]**. The average treats
all terms alike, which is what an identification needs. With the defaults
`cahf` reproduces the orbitals of the `heff/` work for [Ar]3dᴺ **[measured]**.

- **Virtual orbitals** (defaults of `cahf`): virtual d from the field of the
  closed shells and the other N−1 3d electrons (diffuse, ⟨r⟩ 3–5 bohr for the
  outer ones: these carry T2 and the four-body effects **[measured]**); s and p
  from the field of all electrons; f, g, h from the bare nucleus (compact: the
  tight f describe 3p→f **[measured]**). For an open 4s the default virtual s
  is the analogous "N−1" field of 4s (a choice, not tested beyond the checks
  of `cahf`).
- **Both parities** (E1 lines between even and odd configurations): `acfs
  trans` uses one orbital set for both. Use one `cahf` average over the even
  and the odd configurations together (e.g. 3dᴺ, 3dᴺ⁻¹4p). Separate sets per
  parity are better for the levels but then the transition probabilities need
  `acatsp bio`. Which is better for identification has not been tested.
- An orbital that is empty in the neutral ground state (4p, …) is only as
  good as the basis functions available for it (§2): look at its ⟨r⟩ in the
  `cahf` output and compare with an estimate (e.g. a hydrogenic n = 4 orbital
  in the field of the ion core) before trusting the odd levels.
- Weights: equal weights per configuration by default. Weight a configuration
  more if most of the levels to be identified belong to it **[general]**.

## 4. CSF space — levels of calculation

Use the lowest level that answers the question, then check one level up (§6).
P (the model space) is always the configurations to be identified.

### Level 0 — the configurations themselves (minutes on a laptop)

- CSFs: all CSFs of the configurations of P only (`acfs` builds them from the
  configuration list). Hamiltonian: `so2 ss` (and `mvd` for the absolute
  position of configurations of different 4s/3d occupation).
- Gives: the list of levels, J structure, g_J, LS composition, the order of
  terms. Term spreads too wide (§1).
- Benchmark, Cr IV 3d³ (Sapporo-QZP-diffuse, `cahf` average, `so2 ss`, 19
  NIST levels) **[measured 2026-11-22]**: fine structure within 1 % (⁴F:
  235, 553, 944 vs 237, 556, 946 cm⁻¹); term centroids 1.14–1.27 times the
  measured distance from ⁴F (rms 6 200, max 11 850 cm⁻¹); the level order is
  not the measured one (²H falls among ²P and below ²D). One factor
  s = 0.82 on all term positions leaves rms 690 cm⁻¹ for the terms and rms
  600, max 1 400 cm⁻¹ for the levels.
- Benchmarks V III (3d³ + 3d²4s) and Fe III (3d⁶ + 3d⁵4s) **[measured
  2026-11-22, benchmarks/results.md]**: term spreads 1.2–1.4 times too wide,
  term rms 6 000–7 400 cm⁻¹, several near terms swapped (Fe III: ⁷S of 3d⁵4s
  below a ³P). With orbitals averaged over 3d³ only, 3d²4s came out
  15 500 cm⁻¹ too high; averaged over both configurations, 1 160 cm⁻¹ (240
  with `mvd`): **always average over every configuration of P**.
- Terms that a pure dᴺ configuration makes degenerate in Racah's B, C (²P
  and ²H of d³: equal to 10⁻¹² Eh here) stay degenerate at level 0 whatever
  the orbitals; their measured separation (1 740 cm⁻¹ in Cr IV) comes from
  configuration interaction (Trees α, three-body terms). Their order needs
  level 1, or the J values and g_J.
- Good for: identification by J pattern and g_J; which term a level belongs
  to when the terms are well separated; predicting the number of levels.
- Not good for: close-lying terms of the same J; absolute positions of
  configurations relative to each other (3dᴺ vs 3dᴺ⁻¹4s errors of order
  10⁴ cm⁻¹ in the tests of this skill).
- A practical correction: scale the computed term energies inside each
  configuration by one factor to a few certainly identified levels, then
  identify the rest. In Cr IV this brings the levels to rms 600 cm⁻¹
  (above). Whether to scale is the user's choice (`identification.md`
  step 3).

### Level 1 — the essential correlation (LS terms: seconds to minutes; 10³–10⁵ CSFs)

The space found necessary in the `heff/` work (the "Q1_rule" space, 0.6–2 % of the
large space) **[measured, for 3dᴺ ground configurations]**:

1. the n = 3 complex: every distribution of the 3s, 3p, 3d electrons over
   3s, 3p, 3d with up to 3–4 holes in 3s3p (3s→3d, 3p²→3d², …);
2. single excitations 3p→f (the tight f);
3. all single excitations 3d→virtual (s, d, g; i if present);
4. double excitations 3d²→v² with both electrons into the same l.

With several configurations in P (3dᴺ and 3dᴺ⁻¹4s), apply the same rules to
each reference, with 3d and 4s as valence: 3s3p holes, 3p→f, one valence
electron → virtual s, d, g, two valence electrons → a pair of one l.

In the `heff/` work this space was diagonalized exactly and the rest of the large
space added in second order (partially dressed H_eff). With `acfs` the
direct CI in this space is what is available. Results **[measured
2026-11-22]** (LS terms with `acfs ... noso ls`; seconds to two minutes on
two cores):

| ion | CSFs | term rms (max), cm⁻¹ | term order |
|---|---|---|---|
| Cr IV 3d³ | 5 412 | 928 (1 399); ratios 0.995–1.07 | all right |
| V III 3d³ + 3d²4s | 9 090 | 1 567 (2 919) | all 15 right |
| Fe III 3d⁶ + 3d⁵4s (≤ 2 holes, 4 virtuals per l in the doubles) | 92 626 | 1 837 (2 667) | one term late |

- For d⁶ the doubles must reach several virtuals of each l: with 1, 2, 3, 4
  virtuals per l the ⁷S of 3d⁵4s moved −5 900, −3 800, −300, +300 cm⁻¹ from
  its measured position. The relative position of configurations of
  different 4s occupation is the least certain quantity (10³–10⁴ cm⁻¹);
  fit one shift per configuration to a level identified by J and g_J (e.g.
  the high-spin ⁷S of 3d⁵4s) when positions matter.
- Up to 4 holes in 3s3p made the d⁶ space too large for a laptop (CSF
  generation alone > 3 min); 2 holes were used.
- Fine structure at level 1 (`so2 ss`) costs much more than `ls`: Cr IV,
  5 412 CSFs, 108 s on a 4-core Mac (Intel, OpenMP), > 150 s on two cores.
  Result **[measured 2026-11-23]**: all 19 levels rms 822 (max 1 470) cm⁻¹,
  two levels out of order (²P/²D J = 3/2, strongly mixed: leading weights
  0.61); the ⁴F splittings came out 6 % too large (251, 590, 1 004 vs 237,
  556, 946), worse than level 0 (1 %). The cheap combination "level-1 term
  position + level-0 splitting inside the term" gave rms 799 (max 1 430),
  also two levels out of order: as good as the full run for Cr IV. Use the
  full run when two terms of the same J lie within a few hundred cm⁻¹ (their
  mixing is only in the full run).
- Odd configurations: V III 3d²4p **[measured 2026-11-22]**, one orbital set
  averaged over 3d³, 3d²4s and 3d²4p; level 1 from the reference 3d²4p with
  3d and 4p as valence (4p → virtual p, f; pairs into one l); 13 143 CSFs,
  `ls` 11 s. Odd terms: spread about the lowest rms 541 (max 1 183) cm⁻¹
  (level 0: 2 935), configuration as a whole 1 670 cm⁻¹ low; all 33 terms
  of the three configurations rms 1 367 (max 2 060) cm⁻¹; within each parity
  the order is the measured one except one pair 440 cm⁻¹ apart.

- I–II spectra with 3dᴺ⁻²4s²: Ti II (3d²4s, 3d³, 3d4s², 16 terms below
  33 000 cm⁻¹) **[measured 2026-11-23]**. Level 0: rms 9 794 (max 20 675);
  3d³ 10 200 and 3d4s² 12 900 cm⁻¹ too high relative to 3d²4s. Level 1
  (three references, 10 058 CSFs, 8 s): rms 2 180 (max 3 656); spreads
  within each configuration rms 1 000–1 150; 3d³ +2 400 and 3d4s² +3 600
  relative to 3d²4s; order right except one term in a 1 200 cm⁻¹ wide
  group of five. In such dense groups identify by J and g_J, not position.
- E1 transitions (`acfs trans`), V III level 0: 867 E1 lines; for the 389
  with f > 10⁻³ the velocity/length ratio of f has median 1.36 (10–90 %:
  0.77–2.35) **[measured]**. At level 0 use the length form and take
  A and gf as relative intensities only (a factor of about 2).

### Level 2 — research level (cluster; not for a laptop)

Larger spaces (the RAS spaces of the `heff/` work, 3–5 × 10⁵ CSFs, with
effective Hamiltonians) are not part of this skill. If level 1 is not
enough, say so and refer the user to the developers
(`beyond_standard.md`).

### Sizes and time

Count the CSFs before running (`acfs ... info`, or `atinpgen` counts) and
tell the user when a run will exceed about 30 minutes or a few GB. On a
laptop with `acfs`: ~10⁴ CSFs per block runs in minutes (Fe²⁺ 12 436 CSF in
50 s on the development machine with ATOMCI2 e8fb275) **[measured]**;
`so2 ss` is most of the time; `oo` is slow, use it only if needed.

## 5. Running (the standard flow)

1. Basis file for the element (§2; `bse2atomci` for an element not in `heff/basis/`).
2. `cahf` for the orbitals of the configurations of P (§3).
3. `atomci_id tape`: writes the ATOMCI deck (core 1s 2s 2p, open 3s 3p 3d, every other basis
   function a virtual), puts the `cahf` orbitals in (`&BASVC`), runs the Fortran `atomci` (steps AI,
   WF, TR, EX → `fort.15` tape, `fort.16` integrals, `fort.18` basis, `fort.21` MO coefficients) and
   `nfte_dump` (the orbital positions for `acfs`).
4. `atomci_id configs`: the configuration lists of level 0 and level 1 (§4), CSF counts, the time
   estimate.
5. `atomci_id run`: `acfs` with `noso ls` (LS terms) and `so2 ss` (levels, g_J); `--fine`, `--e1` as
   needed. The raw `acfs` outputs stay in the run directory; read the JSON files.

The same steps by hand (decks from `atinpgen`, `acfs - fort.15 fort.16 fort.18 fort.21 cfg NLEV so2 ss`)
are possible, but only `atomci_id` is covered by the benchmarks. A CSF list from `atinpgen` with more
than 20 virtual orbitals in one symmetry needs ATOMCI2 1.1.1 or later (earlier versions leave orbitals
out without an error); more than 40 in one symmetry are beyond the format (`atinpgen` stops with an
`IndexError`). In a configuration list written by hand, a line that excites an electron out of a closed
shell of the tape must list that shell, and `position*0` when it is empty (`docs/C_SPIN_MANUAL.md`,
section 3); a shell left out is added full. From 1.1.2 `acfs` stops at such a line; earlier versions ran
the CI as if the line were not there. `atomci_id` never empties the closed shells (1s, 2s, 2p).

## 6. Checks before an identification is reported

- **One step up**: repeat with the next level (or the next larger space, or
  the basis with diffuse functions). An assignment that changes is reported as
  uncertain.
- **Orbitals**: an assignment that changes between the `cahf` average and a
  different reasonable average (other weights, or adding a nearby
  configuration) is uncertain.
- **Pattern, not position**: compare spacings within a term (J structure,
  Landé interval rule deviations), g_J, and the ordering, before absolute
  positions. A match by position alone within the expected error of §4 is a
  candidate, not an identification.
- **Completeness**: every computed level in the measured range must be either
  matched or explained (not observed, or outside the data). Two measured
  levels matched to one computed level is a failure.
- Report for each level: the computed position, its expected error (from the
  level and §7), the leading LS components with weights, g_J (computed vs
  measured if available), and a confidence (certain / probable / uncertain /
  cannot distinguish between …).

## 7. Calibration

The calibration runs and the blind tests of this skill are in `../benchmarks/results.md`; what the test
agents asked and what changed because of it is in `../benchmarks/agent_questions.md`. Not tested yet: a
neutral spectrum (4p and 4s² larger, mixing strongest); d⁵–d⁷ ions as blind tests (calibrated only:
Fe III level 1); agents other than Claude Code.

## 8. Pitfalls met in this project

- Fortran ATOMCI prints total energies above 999 Eh as `****` in the 7-digit
  field; read the 6-digit column next to it (Cr and heavier).
- `acfs` `dav=`: state it explicitly (the default differed between versions
  of the documents).
- A virtual s close in energy to a P configuration can act as an intruder
  (V²⁺ 3d²11s in second order) **[measured]**: check the composition of the
  states before trusting them.
- The leading LS label of a strongly mixed level is not an identification;
  report the weights.
- Labels: NIST writes seniority and parentage in its own convention (e.g.
  `a ²D`, `²D2`); map by composition, not by string.
- `acfs ... ls` labels a term by its LS only, without parity: with even and
  odd configurations in one run, ²D of 3d³ and ²D° of 3d²4p appear in one
  list. Run the parities separately (same tape and integrals, so the
  energies share one zero).
- Electron counts: the tape only supplies the orbital list and the integral
  addresses; `acfs` builds the CSFs from its own configuration list, so one
  tape serves ions of any charge with the same basis layout.
