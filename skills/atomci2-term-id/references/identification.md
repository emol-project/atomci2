# The identification procedure

Tested 2026-11-23 on Ti II (three overlapping configurations, 37 levels): a
fresh agent following these steps with level-0 and level-1 output and
unlabelled measured levels assigned 35 of 37 correctly; all its "certain"
(11) and "probable" (22) assignments were right; the two wrong ones were
flagged "uncertain" with the right answer as the alternative.

## Steps

1. **Terms from the measured levels.** Group the measured levels of one
   parity into candidate terms: a term ^{2S+1}L has the J values |L−S| … L+S,
   and its levels usually lie within a few hundred cm⁻¹ (3d ions). Count the
   J values in each energy region and match them to sums of terms (e.g. a
   group with J = ½, ½, ½, 3/2 ×4, 5/2 ×3, 7/2, 9/2 is ²D + ²G + 2·⁴P + ²P).
   The number of terms must equal the number the configurations give in that
   range (level-0 lists).
2. **Configuration of each term from the level-0 pattern, not position.**
   Level 0 computes each configuration separately. Its fine structure was
   within about 1 % for the 3dᴺ terms of Cr IV; for the 3dᴺ⁻¹4p terms of
   V III the measured splittings were about 1.16 times the level-0 ones. Compare the intervals within a term: their ratios
   (Landé rule or not), regular or inverted, and the size of the splitting.
   Two terms of the same LS from different configurations usually differ
   clearly (e.g. a nearly degenerate inverted ²G versus a regular one; the
   one-electron d splitting of 3d4s² versus a 3d³ ²D). Use g_J if measured.
3. **Order and spacing from level 1.** Level 1 gives the LS terms of all
   configurations of one parity together; each root carries the weights of
   the reference configurations in its eigenvector (`level1.json`,
   `configurations`; the leading one in `level1.txt`). Use them to label
   the roots, not the order alone; a root with two references of weight
   above ~0.15 is a configuration mixture. Then compare positions after one
   shift per configuration (fitted to the certain levels). Expected
   agreement: about 10³ cm⁻¹ within a configuration; configurations
   relative to each other worse.
   **Configuration labels between overlapping configurations** (3dᴺ and
   3dᴺ⁻¹4s of singly charged and neutral ions): when two terms of the same
   LS (and J) from different configurations lie closer than about twice
   the residual spread of the fit (the sd of measured − computed per
   configuration), their configuration labels are "uncertain", even when
   each root is fairly pure: the error is in the relative position of the
   configurations, which one shift does not fix. (V II: six "probable"
   labels in such pairs were swapped against NIST; the spreads were
   1 300–1 600 cm⁻¹ and the pairs 1 000–2 300 cm⁻¹ apart.)
   **Shift only, or shift and scale? Ask the user** (once, when the first
   level-1 comparison is in hand; this is a choice of how to compare, which
   the user should own). Put it plainly, with the numbers of this ion:
   - *Shift only* (one offset per configuration): the computed spacings are
     tested as they are; nothing can be fitted away. Cost: level-1 term
     spreads are still a few % too wide (benchmarks: 2–4 % at level 1,
     14–38 % at level 0), so residuals grow with distance from the anchor
     and far terms can look misplaced.
   - *Shift and scale* (offset and factor per configuration): removes that
     systematic over-wide spread, which has a physical cause (correlation
     missing from the computed Slater integrals; semi-empirical work scales
     them likewise). Costs: one more fitted number per configuration; with
     few assigned levels it can fit anything; fitted to one's own tentative
     assignments it is circular; a single factor only approximates F², F⁴,
     G^k scaling differently; applied to whole levels it also shrinks the
     fine structure, which level 0 gives to about 1 % for 3dᴺ terms (about 15 %
     too small for 3dᴺ⁻¹4p in V III).
   Recommend what the data support, then let the user decide: e.g. "scale
   is reasonable here (17–49 levels per configuration, fitted factors
   0.96–0.98, as expected)" or "too few levels in 3d³4s for a scale". If
   scaling is chosen: fit it to the certain levels first, apply it to the
   LS term positions and keep the level-0 fine structure, report the fitted
   factors (a factor outside about 0.93–1.00 at level 1 points to a wrong
   assignment), and give the rms both ways. A level whose assignment
   changes between the two is uncertain. If the user is not there to ask,
   use shift only and report the scaled comparison beside it.
4. **Mixing.** Levels of the same J and parity closer than about the
   spin-orbit splittings (a few hundred cm⁻¹ in 3d ions) mix; their labels
   can be swapped. Mark them "uncertain" and give the alternative, or run
   level 1 with `--fine` and use the leading weights.
5. **Completeness.** Every measured level assigned; no computed term used
   twice; every computed term in the range either matched or reported as not
   observed (with its predicted position and J pattern). Check `missing` in
   `level1.json` first: a level that the calculation did not return is not an
   unobserved level.
6. **Confidence.** certain: unique J pattern and consistent fine structure
   and position; probable: pattern consistent, position within the expected
   error, no competitor; uncertain: a competitor of the same J within the
   mixing distance or the expected error. State the alternative for every
   uncertain level.
   **A pair of levels of the same J and parity is "uncertain", not
   "probable", when any of these holds**: the leading LS weight is below
   0.8 in any calculation (level 1 `--fine`, either orbital set); the order
   of the two labels differs between level 0 and level 1, or between two
   orbital sets; the two levels are closer than the spin-orbit splitting of
   the terms. Such levels are mixtures, and published labels of them follow
   a convention (often the leading component of a fit), which a calculation
   reproduces only by chance. Say so, give g_J of both labels, and name the
   measurement (Zeeman g) that decides. When three or more terms of one J
   mix (a group of levels of the same J within a few hundred cm⁻¹), name
   every other candidate term as the alternative, not only the nearest one
   (Mn IV 3d³4p, J = 1 of ³D°/⁵D°/⁵F°: two levels swapped, the alternative
   named the third term). (Ti III 3d4p ³F°/³D°, J = 2 and 3:
   the agent's two "probable" and two "uncertain" labels were all the
   reverse of NIST's; weights 0.57–0.89.)

## Lines (`run --e1`)

`lines0.json` lists the E1 lines between the level-0 levels of all reference configurations. Use it
in three ways:
- **Confirm odd-parity assignments**: each upper level decays mainly to a few lower terms (the
  strongest gf). A measured line list that shows those channels supports the assignment; a strong
  predicted channel that is missing in a range the user measured argues against it.
- **Separate mixed pairs**: two candidate labels of a mixed level often have different strongest
  decays; the measured relative intensities then decide better than positions.
- **When the user has lines but no levels**: shift the computed positions by configuration as usual,
  predict the strong lines (wavelength from the shifted levels, gf), and match them to the measured
  ones; then derive levels from the matched lines (Ritz combinations: a level is confirmed by two or
  more lines that give the same energy within the measurement error). Report which lines were used.
Positions carry the level-0 errors, so match patterns (which lines are strong, how they group by
multiplet), not single wavelengths. To compare with measured A or intensities, use the computed line
strength with the measured wavenumber: A = A_length × (σ_measured / σ_computed)³ (Ti III main
multiplets: within 10–50 % of NIST this way, against a 20 % systematic deficit as computed). Distrust
lines with f_velocity/f_length far from 1 (below 0.7 or above 1.5): they were the ones off by a
factor 3.

## Report (per level)

`energy | J | configuration | term | computed position (level 1, shifted) |
computed g_J (level 0 or 1) | leading LS weight | confidence | alternative`,
then a short paragraph on the hard cases and on what measurement would decide
them (g factor, a specific line).

Second test 2026-11-23 on V III (3d3, 3d2 4s, 3d2 4p; 77 levels) with the output of
`scripts/cahf/atomci_id.py`: 75/77 correct; certain 51/51, probable 22/22; the two wrong levels (a 2D/4D
pair of J = 5/2 only 17 cm⁻¹ apart in LS) were flagged uncertain with the right alternative.

Third test 2026-11-23 on Ti III, end to end: a fresh agent (Claude Code, macOS, sandboxed) given only
the request and the unlabelled levels cloned the repository, built and checked ATOMCI2 (`doctor --run`
ok), ran two orbital sets and `--fine`, and assigned 26 levels in about an hour: 22/26; certain 21/21,
probable 1/3, uncertain 0/2, all four misses the strongly mixed 3d4p ³F°/³D° pairs (J = 2, 3) with the
right label as the alternative. The rule on mixed pairs in step 6 comes from this test.

Fourth test 2026-11-23 on Mn IV, end to end on Debian 13 (89 levels of 3d⁴, 3d³4s, 3d³4p below
200 000 cm⁻¹, singlets unobserved): 87/89; certain 47/47, probable 25/25, uncertain 15/17. The two
misses are J = 1 levels of the 3d³4p ³D°/⁵D°/⁵F° group, flagged uncertain.

Fifth test 2026-11-23 on V II, end to end on Debian 13 (127 levels of 3d⁴, 3d³4s, 3d²4s², 3d³4p below
50 000 cm⁻¹): 101/127; certain 27/27, probable 41/47, uncertain 33/53. The misses are configuration
labels between 3d⁴ and 3d³4s terms of the same LS (14 levels; six marked probable) and mixed 3d³4p
pairs; 24 of 26 had the right alternative. Rule above (configuration labels) and the configuration
weights in level 1 come from this test.

Sixth test 2026-12-30 on Cr III, end to end with ATOMCI2 1.2.0 (166 levels of 3d⁴, 3d³4s, 3d³4p below
135 000 cm⁻¹): 157/166; certain 65/65, probable 58/58, uncertain 34/43, the nine misses mixed 3d³4p levels
with the right alternative. The same model without any calculation: 141, 146 and 139 of 166. So agreement
with what you remember is no evidence: base each label and its confidence on the calculation.
