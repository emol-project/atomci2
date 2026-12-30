# Beyond the standard range

`SKILL.md` §"Standard range" is what was tested; inside it, use `cahf` and `atomci_id` as they are.
This file is for requests outside it. Rules for every case here:

- Never edit the ATOMCI2 sources. Prefer the options of the tools; when a case needs a changed script or a
  hand-written deck or configuration list, keep the changed file in the work directory, say in the report
  exactly what differs from the standard calculation, and keep it under the user's eyes.
- Results outside the standard range are not "certain". Run a sensitivity check (two reasonable choices of
  the thing that is new: two CSF spaces, two orbital averages) and report the spread with the assignment.
- Tell the user before a calculation expected to run longer than about 30 minutes or to need more than a
  few GB of memory.

## Cases

**Two terms of one J within a few hundred cm⁻¹ (mixing).** `atomci_id.py run --level 1 --fine` (levels with
spin-orbit at level 1) and use the leading weights and g_J. If still within the mixing distance, report
both labels; a measured g factor decides.

**d⁵–d⁷ ions (Mn–Ni, 2+ and higher).** Level 1 grows fast: `configs --maxh 2 --kd 4` and check the count.
The configuration offsets are sensitive to `--kd` (Fe III ⁷S moved 6 000 cm⁻¹ between kd 4 and all):
run two values and report the spread of the offset. These ions are calibrated (Fe III), not
blind-tested: report no identification in them as "certain".

**Neutral atoms and singly charged ions with 4s² or Rydberg configurations (4d, 5s, 5p).** Untested.
The tape keeps every basis column as a virtual (5s = 12S, 4d = 11D), so `configs` accepts them, but the
Sapporo valence functions were fitted to neutral 3dᴺ⁻²4s² / 3dᴺ⁻¹4s and have no 4p or Rydberg functions;
the diffuse set is the minimum, more diffuse functions may be needed (guidelines §2). Average the orbitals
over all the configurations to be identified; compare two averages.

**Other references (3p⁵3dᴺ⁺¹, 3d ions with 3s holes) or a CSF space the rules A–D do not give.**
`atomci_id configs --add "[Ar] 3d3 5s1"` (repeatable) or `--add-file FILE` (one configuration per
line) adds configurations to level 1 of their parity; the tool lists what it added, and the report
must say so. Many single excitations (3dᴺ⁻¹5s, 3dᴺ⁻¹4d) are already in the level-1 space as
correlating configurations, on virtual orbitals that are not optimized for them: they do not give
Rydberg levels reliably. For those, the orbitals must be averaged over the Rydberg configuration too
(cahf), and the result is untested.

**Line intensities (E1).** `atomci_id run --e1` writes the level-0 E1 lines (`lines0.txt`,
`lines0.json`). Against measured A values (NIST class D; V III 30 lines, Ti III 31 lines) the level-0 A
values were within a factor 2 for 54 of 61; rescaled to the measured wavenumber, the main Ti III
multiplets agreed to 10 % (scatter 0.05 dex). The exceptions: a line to a strongly mixed level, and
Ti III 3d4s–4s4p (3 times too weak, flagged by f_velocity/f_length = 0.54). Use them for "strong / weak / forbidden" and for comparing lines of one
multiplet, and say they are ±50 % at best; lines to mixed levels can be off by much more. E1 at level 1 needs `acfs ... trans` on the level-1 list with spin-orbit (as `--fine`; much
slower): only for a few decisive lines, after telling the user the estimate.

**Positions better than 10³ cm⁻¹, isotope shifts, hyperfine structure.** Not this skill: research-grade
MR-CI and effective-Hamiltonian calculations (`heff/` of the repository). Say so and suggest contacting
the ATOMCI2 developers.

**ATSP orbitals, the α² hyperfine correction, two states on separate orbitals.** `acatsp`:
`appendix_acatsp.md`.

**4d, 5d, 4f elements.** Out of scope (Breit–Pauli is not enough; no tested basis and CSF rules). Say so.

## Recording what was learned

When a case here was handled and checked against measured levels, write a short note (system, what was
changed, the accuracy obtained) in the work directory and put it in the report to the user. Do not
write it into the skill files. The ATOMCI2 developers move confirmed cases into the standard range.
