# Matching benchmark: Cr III (168 levels)

A worked case for `references/matching.md`, with everything needed to check the scripts and to repeat
the calculation.

## What is here

| file | content |
|---|---|
| `levels.txt` | 168 measured levels of Cr III (energy, J, parity): 71 even, 97 odd, 0–134 888 cm⁻¹; NIST ASD, labels removed |
| `levels.provenance.json` | source, citation and SHA-256 of `levels.txt` |
| `anchors.json` | the anchors: 3d⁴ ⁵D, 3d³4s ⁵F, 3d³4p ⁵G (identified by their J pattern alone) |
| `run/` | main calculation: `level0.json`, `level1.json` (level 1 with `--fine`, both parities), `run.json` |
| `run2/` | second orbital set: `level0.json`, `level1.json` (level 1, LS only), `run.json` |
| `expected/answer.csv` | the identification, reviewed by hand (configuration, term, confidence, alternatives) |
| `expected/draft.txt` | the draft that `check_assign.py --apply-swaps` writes from the stored outputs |
| `check.py` | runs the scripts and compares with `expected/` |

## Quick check of the scripts (seconds)

```sh
python3 check.py
```

Expected output:

- Shifts: 3d⁴ +44 768, 3d³4s +47 857, 3d³4p +51 149 cm⁻¹.
- sd, shift only: 622 / 509 / 498 cm⁻¹. Scaled fit: rms 455 / 346 / 354.
- Four swaps proposed and one rejected:
  - 43 304.53 / 43 441.99: offsets.
  - 49 768.65 / 50 091.17: interval rule.
  - 109 534.25 / 110 154.89: interval rule.
  - 112 399.84 / 113 357.04: interval rule.
  - 132 070.71 / 132 499.78: rejected.
- `labels differing from expected/answer.csv: 0 of 168`, exit code 0.

The confidences proposed by the rules are more lenient than the reviewed ones: 41 of the 58 reviewed
"probable" levels come out "certain". That is expected, and it is why matching.md §6 asks for a review.

## Repeating the calculation (about 2 h on 2 cores)

ATOMCI2 1.2.0 or later, basis `heff/basis/cr.bas` (Sapporo-QZP-2012-diffuse). The exact `atomci_id`
commands and options are in `run/run.json` and `run2/run.json`.

```sh
# orbital set A: average over all five configurations
cahf --basis cr.bas --z 24 --config "[Ar] 3d4" --config "[Ar] 3d3 4s1" --config "[Ar] 3d2 4s2" \
     --config "[Ar] 3d3 4p1" --config "[Ar] 3d2 4s1 4p1" --out cr2
atomci_id tape --z 24 --basis cr.bas --orbitals cr2 --dir run
atomci_id configs --dir run --config "[Ar] 3d4" --config "[Ar] 3d3 4s1" --config "[Ar] 3d2 4s2" \
     --config "[Ar] 3d3 4p1" --config "[Ar] 3d2 4s1 4p1"
atomci_id run --dir run --level 1 --e1
atomci_id run --dir run --level 1 --fine          # 1 h 45 min for the odd parity on 2 cores
# orbital set B: average over 3d4, 3d3 4s, 3d3 4p only; directory run2 (see run2/run.json)
cahf --basis cr.bas --z 24 --config "[Ar] 3d4" --config "[Ar] 3d3 4s1" --config "[Ar] 3d3 4p1" --out cr2b
```

Then run `python3 check.py run run2` with your directories. With the same version and options the
shifts and labels should be the same. Positions can differ by rounding, and labels can differ only
in the mixed pairs that `expected/answer.csv` marks uncertain.

Level 1 has 303 configurations / 29 157 CSFs (even) and 353 / 68 947 CSFs (odd).

## Source of the measured levels

`levels.txt` holds the energies, J and parities of the Cr III levels of the NIST Atomic Spectra
Database (A. Kramida, Yu. Ralchenko, J. Reader, and NIST ASD Team, https://physics.nist.gov/asd,
doi:10.18434/T4W30F), without the NIST configuration and term labels; `levels.provenance.json` has
the details. Cite the ASD and the original sources it gives for Cr III when you use these data. The
NIST table is public and may be in a model's training data, so a test with these levels is not blind
in that sense (see `../results.md`).

## What the expected identification is, and is not

`expected/answer.csv` is the identification an agent (Claude, Opus 5.5) made from this calculation
on 2026-12-30, without published identifications and without web access, and then reviewed level by
level. It was compared with the NIST labels only after it was final (test 6 in `../results.md`): of the
166 levels that have a NIST term, 157 agree in configuration and LS term; certain 65/65, probable 58/58,
uncertain 34/43. The file was not changed after the comparison, so it still has the 9 labels that differ
from NIST, all marked uncertain. It is not a list of the accepted labels of Cr III.

So this benchmark checks that the scripts and a repeated calculation reproduce that identification. It
does not test the scripts on new data: they were written from this case. The same model without any
calculation reaches 139 to 146 of the 166 levels (the control in `../results.md`), and Cr III is no longer
blind for an agent that has read the repository.

Counts (reviewed): even 3d⁴ 33, 3d³4s 38; odd 3d³4p 97; certain 65, probable 58, uncertain 45.
Computed in range but not observed: 3d⁴ ¹S (second), J = 0, near 86 600 cm⁻¹, and 3d³4p ¹S, J = 0,
near 112 500 cm⁻¹.
