# Matching computed levels to measured ones

This is the step after the calculation: turning `level1.json` into an identification of every measured
level, with a confidence and alternatives. Follow it in order. The scripts are in `scripts/`; they
read only the JSON files written by `atomci_id run` and never change them. A worked case with stored
inputs and expected results is in `benchmarks/matching_cr3/`.

## 0. What you need

- `levels.txt` with one measured level per line: `energy J parity` (parity `e` or `o`).
- The main run with `--fine` for both parities: `atomci_id run --dir run --level 1 --fine`
  (it writes `level0.json` and `level1.json`; the `levels` list in `level1.json` is what is matched).
- A second orbital set, run to level 1 without `--fine` (section 2).
- Python with numpy and scipy. If scipy is not installed system-wide, put its directory in `PYLIB`
  (`PYLIB=/path/to/pylib python3 scripts/match_levels.py ...`).

## 1. Plan the runs (time and queue)

- `--fine` is the long step. Measured on 2 cores (Cr III): odd parity with 353 configurations /
  69 000 CSFs took 1 h 45 min; the LS-only level-1 run of both parities took 4.5 min. Start `--fine`
  early and do the second orbital set and the anchors while it runs.
- If jobs run one at a time in a queue, queue the matching job right behind the `--fine` job so it
  starts as soon as the run finishes. Check progress rarely (the run writes one dump file per J
  block; the blocks of high J are fast).

## 2. Second orbital set (orbital check)

Make a second `cahf` average over fewer configurations, only those that hold measured levels
(for example drop 3d2 4s2 and 3d2 4s 4p when they lie above the measured range). Run
`atomci_id tape`, `configs` and `run --level 1` (no `--fine`) in another directory, then match it
in LS mode (section 4). Levels whose label changes between the two sets are uncertain.

## 3. Choose the anchors

One shift per configuration is fitted to a group of measured levels whose identity is certain:
levels the user gives as identified, or a group whose identity follows from the J values alone,
before any calculation is compared:

- Take the term with the highest multiplicity and a J range no other term near it has. Usually
  this is the ground term for the 3dN-type configuration, the high-spin term (for example 5F of
  3d3 4s) for the 3dN-1 4s configuration, and the high-spin, high-L term (for example 5G of 3d3 4p)
  for the 3dN-1 4p configuration.
- All J of the term must be measured, and the intervals must agree with level 0 within about 15 %.
- Write `anchors.json` (`scripts/example_anchors.json` is the Cr III case):

```json
{"3d4":     {"term": "5D", "levels": [[0.00, 0], [62.22, 1], [183.16, 2], [356.55, 3], [576.08, 4]]},
 "3d3 4s1": {"term": "5F", "levels": [[49492.46, 1], [49628.25, 2], [49828.91, 3], [50091.17, 4], [50410.06, 5]]},
 "3d3 4p1": {"term": "5G", "levels": [[93766.21, 2], [94029.99, 3], [94376.29, 4], [94801.70, 5], [95306.09, 6]]},
 "_follow": {"3d2 4s2": "3d3 4s1", "3d2 4s1 4p1": "3d3 4p1"}}
```

`_follow` gives configurations without anchors the shift of a related one. `match_levels.py`
prints each shift and the spread of the anchor levels around it. A spread of more than about 200
cm-1 means the anchor group is wrong or contains a misidentified J.

Do not take anchors (or anything else) from remembered published identifications; anchors the user
gives are fine (SKILL.md §1).

## 4. Match

```
python3 scripts/match_levels.py levels.txt run/level1.json  --anchors anchors.json --out m.csv  > m.txt
python3 scripts/match_levels.py levels.txt run2/level1.json --anchors anchors.json --mode ls \
        --level0 run2/level0.json --out m2.csv > m2.txt
```

The matching is optimal per (parity, J) on the shifted positions. `m.txt` shows:

- the shifts;
- sd per configuration for the shift-only comparison, and beside it the scaled fit
  (measured = a + s × computed): report both;
- every level with its weight, g_J, configuration weight and the competitors of the same J;
- the computed levels in range without a measured partner (the "unobserved" list of the report).

Warnings to read:
- `no anchor for ?`: some computed levels have no leading configuration (weight of all
  configurations below 0.3). They are matched with the mean shift; this is harmless when they lie far
  above the measured range.
- `only N computed in range`: raise `--window` or the number of roots in the run.
- In the run log, `reference terms of level 0 not found ... raise --nlev`: some level-0 terms have no
  level-1 partner in the computed roots. That matters only if they lie inside the measured range;
  check the "unobserved" list and the top of the computed range.

## 5. Check and draft

```
python3 scripts/check_assign.py m.csv --other m2.csv --apply-swaps --out draft.txt > checks.txt
```

The checks are the heart of the identification. Position alone is not enough: in Cr III it
mislabelled four pairs of the same J.

1. **Offset consistency.** All J levels of one term carry the same calculation error, so their
   deltas (measured − computed) must agree. A level off by more than the sd from its partners is
   flagged.
2. **Interval rule.** Inside a term, every measured interval must have the sign of the computed one
   (regular or inverted as computed). For terms close to LS coupling, the Landé rule
   E(J) − E(J−1) ∝ J also holds (5F: 2:3:4:5). A sign violation almost always means a wrong label.
3. **Pair swaps.** For two levels of the same parity and J, the exchange of labels is proposed when
   it removes interval violations, or when it makes the offsets clearly more consistent without
   adding a violation. Swaps that add a violation are listed as rejected. Read every proposal: the
   two terms must look right afterwards (all J of each term with similar deltas and the right
   interval signs).
4. **Second orbital set.** Labels that differ between the two sets are listed (compared before the
   swaps); those levels are uncertain.

`draft.txt` has one line per level, `energy | configuration | term | confidence | alternatives`,
followed by notes (weight, g_J, deviation, the g_J of each alternative and the reasons).

## 6. Review the draft (your judgment)

The proposed confidences apply fixed rules (see `check_assign.py --help`). Review each level and
change what the rules cannot see:

- **certain**: complete or unique J pattern, leading weight ≥ 0.95, offsets consistent with the
  partners, no competitor that fits as well, and the same label in both orbital sets.
- **probable**: the label is the best fit, but something weakens it: weight 0.8–0.95, a single J of a
  multiplet, a competitor within about one sd, a deviation above one sd, or a region so dense that a
  larger calculation could reorder it.
- **uncertain**: weight < 0.8, a label that differs between the orbital sets, a swap, or a
  competitor that fits as well. Name every competing term as an alternative (all of them when
  three or more terms of one J mix).
- Configuration labels are uncertain when terms of the same LS and J from different configurations
  lie closer than about 2 sd, or when the configuration weight is below 0.8.
- For every uncertain pair, state the g_J of both candidates (they are in the notes). If they differ
  by 0.1 or more, a Zeeman measurement decides. If they are equal, say so and point to the E1 lines
  (`lines0.txt`) instead.
- In the Cr III case the fixed rules were more lenient than the review: 41 of the 58 levels that
  the review called probable came out certain. Expect to downgrade levels in dense regions.

Save the reviewed file as `final.txt` (same format; notes after `#` are ignored).

## 7. Answer and report

```
python3 scripts/make_answer.py levels.txt final.txt answer.csv
python3 scripts/make_table.py levels.txt final.txt m.csv run/level1.json > table.md
```

`make_answer.py` checks that every level is present once, the confidence words and the absence of
commas, and prints the counts per parity, configuration and confidence. **Copy these counts into the
report; never count by hand.** `make_table.py` writes the per-level table
(energy | J | p | configuration | term | computed | g_J | weight | confidence | alternatives with
their computed position and g_J).

The report contains:

- the method: basis, orbital averages, CSF counts, runs and times;
- the shifts and sd (shift only, with the scaled fit beside it);
- the anchors and why they are unique;
- each group of levels with the evidence (J pattern, intervals, offsets);
- every swap and why it was made;
- the orbital-set differences;
- the unobserved computed terms;
- the measurements that would settle the open cases;
- the per-level table.

## 8. Validation (Cr III, 168 levels)

The scripts were run on Cr III (71 even, 97 odd levels; ATOMCI2 1.2.0, level 1 with `--fine`;
`benchmarks/matching_cr3/`) with no forced assignments. They reproduced the label of every level of
the identification an agent had made and reviewed by hand from the same calculation:

- they found the four corrections the review had made by hand, one from offset consistency (a 3F/3P
  pair of 3d4) and three from the interval rule (5F/1G, 5D/3H and 5S/3F pairs);
- they rejected one swap, which would have inverted a 3D term.

The identification was later compared with the NIST labels (test 6 in `../benchmarks/results.md`): 157 of
166 agree, the 9 others were marked uncertain, and the 8 levels of the four corrections agree. The scripts
were written from this case and have not been tested on another ion.
