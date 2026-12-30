# What the agents asked the user in the end-to-end tests

A record of the questions fresh agents put to the user while following this skill, what the user
answered, and what changed in the skill or the tools because of it. Add to it after every test.

## Test 3: Ti III, macOS (2026-11-23)
- No questions about the calculation; two approvals to run outside the sandbox (git clone, pip).
- Change: install.md, "Agents in a sandbox" (clone and pip need approval; use a venv in the folder).

## Test 4: Mn IV, Debian (2026-11-23)
1. Anchors, configurations, g factors (one message, three questions, as SKILL.md §1).
   User: no anchors, configurations fine, no g factors.
2. Run `--fine`? Estimated 2.4 h; the agent had seen ~10x slower runs and said up to a day; it listed
   what `--fine` gives (mixing weights of ~15 levels) and does not give (better positions), and
   recommended skipping. User: skip.
   Changes: the slowdown was found and fixed (OPENBLAS_NUM_THREADS=1, roots per block, machine
   speed in the estimate).
- Not asked, but should have been: shift only or shift and scale (the agent fitted a scale).
  Change: identification.md step 3, the user chooses, with pros and cons.

## Test 5: V II, Debian (2026-11-23)
1. Anchors, as a multiple choice: none / "ground term only (0–339 cm⁻¹ is the ground term)" / list.
   User: none. Note: for V II the "ground term only" option already assumes a configuration
   (3d⁴ ⁵D and 3d³4s ⁵F lie 2 600 cm⁻¹ apart); options should not presume the configuration.
2. Configurations, with a proposal: even 3d⁴, 3d³4s, 3d²4s²; odd 3d³4p, 3d²4s4p. User: proposal.
   (3d²4s4p lies above the measured range; including it to show that is reasonable.)
3. Not asked: g factors (the measured file has no g column: the agent inferred it).
4. Run `--fine`? Even only, ~1 h (20 min to 3 h); odd would be ~6 h and the odd levels already match;
   recommended even only. The tool could not run one parity only.
   Changes: `run --fine-parity even|odd`; the configs estimate prints the likely range.
5. After a dropped ssh session (`claude --continue`): the agent checked what had finished and went
   on; the even `--fine` run had been killed and was rerun. Change: SKILL.md asks the agent to run
   long steps detached with a log, and to suggest tmux/screen to the user.
6. Not asked: shift only or shift and scale. The agent reported one shift per configuration only,
   which is the default when the choice is not asked; the rule says to ask: still to be enforced.
7. Reported, not asked: `heff/basis/v.bas` is TZP; the doctor's speed file was not saved in the
   sandbox; level-1 roots had to be labelled with its own scripts. All three fixed in the tools.

## Cr III with the frozen skill, agent with project knowledge (2026-12-29)
1. Configurations: 3d⁴, 3d³4s, 3d³4p proposed, with a check whether 3d²4s² falls into the range.
   No answer; the proposal was used and said so.
2. Not asked: anchors; shift only or shift and scale (the default, shift only, was announced).
3. The odd `--fine` was estimated at 31 min, just above the limit for asking. The agent had said that it
   would ask, then ran it without asking, with a 30 min time limit, because the even run had taken a third
   of its estimate (it took 20 min). By the rule it should have asked.

## Test 6: Cr III, ATOMCI2 1.2.0 (2026-12-30)
1. Anchors, and configurations with a proposal: even 3d⁴, 3d³4s, 3d²4s²; odd 3d³4p, 3d²4s4p (one message,
   before any calculation). User: no anchors; the proposal.
2. After level 1: run `--fine`? Even about 25 min, odd about 76 min, with the range; it said which groups
   need it. User: both parities. (Both together took 1 h 43 min, the estimate was 1 h 41 min.)
3. In the same message: shift only, or shift and scale. User: shift only, with the scaled fit beside it.
- No change was needed because of the questions. The agent had to write its own matching script; the
  scripts of 1.2.1 come from it.
