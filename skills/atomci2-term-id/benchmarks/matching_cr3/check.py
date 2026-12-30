#!/usr/bin/env python3
"""Run the matching scripts on the Cr III case and compare with the expected identification.

usage:
  python3 check.py                      # the stored outputs run/ and run2/ (a few seconds)
  python3 check.py RUN_DIR RUN2_DIR     # your own run of the same calculation (see README.md)

Writes its files to out/ and prints:
  - the shifts and sd per configuration (expected: README.md),
  - the swaps proposed by check_assign.py,
  - the labels (configuration + term) that differ from expected/answer.csv (expected: none
    with the stored outputs),
  - the proposed confidences against the reviewed ones of expected/answer.csv.
Exit code 0 when every label agrees, 1 otherwise. numpy and scipy are needed (PYLIB as for the scripts).
"""
import collections, csv, os, subprocess, sys

here = os.path.dirname(os.path.abspath(__file__))
scripts = os.path.join(here, '..', '..', 'scripts')
run = os.path.abspath(sys.argv[1]) if len(sys.argv) > 2 else os.path.join(here, 'run')
run2 = os.path.abspath(sys.argv[2]) if len(sys.argv) > 2 else os.path.join(here, 'run2')
out = os.path.join(here, 'out')
os.makedirs(out, exist_ok=True)
levels = os.path.join(here, 'levels.txt')
anchors = os.path.join(here, 'anchors.json')


def step(args, stdout_file):
    r = subprocess.run([sys.executable, os.path.join(scripts, args[0])] + args[1:], capture_output=True, text=True)
    open(os.path.join(out, stdout_file), 'w').write(r.stdout)
    if r.returncode:
        sys.exit(f'{args[0]} failed:\n{r.stderr}')
    return r.stdout


m = step(['match_levels.py', levels, os.path.join(run, 'level1.json'), '--anchors', anchors,
          '--out', os.path.join(out, 'm.csv')], 'm.txt')
step(['match_levels.py', levels, os.path.join(run2, 'level1.json'), '--anchors', anchors, '--mode', 'ls',
      '--level0', os.path.join(run2, 'level0.json'), '--out', os.path.join(out, 'm2.csv')], 'm2.txt')
c = step(['check_assign.py', os.path.join(out, 'm.csv'), '--other', os.path.join(out, 'm2.csv'), '--apply-swaps',
          '--out', os.path.join(out, 'draft.txt')], 'checks.txt')
step(['make_answer.py', levels, os.path.join(out, 'draft.txt'), os.path.join(out, 'answer_draft.csv')], 'counts.txt')

print('\n'.join(l for l in m.splitlines() if l.startswith(('shifts', '  3d'))))
print('\n'.join(l for l in c.splitlines() if 'PROPOSED' in l or 'rejected' in l))

exp = {round(float(r['energy']), 2): r for r in csv.DictReader(open(os.path.join(here, 'expected', 'answer.csv')))}
got = {round(float(r['energy']), 2): r for r in csv.DictReader(open(os.path.join(out, 'answer_draft.csv')))}
diff = [e for e in exp if (exp[e]['configuration'], exp[e]['term']) != (got[e]['configuration'], got[e]['term'])]
print(f'labels differing from expected/answer.csv: {len(diff)} of {len(exp)}')
for e in diff:
    print(f"  {exp[e]['energy']} J={exp[e]['J']}: expected {exp[e]['configuration']} {exp[e]['term']}, "
          f"got {got[e]['configuration']} {got[e]['term']}")
cc = collections.Counter((exp[e]['confidence'], got[e]['confidence']) for e in exp)
print('confidence, reviewed -> proposed by the rules:')
for (a, b), n in sorted(cc.items()):
    print(f'  {a:9s} -> {b:9s} {n}')
sys.exit(1 if diff else 0)
