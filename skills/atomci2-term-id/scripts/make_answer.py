#!/usr/bin/env python3
"""Write the answer CSV from the reviewed assignment file, with checks.

usage: make_answer.py LEVELS FINAL_TXT OUT_CSV

LEVELS     the measured levels ("energy J parity"), in the order the answer must follow.
FINAL_TXT  lines "energy | configuration | term | confidence | alternatives" ('#' starts a comment;
           the draft of check_assign.py has this form). Alternatives are ';'-separated "config term".
OUT_CSV    header energy,J,parity,configuration,term,confidence,alternative. energy, J and parity are
           copied as text from LEVELS.
Checks: every level present exactly once, nothing extra, confidence in {certain, probable, uncertain},
no comma or quote in any field. Prints the counts per parity, configuration and confidence:
copy these numbers into the report, do not count by hand.
"""
import collections, sys

lev_f, fin_f, out_f = sys.argv[1:4]
levels = []
for line in open(lev_f, encoding='utf-8'):
    s = line.split('#')[0].split()
    if s:
        levels.append((s[0], s[1], s[2]))
fin = {}
dup = []
for line in open(fin_f, encoding='utf-8'):
    s = line.split('#')[0].strip()
    if not s:
        continue
    f = [x.strip() for x in s.split('|')]
    f += [''] * (5 - len(f))
    k = round(float(f[0]), 2)
    if k in fin:
        dup.append(f[0])
    fin[k] = f
err = []
rows = []
for e, J, p in levels:
    f = fin.pop(round(float(e), 2), None)
    if f is None:
        err.append(f'missing: {e}')
        continue
    if f[3] not in ('certain', 'probable', 'uncertain'):
        err.append(f'{e}: confidence "{f[3]}"')
    alt = ';'.join(x.strip() for x in f[4].split(';') if x.strip())
    vals = [e, J, p, f[1], f[2], f[3], alt]
    if any(',' in v or '"' in v for v in vals):
        err.append(f'{e}: comma or quote in a field')
    rows.append(vals)
err += [f'extra: {k}' for k in fin] + [f'duplicate: {d}' for d in dup]
with open(out_f, 'w', encoding='utf-8', newline='') as fo:
    fo.write('energy,J,parity,configuration,term,confidence,alternative\n')
    for v in rows:
        fo.write(','.join(v) + '\n')
print(f'{len(rows)} rows of {len(levels)} levels')
c = collections.Counter((v[2], v[3], v[5]) for v in rows)
for p in sorted(set(k[0] for k in c)):
    for cfg in sorted(set(k[1] for k in c if k[0] == p)):
        n = {conf: c[(p, cfg, conf)] for conf in ('certain', 'probable', 'uncertain')}
        print(f'  {p} {cfg:14s} total {sum(n.values()):4d}  ' + '  '.join(f'{k} {v}' for k, v in n.items()))
for p in sorted(set(k[0] for k in c)):
    n = {conf: sum(v for k, v in c.items() if k[0] == p and k[2] == conf) for conf in ('certain', 'probable', 'uncertain')}
    print(f'  {p} all            total {sum(n.values()):4d}  ' + '  '.join(f'{k} {v}' for k, v in n.items()))
if err:
    print('ERRORS:\n  ' + '\n  '.join(err))
    sys.exit(1)
