#!/usr/bin/env python3
"""Per-level table (Markdown) for the report.

usage: make_table.py LEVELS FINAL_TXT MATCH_CSV LEVEL1_JSON > table.md

Columns: energy | J | p | configuration | term | computed | g_J | weight | confidence |
         alternatives (computed position, g_J)
The computed values of the assigned term come from MATCH_CSV when the label is the matched one, from
the measured level of the same parity and J that holds that label in the match (after a swap), or else
from the nearest computed level of that label in LEVEL1_JSON (shifted with MATCH_CSV.shifts.json).
"""
import csv, json, re, sys


def norm(cfg):
    return re.sub(r'([spdfghi])1(?=\s|$)', r'\1', cfg.strip())


def lsname(t):
    return (t or '?').replace('°', '').strip()


lev_f, fin_f, match_f, l1_f = sys.argv[1:5]
shift = json.load(open(match_f + '.shifts.json'))
L1 = json.load(open(l1_f, encoding='utf-8'))
comp = []
for p in L1['parities']:
    items = p.get('levels') or []
    for x in items:
        cf = {k: v for k, v in (x.get('configurations') or {}).items() if k != 'other'}
        c = norm(x.get('configuration') or (max(cf, key=cf.get) if cf else '?'))
        comp.append(dict(odd=p['odd'], J=float(x['J']), cfg=c, term=lsname(x.get('term')),
                         e=x['energy'] + shift.get(c, 0.0), g=x.get('g'), w=x.get('weight')))
meas = {}
for line in open(lev_f, encoding='utf-8'):
    s = line.split('#')[0].split()
    if s:
        meas[round(float(s[0]), 2)] = (s[1], s[2])
M = {round(float(r['energy']), 2): r for r in csv.DictReader(open(match_f, encoding='utf-8'))}


def near(odd, J, cfg, term, e, excl=None):
    c = [q for q in comp if q['odd'] == odd and q['J'] == J and q['cfg'] == cfg and q['term'] == term
         and (excl is None or abs(q['e'] - excl) > 0.5)]
    return min(c, key=lambda q: abs(q['e'] - e)) if c else None


def fg(v):
    return '-' if v in (None, '', 'None') else f'{float(v):.3f}'


print('| energy | J | p | configuration | term | computed | g_J | weight | confidence | alternatives (computed, g_J) |')
print('|---:|---:|:-:|---|---|---:|---:|---:|---|---|')
for line in open(fin_f, encoding='utf-8'):
    s = line.split('#')[0].strip()
    if not s:
        continue
    f = [x.strip() for x in s.split('|')] + [''] * 5
    e = round(float(f[0]), 2)
    J, p = meas[e]
    odd = p.startswith('o')
    r = M.get(e)
    pred = g = w = None
    if r and r['id'] and norm(r['cfg']) == f[1] and r['term'] == f[2]:
        pred, g, w = float(r['pred']), r['g'], r['w']
    else:
        holder = [x for x in M.values() if x['id'] and x['parity'] == p and x['J'] == J
                  and norm(x['cfg']) == f[1] and x['term'] == f[2]]
        if holder:
            h = min(holder, key=lambda x: abs(float(x['pred']) - e))
            pred, g, w = float(h['pred']), h['g'], h['w']
        else:
            q = near(odd, float(J), f[1], f[2], e)
            if q:
                pred, g, w = q['e'], q['g'], q['w']
    alts = []
    for alt in filter(None, (x.strip() for x in f[4].split(';'))):
        ac, at = ' '.join(alt.split()[:-1]), alt.split()[-1]
        q = near(odd, float(J), ac, at, e, excl=pred)
        alts.append(f"{alt} ({q['e']:.0f}, {fg(q['g'])})" if q else alt)
    ps = '-' if pred is None else f'{pred:.0f}'
    ws = '-' if w in (None, '', 'None') else f'{float(w):.2f}'
    print(f"| {f[0]} | {J} | {p} | {f[1]} | {f[2]} | {ps} | {fg(g)} | {ws} | {f[3]} | {'; '.join(alts)} |")
