#!/usr/bin/env python3
"""Match measured levels to ATOMCI2 level-1 results (output of `atomci_id run --level 1 [--fine]`).

usage:
  match_levels.py LEVELS LEVEL1_JSON --anchors ANCHORS_JSON [--mode fine|ls] [--level0 LEVEL0_JSON]
                  [--fix FIX_TXT] [--out MATCH_CSV] [--window 15000] [--comp-window 2500]

LEVELS        measured levels, one per line: "energy J parity" (parity e or o); '#' starts a comment.
LEVEL1_JSON   run/level1.json. Mode fine uses its fine-structure levels (run with --fine);
              mode ls uses the LS terms plus the level-0 fine-structure offsets (needs --level0).
ANCHORS_JSON  the measured groups that fix one shift per configuration (see references/matching.md):
                {"3d4":     {"term": "5D", "levels": [[0.00, 0], [62.22, 1], [183.16, 2]]},
                 "3d3 4s1": {"term": "5F", "levels": [[49492.46, 1], [49628.25, 2]]},
                 "_follow": {"3d2 4s2": "3d3 4s1"}}
              Keys are configuration labels as level1.json writes them ("3d3 4s1"; "3d3 4s" is accepted).
              "_follow" gives a configuration without anchor the shift of another one.
FIX_TXT       optional forced assignments, one per line: "energy config term k" (spaces in config as '_').

Output: a table on stdout (shifts, sd, scaled fit, every level with its competitors, unused computed
levels in range), MATCH_CSV with one row per measured level, and MATCH_CSV.shifts.json.
Columns of MATCH_CSV: energy,J,parity,id,cfg,term,k,pred,delta,w,g,wcfg,comp
  id     index of the computed level (unique within one run)
  pred   computed position + shift of its configuration; delta = energy - pred
  w      leading LS weight; g = g_J (fine mode); wcfg = weight of the leading configuration
  comp   other computed levels of the same parity and J within --comp-window of the measured level,
         ';'-separated, each "id|cfg|term|k|pred|g|w"
"""
import argparse, collections, json, os, re, sys

for p in os.environ.get('PYLIB', '').split(os.pathsep):
    if p:
        sys.path.insert(0, p)
import numpy as np
from scipy.optimize import linear_sum_assignment


def lsname(t):
    return (t or '?').replace('°', '').strip()


def norm(cfg):
    """'3d3 4s1' -> '3d3 4s' (label used in reports and answer files)."""
    return re.sub(r'([spdfghi])1(?=\s|$)', r'\1', cfg.strip())


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('levels')
    ap.add_argument('level1')
    ap.add_argument('--anchors', required=True)
    ap.add_argument('--mode', choices=['fine', 'ls'], default='fine')
    ap.add_argument('--level0')
    ap.add_argument('--fix')
    ap.add_argument('--out')
    ap.add_argument('--window', type=float, default=15000.0,
                    help='use computed levels up to the highest measured level + WINDOW (cm-1)')
    ap.add_argument('--comp-window', type=float, default=2500.0)
    a = ap.parse_args()

    meas = []          # (energy, J, odd, energy text, J text)
    for line in open(a.levels, encoding='utf-8'):
        s = line.split('#')[0].split()
        if not s:
            continue
        meas.append((float(s[0]), float(s[1]), s[2].lower().startswith('o'), s[0], s[1]))

    L1 = json.load(open(a.level1, encoding='utf-8'))
    preds = []
    if a.mode == 'ls':
        if not a.level0:
            sys.exit('mode ls needs --level0')
        L0 = json.load(open(a.level0, encoding='utf-8'))
        for p in L1['parities']:
            odd = p['odd']
            cnt = collections.Counter()
            roots = {}
            for t in p['terms']:
                cf = {k: v for k, v in t['configurations'].items() if k != 'other'}
                if not cf:
                    continue
                c = max(cf, key=cf.get)
                if cf[c] < 0.3:
                    continue
                key = (c, lsname(t['term']))
                cnt[key] += 1
                roots[key + (cnt[key],)] = (t['energy'], cf[c], t.get('weight'))
            for c0 in L0['configurations']:
                if c0['odd'] != odd:
                    continue
                c = c0['label']
                tc = collections.Counter()
                t0 = []
                for t in sorted(c0['terms'], key=lambda x: x['energy']):
                    tc[lsname(t['term'])] += 1
                    t0.append((lsname(t['term']), tc[lsname(t['term'])], t['energy']))
                for lv in c0['levels']:
                    ls = lsname(lv['term'])
                    cands = [t for t in t0 if t[0] == ls]
                    if not cands:
                        continue
                    tt = min(cands, key=lambda t: abs(t[2] - lv['energy']))
                    r = roots.get((c, ls, tt[1]))
                    if r is None:
                        continue
                    preds.append(dict(odd=odd, J=float(lv['J']), e=r[0] + lv['energy'] - tt[2], cfg=c, term=ls,
                                      k=tt[1], w=lv.get('weight'), g=lv.get('g'), wcfg=r[1]))
    else:
        roots = collections.defaultdict(list)
        for p in L1['parities']:
            for t in p.get('terms', []):
                cf = {k: v for k, v in t['configurations'].items() if k != 'other'}
                if cf and max(cf.values()) >= 0.3:
                    roots[(p['odd'], max(cf, key=cf.get), lsname(t['term']))].append(t['energy'])
        nlev = 0
        for p in L1['parities']:
            for lv in p.get('levels', []):
                nlev += 1
                cf = {k: v for k, v in (lv.get('configurations') or {}).items() if k != 'other'}
                c = lv.get('configuration') or (max(cf, key=cf.get) if cf else '?')
                t = lsname(lv.get('term'))
                rr = sorted(roots.get((p['odd'], c, t), []))
                k = 1 + min(range(len(rr)), key=lambda i: abs(rr[i] - lv['energy'])) if rr else 0
                preds.append(dict(odd=p['odd'], J=float(lv['J']), e=lv['energy'], cfg=c, term=t, k=k,
                                  w=lv.get('weight'), g=lv.get('g'), wcfg=cf.get(c)))
        if nlev == 0:
            sys.exit('level1.json has no fine-structure levels: run atomci_id run --level 1 --fine, or use --mode ls')
    for i, q in enumerate(preds):
        q['id'] = i

    cfgs = sorted(set(q['cfg'] for q in preds))
    cmap = {norm(c): c for c in cfgs}
    anchors = json.load(open(a.anchors, encoding='utf-8'))
    follow = {cmap.get(norm(k), k): cmap.get(norm(v), v) for k, v in anchors.pop('_follow', {}).items()}
    shift = {}
    for c, spec in anchors.items():
        c = cmap.get(norm(c), c)
        d = []
        for e, J in spec['levels']:
            qs = [q for q in preds if q['cfg'] == c and q['term'] == lsname(spec['term']) and q['J'] == float(J)
                  and (a.mode == 'fine' or q['k'] == 1)]
            if qs:
                d.append(e - min(qs, key=lambda q: q['e'])['e'])
            else:
                print(f'warning: anchor {c} {spec["term"]} J={J} has no computed level', file=sys.stderr)
        if d:
            shift[c] = float(np.mean(d))
            print(f'anchor {norm(c):12s} {spec["term"]:4s} n={len(d)}  shift {shift[c]:+.0f}  '
                  f'spread {np.ptp(d):.0f}')
    for c, f in follow.items():
        if f in shift:
            shift[c] = shift[f]
    for c in cfgs:
        if c not in shift:
            shift[c] = float(np.mean(list(shift.values()))) if shift else 0.0
            print(f'warning: no anchor for {c}: mean shift {shift[c]:+.0f} used', file=sys.stderr)

    fixed = {}
    if a.fix:
        for line in open(a.fix, encoding='utf-8'):
            s = line.split('#')[0].split()
            if s:
                fixed[round(float(s[0]), 4)] = (s[1].replace('_', ' '), lsname(s[2]), int(s[3]))

    emax = {odd: max([m[0] for m in meas if m[2] == odd] or [0]) for odd in (False, True)}
    res = {}
    for odd in (False, True):
        for J in sorted(set(m[1] for m in meas if m[2] == odd)):
            M = [m for m in meas if m[2] == odd and m[1] == J]
            P = [q for q in preds if q['odd'] == odd and q['J'] == J and q['e'] + shift[q['cfg']] < emax[odd] + a.window]
            used = set()
            for m in list(M):
                f = fixed.get(round(m[0], 4))
                if f:
                    qq = [q for q in P if norm(q['cfg']) == norm(f[0]) and q['term'] == f[1] and q['k'] == f[2]]
                    if not qq:
                        print(f'warning: fixed {m[0]} {f} not found', file=sys.stderr)
                        continue
                    res[m[0]] = (qq[0], P)
                    used.add(qq[0]['id'])
                    M.remove(m)
            Pf = [q for q in P if q['id'] not in used]
            if not M:
                continue
            if len(Pf) < len(M):
                print(f'warning: parity {"o" if odd else "e"} J={J:g}: {len(M)} measured, only {len(Pf)} computed '
                      f'in range; raise --window or the number of roots', file=sys.stderr)
            if not Pf:
                continue
            C = np.array([[(m[0] - q['e'] - shift[q['cfg']]) ** 2 for q in Pf] for m in M])
            r, c = linear_sum_assignment(C)
            for i, j in zip(r, c):
                res[M[i][0]] = (Pf[j], P)

    by = collections.defaultdict(list)
    for e, (q, P) in res.items():
        by[q['cfg']].append((q['e'], e))
    print('shifts (measured = computed + shift):', {norm(c): round(shift[c]) for c in by})
    print('per configuration: shift only | scaled fit measured = a + s * computed')
    for c, pts in sorted(by.items()):
        x, y = np.array(pts).T
        d = y - x - shift[c]
        line = f'  {norm(c):14s} n={len(d):3d}  sd={np.std(d):6.0f}  max|d|={np.max(np.abs(d)):6.0f}'
        if len(pts) > 3:
            s, a0 = np.polyfit(x, y, 1)
            rr = y - (a0 + s * x)
            line += f'  | s={s:.4f}  rms={np.sqrt(np.mean(rr ** 2)):6.0f}  max={np.max(np.abs(rr)):6.0f}'
        print(line)

    def comps(e, q, P):
        cs = [x for x in P if x is not q and abs(x['e'] + shift[x['cfg']] - e) < a.comp_window]
        return sorted(cs, key=lambda x: abs(x['e'] + shift[x['cfg']] - e))

    def f3(v):
        return '' if v is None else f'{v:.3f}'

    print('\n   measured  J  p | config        term k |    pred  delta |   w     g   wcfg | competitors: cfg term k delta')
    rows = []
    for e, J, odd, et, jt in sorted(meas, key=lambda m: (m[2], m[0])):
        if e not in res:
            print(f'{e:11.2f} {jt:>2s}  {"o" if odd else "e"} | none')
            rows.append([et, jt, 'o' if odd else 'e'] + [''] * 10)
            continue
        q, P = res[e]
        pe = q['e'] + shift[q['cfg']]
        cs = comps(e, q, P)
        txt = '; '.join(f"{norm(x['cfg'])} {x['term']}{x['k']} {e - x['e'] - shift[x['cfg']]:+.0f}" for x in cs[:4])
        print(f"{e:11.2f} {jt:>2s}  {'o' if odd else 'e'} | {norm(q['cfg']):13s} {q['term']:4s} {q['k']} | "
              f"{pe:8.0f} {e - pe:+6.0f} | {f3(q['w']):>5s} {f3(q['g']):>5s} {f3(q['wcfg']):>5s} | {txt}")
        cstr = ';'.join(f"{x['id']}|{x['cfg']}|{x['term']}|{x['k']}|{x['e'] + shift[x['cfg']]:.0f}|{f3(x['g'])}|{f3(x['w'])}"
                        for x in cs)
        rows.append([et, jt, 'o' if odd else 'e', q['id'], q['cfg'], q['term'], q['k'], f'{pe:.0f}', f'{e - pe:.0f}',
                     f3(q['w']), f3(q['g']), f3(q['wcfg']), cstr])

    used = set(q['id'] for q, P in res.values())
    print('\ncomputed levels in the measured range without a measured partner (candidates for "unobserved"):')
    for q in sorted(preds, key=lambda q: (q['odd'], q['e'] + shift[q['cfg']])):
        pe = q['e'] + shift[q['cfg']]
        if q['id'] not in used and pe < emax[q['odd']] + 3000:
            print(f"  {'o' if q['odd'] else 'e'} J={q['J']:g} {norm(q['cfg'])} {q['term']}{q['k']} pred {pe:.0f} w={f3(q['w'])}")

    if a.out:
        with open(a.out, 'w', encoding='utf-8', newline='') as f:
            f.write('energy,J,parity,id,cfg,term,k,pred,delta,w,g,wcfg,comp\n')
            for r in rows:
                f.write(','.join(str(x) for x in r) + '\n')
        json.dump({norm(c): shift[c] for c in shift}, open(a.out + '.shifts.json', 'w'), indent=1)


if __name__ == '__main__':
    main()
