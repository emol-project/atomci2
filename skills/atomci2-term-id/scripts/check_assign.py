#!/usr/bin/env python3
"""Check a match (match_levels.py output) and write a draft assignment with proposed confidences.

usage:
  check_assign.py MATCH_CSV [--other MATCH2_CSV] [--apply-swaps] [--out DRAFT_TXT]

Checks (see references/matching.md):
  1. Offset consistency: all J levels of one computed term (same parity, config, term, k) should have
     nearly the same delta. A level whose delta differs from the median of its partners by more than
     the configuration sd is flagged.
  2. Interval rule: inside one term, the measured interval between consecutive J must have the sign of
     the computed one (a term is regular or inverted as computed). Sign violations are flagged; ratios
     off by more than 50 % are listed for information.
  3. Pair swaps: for two measured levels of the same parity and J, the exchange of their computed
     partners is proposed when
       - it removes interval-rule sign violations and does not raise the offset cost more than 4x, or
       - it keeps the violations and lowers the summed squared offset deviation by more than half
         (when that deviation exceeds half the variance of the configuration) or to below a tenth.
     A swap that adds a violation is rejected. --apply-swaps applies the proposals in the draft.
  4. --other: a second match (other orbital set, or other level) of the same levels; every label
     that differs from the label before the swaps is reported and makes the level uncertain.

Proposed confidence (fixed rules only; the model that reviews the draft decides):
  uncertain  leading weight < 0.8, or the label differs in --other, or a competitor fits the offset
             pattern at least as well, or the level was swapped
  probable   a competitor fits within one sd, or weight < 0.95, or |deviation| > sd, or the term has
             an interval-rule sign violation, or the term is a multiplet with only this J measured
  certain    otherwise
DRAFT_TXT lines: "energy | configuration | term | confidence | alternatives  # notes"
"""
import argparse, collections, csv, re, statistics


def norm(cfg):
    return re.sub(r'([spdfghi])1(?=\s|$)', r'\1', cfg.strip())


def fnum(x):
    return float(x) if x not in ('', 'None', None) else None


def load(path):
    rows = []
    for r in csv.DictReader(open(path, encoding='utf-8')):
        r['E'] = float(r['energy'])
        if not r['id']:
            r['none'] = True
            rows.append(r)
            continue
        r['none'] = False
        r['pred'] = float(r['pred'])
        r['delta'] = float(r['delta'])
        r['w'], r['g'] = fnum(r['w']), fnum(r['g'])
        r['comps'] = []
        for c in filter(None, r['comp'].split(';')):
            i, cfg, term, k, pred, g, w = c.split('|')
            r['comps'].append(dict(id=i, cfg=cfg, term=term, k=k, pred=float(pred), g=fnum(g), w=fnum(w)))
        rows.append(r)
    return rows


def n_j(term):
    """number of J values of an LS term like '3D' (needs S, L): min(2S+1, 2L+1)."""
    m = re.match(r'(\d+)([SPDFGHIKLMNOQ])', term)
    if not m:
        return 1
    L = 'SPDFGHIKLMNOQ'.index(m.group(2))
    return min(int(m.group(1)), 2 * L + 1)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('match')
    ap.add_argument('--other')
    ap.add_argument('--apply-swaps', action='store_true')
    ap.add_argument('--out')
    a = ap.parse_args()

    rows = load(a.match)
    ok = [r for r in rows if not r['none']]
    cfgs = set(r['cfg'] for r in ok)
    sd = {c: (statistics.pstdev([r['delta'] for r in ok if r['cfg'] == c])
              if sum(r['cfg'] == c for r in ok) > 1 else 500.0) for c in cfgs}
    cmed = {c: statistics.median([r['delta'] for r in ok if r['cfg'] == c]) for c in cfgs}
    orig = {round(r['E'], 2): (norm(r['cfg']), r['term']) for r in ok}     # labels before any swap

    def gkey(parity, cfg, term, k):
        return (parity, cfg, term, str(k))

    def groups():
        g = collections.defaultdict(list)
        for r in ok:
            g[gkey(r['parity'], r['cfg'], r['term'], r['k'])].append(r)
        return g

    G = groups()

    def med(key, excl):
        v = [r['delta'] for r in G.get(key, []) if r['E'] not in excl]
        return statistics.median(v) if v else cmed.get(key[1], 0.0)

    def dev(E, pred, key, excl):
        return (E - pred) - med(key, excl)

    def viol(key, subst=None):
        """number of interval sign violations in a term; subst maps a measured energy to another."""
        subst = subst or {}
        pts = sorted((float(r['J']), subst.get(r['E'], r['E']), r['pred']) for r in G.get(key, []))
        n = 0
        for (j1, e1, p1), (j2, e2, p2) in zip(pts, pts[1:]):
            dm, dc = e2 - e1, p2 - p1
            if abs(dc) > 20 and abs(dm) > 5 and dm * dc < 0:
                n += 1
        return n

    def order(kv):
        return min(r['E'] for r in kv[1])

    print('1. offset consistency (|delta - median of the other J of the same term| > sd of the configuration)')
    for key, rs in sorted(G.items(), key=order):
        if len(rs) < 2:
            continue
        for r in rs:
            d = dev(r['E'], r['pred'], key, {r['E']})
            if abs(d) > sd[key[1]]:
                print(f"   {r['energy']:>10s} J={r['J']} {norm(key[1])} {key[2]}{key[3]}: delta {r['delta']:+.0f}, "
                      f"partners {med(key, {r['E']}):+.0f} -> deviation {d:+.0f} (sd {sd[key[1]]:.0f})")

    def interval_report(title):
        print(title)
        bad = set()
        for key, rs in sorted(G.items(), key=order):
            rs = sorted(rs, key=lambda r: float(r['J']))
            for x, y in zip(rs, rs[1:]):
                dm, dc = y['E'] - x['E'], y['pred'] - x['pred']
                if abs(dc) < 20:
                    continue
                if abs(dm) > 5 and dm * dc < 0:
                    print(f"   SIGN {norm(key[1])} {key[2]}{key[3]} J {x['J']}->{y['J']}: measured {dm:+.0f}, computed {dc:+.0f}")
                    bad.add(key)
                elif abs(dm / dc - 1) > 0.5:
                    print(f"   ratio {norm(key[1])} {key[2]}{key[3]} J {x['J']}->{y['J']}: measured {dm:+.0f}, computed {dc:+.0f}")
        return bad

    interval_report('2. interval rule, before swaps (SIGN = violation; ratio = off by more than 50 %)')

    print('3. proposed swaps (same parity and J)')
    swaps = []
    byJ = collections.defaultdict(list)
    for r in ok:
        byJ[(r['parity'], r['J'])].append(r)
    for rs in byJ.values():
        rs.sort(key=lambda r: r['E'])
        for i, A in enumerate(rs):
            for B in rs[i + 1:]:
                if B['id'] not in [c['id'] for c in A['comps']]:
                    continue
                kA = gkey(A['parity'], A['cfg'], A['term'], A['k'])
                kB = gkey(B['parity'], B['cfg'], B['term'], B['k'])
                if kA == kB:
                    continue
                ex = {A['E'], B['E']}
                now = dev(A['E'], A['pred'], kA, ex) ** 2 + dev(B['E'], B['pred'], kB, ex) ** 2
                sw = dev(A['E'], B['pred'], kB, ex) ** 2 + dev(B['E'], A['pred'], kA, ex) ** 2
                v0 = viol(kA) + viol(kB)
                v1 = viol(kA, {A['E']: B['E']}) + viol(kB, {B['E']: A['E']})
                s2 = sd[A['cfg']] ** 2
                strong = sw < 0.5 * now and (now > 0.5 * s2 or sw < 0.1 * now)
                txt = (f"{A['energy']} <-> {B['energy']} (J={A['J']}): {norm(A['cfg'])} {A['term']}{A['k']} / "
                       f"{norm(B['cfg'])} {B['term']}{B['k']}; rms offset deviation {(now / 2) ** 0.5:.0f} -> "
                       f"{(sw / 2) ** 0.5:.0f}, interval violations {v0} -> {v1}")
                if v1 < v0 and sw < 4 * now:
                    swaps.append((A, B))
                    print('   PROPOSED (interval rule)  ' + txt)
                elif v1 <= v0 and strong:
                    swaps.append((A, B))
                    print('   PROPOSED (offsets)        ' + txt)
                elif v1 > v0 and strong:
                    print('   rejected (adds violation) ' + txt)
    swapped = set()
    if a.apply_swaps:
        F = ('id', 'cfg', 'term', 'k', 'pred', 'w', 'g', 'wcfg')
        for A, B in swaps:
            if A['E'] in swapped or B['E'] in swapped:
                print(f"   not applied (level already swapped): {A['energy']} <-> {B['energy']}")
                continue
            va, vb = {f: A[f] for f in F}, {f: B[f] for f in F}
            A.update(vb)
            B.update(va)
            for r in (A, B):
                r['delta'] = r['E'] - r['pred']
            A['comps'] = [c for c in A['comps'] if c['id'] != A['id']] + [dict(
                id=va['id'], cfg=va['cfg'], term=va['term'], k=va['k'], pred=va['pred'], g=va['g'], w=va['w'])]
            B['comps'] = [c for c in B['comps'] if c['id'] != B['id']] + [dict(
                id=vb['id'], cfg=vb['cfg'], term=vb['term'], k=vb['k'], pred=vb['pred'], g=vb['g'], w=vb['w'])]
            swapped |= {A['E'], B['E']}
        G = groups()
        bad = interval_report('   interval rule after the swaps:')
    else:
        bad = set(k for k in G if viol(k))

    other = {}
    if a.other:
        for r in load(a.other):
            if not r['none']:
                other[round(r['E'], 2)] = (norm(r['cfg']), r['term'])
        print('4. labels that differ in', a.other)
        for r in ok:
            o = other.get(round(r['E'], 2))
            mine = orig[round(r['E'], 2)]
            if o and o != mine:
                print(f"   {r['energy']} J={r['J']}: {mine[0]} {mine[1]} here (before swaps), {o[0]} {o[1]} there")

    out = ['# energy | configuration | term | confidence | alternatives  # notes (draft from check_assign.py)']
    for r in rows:
        if r['none']:
            out.append(f"{r['energy']} | ? | ? | uncertain |  # no computed partner")
            continue
        k = gkey(r['parity'], r['cfg'], r['term'], r['k'])
        s = sd[r['cfg']]
        d0 = dev(r['E'], r['pred'], k, {r['E']})
        alts, best = [], None
        for c in r['comps']:
            kc = gkey(r['parity'], c['cfg'], c['term'], c['k'])
            dc = dev(r['E'], c['pred'], kc, {r['E']})
            if abs(dc) - abs(d0) < s:
                lab = f"{norm(c['cfg'])} {c['term']}"
                if lab != f"{norm(r['cfg'])} {r['term']}" and lab not in [x[0] for x in alts]:
                    alts.append((lab, c['g']))
                best = abs(dc) if best is None else min(best, abs(dc))
        notes = [f"w={r['w']:.2f}" if r['w'] is not None else 'w=?', f"g={r['g']}", f"dev={d0:+.0f}"]
        o = other.get(round(r['E'], 2))
        odiff = bool(o) and o != orig[round(r['E'], 2)]
        if odiff and o != (norm(r['cfg']), r['term']) and f'{o[0]} {o[1]}' not in [x[0] for x in alts]:
            alts.append((f'{o[0]} {o[1]}', None))
        lonely = len(G[k]) < 2 and n_j(r['term']) > 1
        if (r['w'] is not None and r['w'] < 0.8) or odiff or (best is not None and best <= abs(d0)) \
                or r['E'] in swapped:
            conf = 'uncertain'
        elif alts or (r['w'] is not None and r['w'] < 0.95) or abs(d0) > s or k in bad or lonely:
            conf = 'probable'
        else:
            conf = 'certain'
        for flag, label in ((r['E'] in swapped, 'swapped'), (odiff, 'other set differs'),
                            (k in bad, 'interval sign violation in term'), (lonely, 'only J of its term')):
            if flag:
                notes.append(label)
        notes += [f"alt g {x[0]}={x[1]}" for x in alts if x[1] is not None]
        out.append(f"{r['energy']} | {norm(r['cfg'])} | {r['term']} | {conf} | {';'.join(x[0] for x in alts)}  # "
                   + ', '.join(notes))
    if a.out:
        open(a.out, 'w', encoding='utf-8').write('\n'.join(out) + '\n')
    print('draft confidences:', dict(collections.Counter(l.split('|')[3].strip() for l in out[1:])))


if __name__ == '__main__':
    main()
