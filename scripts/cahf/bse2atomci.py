#!/usr/bin/env python3
"""bse2atomci: convert a basis set in GAMESS-US format (as the Basis Set Exchange gives it) to ATOMCI's native
GTO format (the format of heff/basis/*.bas, read by GINPUT in src/cinewx.f).

  bse2atomci.py INPUT.gamess [-o OUT.bas] [--element CR]

Native format: a title line starting with '"', then per contracted function: the l letter, the number of
primitives, the scale 1.0; then the exponents and then the coefficients (4 per line, fixed point: ATOMCI's
reader takes no exponent notation and no line over 80 characters); a one-primitive function on one line;
the list ends with ' ))'. Exponents and coefficients are copied unchanged (BSE gives coefficients for
normalized primitives, and ATOMCI normalizes each primitive and the contracted function the same way).
L (SP) shells are split into an S and a P function. The functions keep the order of the input, grouped by l.
Only one element per file (use --element to pick one from a multi-element file).
"""
import argparse
import re
import sys

LETTERS = 'SPDFGHIK'


def num(s):
    return float(s.replace('D', 'E').replace('d', 'e'))


def parse(text, element=None):
    """{'name': str, 'title': str, 'shells': [(l, [(exp, coef), ...])]} for one element."""
    title = ''
    m = re.search(r'Basis set:\s*(.+)', text)
    if m:
        title = m.group(1).strip()
    vm = re.search(r'Version:\s*(.+)', text)
    data = text.split('$DATA', 1)[1] if '$DATA' in text else text
    data = data.split('$END', 1)[0]
    lines = [l.strip() for l in data.splitlines() if l.strip() and not l.strip().startswith('!')]
    blocks, cur = [], None
    i = 0
    while i < len(lines):
        t = lines[i].split()
        if len(t) == 1 and re.match(r'^[A-Za-z]+$', t[0]) and t[0].upper() not in ('L',) and \
                not re.match(r'^[SPDFGHIKL]$', t[0], re.I):
            cur = dict(name=t[0].upper(), shells=[])
            blocks.append(cur)
            i += 1
            continue
        if re.match(r'^[SPDFGHIKL]$', t[0], re.I) and len(t) >= 2:
            if cur is None:
                sys.exit('bse2atomci: a shell before any element name')
            kind, n = t[0].upper(), int(t[1])
            prim = [lines[i + 1 + k].split() for k in range(n)]
            if kind == 'L':
                cur['shells'].append((0, [(num(p[1]), num(p[2])) for p in prim]))
                cur['shells'].append((1, [(num(p[1]), num(p[3])) for p in prim]))
            else:
                cur['shells'].append((LETTERS.index(kind), [(num(p[1]), num(p[2])) for p in prim]))
            i += 1 + n
            continue
        sys.exit(f'bse2atomci: cannot read line "{lines[i]}"')
    if not blocks:
        sys.exit('bse2atomci: no element found (expected a GAMESS-US $DATA block)')
    if element:
        blocks = [b for b in blocks if b['name'].startswith(element.upper())]
        if not blocks:
            sys.exit(f'bse2atomci: no element {element} in the file')
    if len(blocks) > 1:
        sys.exit('bse2atomci: several elements in the file: choose one with --element ' +
                 ' '.join(b['name'] for b in blocks))
    b = blocks[0]
    v = re.sub(r'\s+', ' ', vm.group(1)).strip() if vm else ''
    b['title'] = (title + (f' (Basis Set Exchange, version {v})' if v else ''))[:72]
    return b


def fmt(x, w=15):
    s = f'{x:{w}.7f}'
    if len(s) > w or (x != 0 and abs(x) < 1e-6):
        sys.exit(f'bse2atomci: {x!r} does not fit the fixed-point format of ATOMCI')
    return s


def write(b, symbol):
    out = [f'" {symbol}  {b["title"]}']
    for l in range(len(LETTERS)):
        for ll, prim in b['shells']:
            if ll != l:
                continue
            L = LETTERS[l]
            if len(prim) == 1:
                out.append(f'  {L}  1  1.0{fmt(prim[0][0], 16)}{fmt(prim[0][1], 11)}')
                continue
            out.append(f'  {L}  {len(prim)}  1.0')
            for vals in ([e for e, _ in prim], [c for _, c in prim]):
                for k in range(0, len(vals), 4):
                    out.append(' ' + ''.join(fmt(v) for v in vals[k:k + 4]))
    out.append(' ))')
    for o in out:
        if len(o) > 80:
            sys.exit(f'bse2atomci: line over 80 characters: {o}')
    return '\n'.join(out) + '\n'


SYMBOLS = {'SCANDIUM': 'Sc', 'TITANIUM': 'Ti', 'VANADIUM': 'V', 'CHROMIUM': 'Cr', 'MANGANESE': 'Mn', 'IRON': 'Fe',
           'COBALT': 'Co', 'NICKEL': 'Ni', 'COPPER': 'Cu', 'ZINC': 'Zn'}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('input')
    ap.add_argument('-o', '--output')
    ap.add_argument('--element')
    a = ap.parse_args()
    b = parse(open(a.input).read(), a.element)
    text = write(b, SYMBOLS.get(b['name'], b['name'].capitalize()))
    if a.output:
        open(a.output, 'w').write(text)
        nbf = [sum(1 for l, _ in b['shells'] if l == k) for k in range(len(LETTERS))]
        while nbf and nbf[-1] == 0:
            nbf.pop()
        print(f'{a.output}: {b["name"]}, {len(b["shells"])} contracted functions, per l {nbf}')
    else:
        sys.stdout.write(text)


if __name__ == '__main__':
    main()
