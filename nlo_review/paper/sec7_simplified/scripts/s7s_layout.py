#!/usr/bin/env python3
"""s7s_layout.py -- layout helper (not a check): measures with pdflatex the printed width of every row of every align
environment of ../sec7_finite_simplified.tex and breaks the rows that are wider than the text width at a top-level
+ or - sign (outside TeX braces), continuing on a new row indented with \\qquad.  Only line breaks, alignment points,
\\notag and indentation are inserted; the mathematical content is unchanged (verified by s7s_samemath.py, and all
checks are rerun on the reformatted file).
Usage: python3 -I s7s_layout.py [--write]
"""
import os, re, subprocess, sys, tempfile, shutil
HERE = os.path.dirname(os.path.abspath(__file__))
TEX = os.path.join(HERE, '..', 'sec7_finite_simplified.tex')
STY = os.path.join(HERE, '..', 'jheppub.sty')
PRE = r"""\documentclass[a4paper,11pt]{article}
\usepackage{jheppub}
\usepackage[T1]{fontenc}
\usepackage{amsmath,amssymb,amsfonts,mathtools}
\begin{document}
\typeout{TW \the\textwidth}
"""
def clean_row(r):
    r = re.sub(r'(?<!\\)%.*', '', r)
    r = re.sub(r'\\label\{[^}]*\}', '', r).replace(r'\notag', '').replace('&', '')
    r = r.strip()
    if r.endswith(r'\\'): r = r[:-2]
    return r

def measure(rows):
    d = tempfile.mkdtemp()
    shutil.copy(STY, d)
    body = PRE + ''.join(r'\sbox0{$\displaystyle %s$}\typeout{W %d \the\wd0}' % (clean_row(r), i) + '\n' for i, r in enumerate(rows)) + r'\end{document}'
    open(os.path.join(d, 'm.tex'), 'w').write(body)
    subprocess.run(['pdflatex', '-interaction=nonstopmode', 'm.tex'], cwd=d, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    log = open(os.path.join(d, 'm.log'), errors='replace').read()
    tw = float(re.search(r'TW ([\d.]+)pt', log).group(1))
    W = {int(a): float(b) for a, b in re.findall(r'W (\d+) ([\d.]+)pt', log)}
    shutil.rmtree(d)
    return tw, W

LARGE = (r'\Big[', r'\bigg[', r'\Bigg[', r'\Big\{', r'\bigg\{', r'\Bigg\{', r'\Big(', r'\bigg(')
SMALLOPEN = (r'\big(', r'\big[', r'\big\{', r'\big\langle', r'\Big\langle', r'\langle', '(', '[', r'\{')
CLOSE = (r'\Bigg]', r'\bigg]', r'\Big]', r'\big]', r'\Bigg\}', r'\bigg\}', r'\Big\}', r'\big\}', r'\bigg)', r'\Big)', r'\big)',
         r'\big\rangle', r'\Big\rangle', r'\rangle', ')', ']', r'\}')
FACTOR = (r'\mathcal K', r'\mathfrak K', r'\big[U', r'\Big[', r'\bigg[', r'{\rm Tr}', r'\rho', r'\frac', r'e^{', r'\int', r'R^{', r'f^{', r'd^{', r'\delta')
def split_points(r):
    r"""candidate break points of a row: binary + and - and the start of a factor of a product, at TeX brace depth 0 and
    not inside a small delimiter pair (( ), \big( \big), \big[ \big], \big\{ \big\}, \langle \rangle); inside large
    pairs (\Big[, \bigg\{, ...) they are allowed.  Returns (position, kind, number of open large pairs)."""
    pts = []; depth = 0; stack = []; i = 0
    start = len(r) - len(r.lstrip())
    while i < len(r):
        if depth == 0:
            hit = next((t for t in LARGE if r.startswith(t, i)), None)
            if hit:
                stack.append('L'); i += len(hit); continue
            hit = next((t for t in CLOSE if r.startswith(t, i)), None)
            if hit:
                if stack: stack.pop()
                i += len(hit); continue
            hit = next((t for t in SMALLOPEN if r.startswith(t, i)), None)
            if hit:
                if i > start + 8 and 'S' not in stack and hit == r'\big[' and r.startswith(r'\big[U', i):
                    pts.append((i, 'x', len(stack)))
                stack.append('S'); i += len(hit); continue
        c = r[i]
        if c == '\\' and i + 1 < len(r) and r[i + 1] in '{}': i += 2; continue
        if c == '{':
            if depth == 0 and 'S' not in stack and i > start + 8 and r.startswith(r'{\rm Tr}', i):
                pts.append((i, 'x', len(stack)))
            depth += 1
        elif c == '}': depth -= 1
        elif depth == 0 and 'S' not in stack and i > start + 8:
            prev = r[:i].rstrip()
            if c in '+-' and prev and prev[-1] not in '(=[{&' and not prev.endswith(r'\big(') and not prev.endswith(r'\Big('):
                pts.append((i, 'pm', len(stack)))
            elif c == '\\' and any(r.startswith(t, i) for t in (r'\mathcal K', r'\mathfrak K', r'\frac', r'\int', r'\delta')) \
                    and prev and prev[-1] not in '+-=([{&^_' and not prev.endswith(r'\cdot') and not prev.endswith(r'\equiv') \
                    and not prev.endswith(r'\big(') and not prev.endswith(r'\Big(') \
                    and not re.search(r'\\(log|exp|sin|cos|sqrt|left|right|big|Big|bigg|Bigg|operatorname)\s*$', prev):
                pts.append((i, 'x', len(stack)))
        i += 1
    return pts

def first_rel(a):
    """position of the first = or \\equiv at TeX brace depth 0"""
    d = 0
    for k, c in enumerate(a):
        if c == '{': d += 1
        elif c == '}': d -= 1
        elif d == 0 and (c == '=' or a.startswith(r'\equiv', k)): return k
    return None

def choose(pts, n, frac):
    """prefer + and - outside large pairs, then + and - inside them, then products outside, then inside; the
    last point that leaves the first part narrower than the text width (estimated by the character fraction)"""
    lo, hi = int(n * 0.2), int(n * min(frac, 0.75))
    for kind, deep in (('pm', False), ('x', False), ('pm', True), ('x', True)):
        c = [(p, k, d) for p, k, d in pts if k == kind and (d > 0) == deep and lo <= p <= hi]
        if c: return max(c)
    return None

def main(write):
    lines = open(TEX).read().split('\n')
    rows = []      # (line index, is_first_row_of_align, align_start)
    n = 0
    while n < len(lines):
        if lines[n].startswith(r'\begin{align}'):
            st = n; first = True; m = n + 1; prev_complete = True
            while not lines[m].startswith(r'\end{align}'):
                l = lines[m]
                if not l.lstrip().startswith('%'):
                    complete_end = l.rstrip().endswith('\\\\')
                    k = m + 1
                    while lines[k].lstrip().startswith('%'): k += 1
                    last = lines[k].startswith(r'\end{align}') and not lines[m + 1].startswith('%<')
                    if prev_complete and (complete_end or last):
                        rows.append((m, first, st))
                    else:
                        print('skipped (row split by a colour marker), line %d: %s' % (m + 1, l[:80]))
                    prev_complete = complete_end
                    first = False
                m += 1
            n = m
        n += 1
    texts = [lines[m] for m, _, _ in rows]
    tw, W = measure(texts)
    lhs = [lines[m].split('&')[0] if (f and '&' in re.sub(r'%.*', '', lines[m])) else '' for m, f, _ in rows]
    _, LW = measure(lhs)
    report = []; newlines = list(lines); cur = 0.0; changed = False
    for i, (m, f, st) in enumerate(rows):
        if f: cur = LW.get(i, 0.0)
        l = lines[m]; w = W.get(i, 0.0)
        tot = w + (cur if (not f and l.lstrip().startswith('&')) else 0.0)
        if tot > tw - 2:
            report.append('line %4d: width %.0fpt (text width %.0fpt)  %s' % (m + 1, tot, tw, l[:90]))
            if write:
                pts = split_points(l)
                ch = choose(pts, len(l), (tw - 30) / tot)
                if ch is None: print('  no break point found'); continue
                best, kind, dd = ch
                a, b = l[:best].rstrip(), l[best:]
                if kind == 'x' and dd == 0: b = r'\times' + b
                if '&' not in re.sub(r'%.*', '', a):
                    k = first_rel(a)
                    if k is not None: a = a[:k] + '&' + a[k:]
                lead = re.match(r'&(\\quad|\\qquad)*', l.lstrip())
                ind = (lead.group(0) if lead else '&') + r'\qquad'
                newlines[m] = a + r'\notag\\' + '\n' + ind + b
                changed = True
    for r in report: print(r)
    print('text width %.1fpt; %d rows too wide' % (tw, len(report)))
    if write and changed:
        open(TEX, 'w').write('\n'.join(newlines)); print('written')

if __name__ == '__main__':
    main('--write' in sys.argv)
