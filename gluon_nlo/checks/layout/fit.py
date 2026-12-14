"""Fit normalised align rows to the text width: merge product continuations that fit, split rows that are too wide.
usage: python3 fit.py in.tex out.tex"""
import re, sys, subprocess, os
from texrows import scan

S = os.path.dirname(os.path.abspath(__file__))
B = os.path.join(os.path.dirname(S), 'd2build')
TAGW = 32.0           # pt reserved for an equation number
SAFE = 2.0            # pt

src = open(sys.argv[1]).read()
PRE = src[:src.index(r'\begin{document}')]

ENV_RE = re.compile(r'\\begin\{(align\*?)\}\n(.*?)\n\\end\{\1\}', re.S)

def parse(body):
    rows = []
    for ln in body.split('\n'):
        m = re.match(r'^(.*?)(\\ & |& )(.*)$', ln)
        if not m: return None
        L = m.group(1); R = m.group(3)
        tail = ''
        mt = re.search(r'((?:\\label\{[^}]*\})*(?:\\notag)?(?:\\\\)?)$', R)
        tail = mt.group(1); R = R[:mt.start()]
        if L.strip() and not re.search(r'(=|\\equiv|\\approx|\\simeq)\s*$', L): return None
        rows.append(dict(L=L, R=R, labels=re.findall(r'\\label\{[^}]*\}', tail), notag=r'\notag' in tail))
    return rows

def emit(rows, env):
    out = []
    for k, r in enumerate(rows):
        last = k == len(rows) - 1
        s = (r['L'] + r'\ & ' if r['L'] else '& ') + r['R'] + ''.join(r['labels'])
        if r['notag'] and env == 'align': s += r'\notag'
        if not last: s += r'\\'
        out.append(s)
    return '\n'.join(out)

def measure(items):
    """items: list of (key, mathcontent); returns dict key -> width in pt"""
    doc = PRE + "\\begin{document}\n\\typeout{TW \\the\\textwidth}\n"
    for k, c in items:
        doc += "\\setbox0\\hbox{$\\displaystyle{}%s$}\\typeout{W %s \\the\\wd0}\n" % (c, k)
    doc += "\\end{document}\n"
    open(os.path.join(B, 'Draft', 'meas.tex'), 'w').write(doc)
    subprocess.run(['pdflatex', '-interaction=nonstopmode', 'Draft/meas.tex'], cwd=B, capture_output=True)
    log = open(os.path.join(B, 'meas.log'), errors='replace').read()
    log = re.sub(r'\n(?=[^\n]{0,79}$)', '', log) if False else log.replace('\n', ' ')
    w = {}
    for m in re.finditer(r'W (\S+) ([0-9.]+)pt', log): w[m.group(1)] = float(m.group(2))
    miss = [k for k, _ in items if k not in w]
    if miss: print('missing measurements', len(miss), miss[:5])
    for k in miss: w[k] = 1e4
    tw = float(re.search(r'TW ([0-9.]+)pt', log).group(1))
    return w, tw

def numbered(r, env):
    return env == 'align' and not r['notag']

def pdepth(R):
    """depth of plain (unsized) parentheses and square brackets before each index"""
    d = 0; out = []; i = 0
    while i < len(R):
        out.append(d)
        m = re.match(r'\\([A-Za-z]+|.)', R[i:])
        if m:
            tok = m.group(0)
            if re.fullmatch(r'\\(Bigg|bigg|Big|big|left|right)[lr]?', tok):
                # skip the delimiter that follows a sizing command
                j = i + len(tok)
                m2 = re.match(r'\\\{|\\\}|\\[A-Za-z]+|.', R[j:])
                n = len(tok) + (len(m2.group(0)) if m2 else 0)
                out += [d] * (n - 1); i += n; continue
            out += [d] * (len(tok) - 1); i += len(tok); continue
        c = R[i]
        if c in '([': d += 1
        elif c in ')]': d -= 1
        i += 1
    out.append(d)
    return out

def cands(R):
    """break candidates: (pos, kind) kind 'op' before a binary +/-, 'prod' before a factor"""
    st = scan(R); pd = pdepth(R); out = []
    for m in re.finditer(r'(?<!\\)[+-]', R):
        i = m.start()
        if st[i][0] != 0 or st[i][1] != 0 or pd[i] != 0 or i == 0: continue
        prev = R[:i].rstrip()
        if not prev or re.search(r'(\[|\(|\\\{|=|(?<!\\),|&|\\[Bb]igg?[lr]?|\\big[lr]?|\\left|\^|_|\\times|\\cdot)$', prev): continue
        out.append((i, 'op'))
    for m in re.finditer(r'\\(Bigg|bigg|Big|big)(\[|\(|\\\{)|\\frac\b|\\int\b|\\mathcal\{|\\mf\{|\\mathbb\{|\\ket\b|\\bra\b|\\braket\b|\\sqrt\b|\\ln\b|\\log\b|e\^\{|U\^\{|\\rho\^\{|\\delta\^', R):
        i = m.start()
        if st[i][0] != 0 or st[i][1] != 0 or pd[i] != 0 or i == 0: continue
        prev = R[:i].rstrip()
        if not prev or re.search(r'(\[|\(|\\\{|=|(?<!\\),|&|[+-]|\\times|\\cdot|\\[Bb]igg?[lr]?|\\big[lr]?|\^|_|\\frac\{[^}]*\})$', prev): continue
        if re.search(r'\\(Bigg|bigg|Big|big)(\[|\(|\\\{)\s*$', prev): continue
        out.append((i, 'prod'))
    return sorted(set(out))

def balanced_ok(a):
    # never leave a \left without its \right
    st = scan(a)
    return st[-1][1] == 0

txt = src
envs = [(m.start(), m.end(), m.group(1), parse(m.group(2))) for m in ENV_RE.finditer(txt)]
print('envs', len(envs), 'parsed', sum(1 for e in envs if e[3] is not None))

state = {}
for n, (a, b, env, rows) in enumerate(envs):
    if rows is None: continue
    state[n] = (env, rows)

def widths():
    items = []
    for n, (env, rows) in state.items():
        for j, r in enumerate(rows):
            items.append(('%d.%d.L' % (n, j), r['L'] + (r'\ ' if r['L'] else '')))
            items.append(('%d.%d.R' % (n, j), r['R']))
    return measure(items)

# ---------------------------------------------------------------- merge pass
for it in range(4):
    W, TW = widths()
    items = []; plan = []
    for n, (env, rows) in state.items():
        Lmax = max(W['%d.%d.L' % (n, j)] for j in range(len(rows)))
        for j in range(1, len(rows)):
            r = rows[j]; p = rows[j - 1]
            if r['L'] or not r['R'].startswith(r'\times '): continue
            if p['labels'] or numbered(p, env): continue
            comb = p['R'] + r'\,' + r['R'][len(r'\times '):]
            items.append(('m%d.%d' % (n, j), comb)); plan.append((n, j, comb, Lmax))
    if not plan: break
    Wm, _ = measure(items)
    done = set(); merged = 0
    for n, j, comb, Lmax in plan:
        if n in done: continue
        env, rows = state[n]
        lim = TW - Lmax - SAFE - (TAGW if numbered(rows[j], env) else 0)
        if Wm['m%d.%d' % (n, j)] <= lim:
            r = rows[j]; p = rows[j - 1]
            p['R'] = comb; p['labels'] += r['labels']; p['notag'] = r['notag']
            del rows[j]; done.add(n); merged += 1
    print('merge iteration', it, 'merged', merged)
    if not merged: break

# ---------------------------------------------------------------- split pass
for it in range(12):
    W, TW = widths()
    items = []; plan = []
    for n, (env, rows) in state.items():
        Lmax = max(W['%d.%d.L' % (n, j)] for j in range(len(rows)))
        for j, r in enumerate(rows):
            lim = TW - Lmax - SAFE - (TAGW if numbered(r, env) else 0)
            if W['%d.%d.R' % (n, j)] <= lim: continue
            cs = cands(r['R'])
            if not cs: continue
            for i, kind in cs:
                items.append(('s%d.%d.%d' % (n, j, i), r['R'][:i]))
            plan.append((n, j, cs, lim, TW - Lmax - SAFE))
    if not plan: break
    Ws, _ = measure(items)
    split = 0; done = set()
    for n, j, cs, lim, lim_cont in plan:
        if n in done: continue
        env, rows = state[n]; r = rows[j]
        fit = [(i, k) for i, k in cs if Ws['s%d.%d.%d' % (n, j, i)] <= (lim_cont if numbered(r, env) else lim) and balanced_ok(r['R'][:i])]
        if not fit: continue
        ops = [x for x in fit if x[1] == 'op']; prods = [x for x in fit if x[1] == 'prod']
        best = None
        if ops and Ws['s%d.%d.%d' % (n, j, ops[-1][0])] >= 0.55 * lim: best = ops[-1]
        elif prods: best = prods[-1]
        elif ops: best = ops[-1]
        if best is None: continue
        i, kind = best
        a, b = r['R'][:i].rstrip(), r['R'][i:].lstrip()
        if kind == 'prod': b = r'\times ' + b
        first = dict(L=r['L'], R=a, labels=[], notag=True)
        second = dict(L='', R=b, labels=r['labels'], notag=r['notag'])
        rows[j:j + 1] = [first, second]
        done.add(n); split += 1
    print('split iteration', it, 'splits', split)
    if not split: break

# report remaining
W, TW = widths()
bad = []
for n, (env, rows) in state.items():
    Lmax = max(W['%d.%d.L' % (n, j)] for j in range(len(rows)))
    for j, r in enumerate(rows):
        lim = TW - Lmax - SAFE - (TAGW if numbered(r, env) else 0)
        over = W['%d.%d.R' % (n, j)] - lim
        if over > 0: bad.append((n, j, round(over, 1), r['R'][:80]))
print('textwidth', TW, 'rows still too wide (incl. tag allowance):', len(bad))
for x in bad: print(' ', x)

out = []; last = 0
for n, (a, b, env, rows) in enumerate(envs):
    if n not in state: continue
    out.append(txt[last:a]); out.append(r'\begin{%s}' % env + '\n' + emit(state[n][1], env) + '\n' + r'\end{%s}' % env); last = b
out.append(txt[last:])
open(sys.argv[2], 'w').write(''.join(out))
