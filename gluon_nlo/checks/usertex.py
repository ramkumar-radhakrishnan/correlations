"""Pre-processing of the author's derivation files (Evolution_*.tex, 4rho.tex) for texeval.

Every align block is reduced to   coef * [ body ]   with the common factor
    (1/(2pi)^3) g^4/(16 pi^5) (1/k+) log(...)
removed.  Colour tags (alpha, beta, ...), \\color groups and anticommutators are handled
mechanically, so the operator ordering of the rho's is kept exactly as written.
"""
import re, numpy as np
import texeval as te

te.TOK[[n for n, _ in te.TOK].index('NUM')] = ('NUM', r'\d+\.\d+|\d+')
_pt = te.parse_term
def parse_term(toks, i):          # NUM may now be a float
    return _pt(toks, i)
te.parse_term = parse_term

def match_brace(s, i):
    d = 0
    for j in range(i, len(s)):
        if s[j] == '{': d += 1
        elif s[j] == '}':
            d -= 1
            if d == 0: return j
    raise ValueError('unbalanced')

def strip_color(s):
    s = re.sub(r"\{\\color\{[a-z]+\}\s*\\(alpha|beta|gamma|delta)'?\s*\}", '', s)
    s = re.sub(r"\\(alpha|beta|gamma|delta)'?(?![a-z])", '', s)
    while True:
        m = re.search(r'\{\\color\{[a-z]+\}', s)
        if not m: break
        j = match_brace(s, m.start())
        s = s[:m.start()] + s[m.end():j] + s[j + 1:]
    s = re.sub(r'\\color\{[a-z]+\}', '', s)
    return s

ANTI = re.compile(r"\\big\\\{\s*(\\rho\^\{[a-z]'?\}\([^()]*\))\s*,\s*(\\rho\^\{[a-z]'?\}\([^()]*\))\s*\\big\\\}")
COMM = re.compile(r"\\big\[\s*(\\rho\^\{[a-z]'?\}\([^()]*\))\s*,\s*(\\rho\^\{[a-z]'?\}\([^()]*\))\s*\\big\]")

PREF = [  # (regex, complex factor, replacement)
    (r"\\frac\{i\\,f\^\{abc\}\}\{\(2\\pi\)\^\{3\}\}", 1j, r'f^{abc}'),
    (r"\\frac\{i\}\{\(2\\pi\)\^\{3\}\}", 1j, ''),
    (r"\\frac\{1\}\{\(2\\pi\)\^\{3\}\}", 1, ''),
    (r"\\frac\{2\}\{\(2\\pi\)\^\{3\}\}", 2, ''),
    (r"\\frac\{g\^\{4\}\}\{8\\pi\^\{3\}\}\\frac\{1\}\{2\\pi\^\{2\}\}", 1, ''),
    (r"\\frac\{ig\^\{4\}\}\{16\\pi\^\{5\}\}", 1j, ''),
    (r"\\frac\{ig\^\{4\}\}\{8\\pi\^\{5\}\}", 2j, ''),
    (r"\\frac\{ig\^\{4\}\}\{32\\pi\^\{5\}\}", 0.5j, ''),
    (r"\\frac\{g\^\{4\}\}\{16\\pi\^\{5\}\}", 1, ''),
    (r"\\frac\{g\^\{4\}\}\{8\\pi\^\{5\}\}", 2, ''),
    (r"\\frac\{1\}\{k\^\{\+\}\}", 1, ''),
]
def reduce_block(block):
    lhs, rhs = block.split('=', 1)
    rhs = re.sub(r'=\s*0\s*$', '', rhs.strip())
    coef = 1
    for pat, fac, rep in PREF:
        rhs, n = re.subn(pat, rep, rhs)
        coef *= fac ** n
    rhs = re.sub(r"\{\\color\{blue\}\\log\{\\left[\[\(]\\frac\{k\^\{\+\}\}\{\\Lambda\}\\right[\]\)]\}\}", '', rhs)
    rhs = re.sub(r"\{\\color\{blue\}\\log\{\\left[\[\(]\\frac\{\\vee\}\{k\^\{\+\}\}\\right[\]\)]\}\}", '', rhs)
    rhs = re.sub(r"\\int_\{[^{}]*(\{[^{}]*\}[^{}]*)*\}", '', rhs)
    rhs = re.sub(r"e\^\{-ik\\?c?d?o?t?\s*\(w(\^\{\\prime\}|')?-w(\^\{\\prime\}|')?\)\}", '', rhs)
    rhs = rhs.replace('\\\\', ' ')
    rhs = re.sub(r'(?<!\\)\\-', '-', rhs)
    nb = rhs.count('[') - rhs.count(']')
    if nb > 0: rhs = rhs + ']' * nb          # a missing closing \Bigg] in the source
    rhs = re.sub(r'\\frac\{(\d+)\}\{(\d+)\}(?!\})', lambda m: repr(int(m.group(1))/int(m.group(2))), rhs)
    rhs = rhs.replace(r'\frac{1}{2}', '0.5').replace(r'\times', '').replace(r'\nonumber', '')
    rhs = strip_color(rhs)
    rhs = ANTI.sub(r'[\1\2+\2\1]', rhs)
    rhs = COMM.sub(r'[\1\2-\2\1]', rhs)
    return coef, rhs

def phase_of(block):
    if re.search(r"e\^\{-ik\\?c?d?o?t?\s*\(w(\^\{\\prime\}|')-w\)\}", block): return [("w'", 1), ('w', -1)]
    if re.search(r"e\^\{-ik\\?c?d?o?t?\s*\(w-w(\^\{\\prime\}|')\)\}", block): return [('w', 1), ("w'", -1)]
    raise ValueError('phase?')

def live_blocks(fn):
    src = open(fn).read()
    out = []
    for m in re.finditer(r'(?m)^[^%\n]*\\begin\{align\}(.*?)\\end\{align\}', src, re.S):
        out.append((src[:m.start()].count('\n') + 1, m.group(1)))
    return out

def evaluate(ev, block, integ):
    coef, body = reduce_block(block)
    mons = te.parse(body)
    return coef * ev.total(mons, integ, phase_of(block)), mons
