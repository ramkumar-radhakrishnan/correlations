"""Parsing helpers for align environments: rows, cells, top-level positions."""
import re

def scan(s):
    """yield (i, depth, lr) for each character index: brace depth and \\left-\\right depth before s[i]"""
    d = 0; lr = 0; i = 0; out = []
    n = len(s)
    while i < n:
        c = s[i]
        if c == '\\':
            m = re.match(r'\\([A-Za-z]+|.)', s[i:])
            tok = m.group(0)
            for k in range(len(tok)): out.append((d, lr))
            if tok == r'\left': lr += 1
            elif tok == r'\right': lr -= 1
            i += len(tok); continue
        out.append((d, lr))
        if c == '{': d += 1
        elif c == '}': d -= 1
        i += 1
    out.append((d, lr))
    return out

def split_top(s, pat):
    """split s at top-level (brace depth 0) matches of regex pat; returns (pieces, separators)"""
    st = scan(s)
    pieces, seps, last = [], [], 0
    for m in re.finditer(pat, s):
        if st[m.start()][0] == 0 and (m.start() == 0 or s[m.start() - 1] != '\\' or pat.startswith(r'\\')):
            pieces.append(s[last:m.start()]); seps.append(m.group(0)); last = m.end()
    pieces.append(s[last:])
    return pieces, seps

def rows_of(body):
    # row separator: \\ optionally followed by [len]; must not be preceded by another backslash pair issue
    st = scan(body)
    pieces, seps, last = [], [], 0
    i = 0
    for m in re.finditer(r'\\\\(\[[^\]]*\])?', body):
        if st[m.start()][0] == 0:
            pieces.append(body[last:m.start()]); seps.append(m.group(0)); last = m.end()
    pieces.append(body[last:])
    return pieces, seps

def cells_of(row):
    st = scan(row)
    idx = [i for i, c in enumerate(row) if c == '&' and st[i][0] == 0 and (i == 0 or row[i - 1] != '\\')]
    out, last = [], 0
    for i in idx:
        out.append(row[last:i]); last = i + 1
    out.append(row[last:])
    return out
