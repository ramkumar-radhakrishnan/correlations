"""Normalise align environments to one convention:
   first row      LHS =\\ & RHS
   continuation   & + ... / & - ... / &\\times ... (product continued) / & \\Big] ... (closing)
   further steps  =\\ & ...
one row per source line, ending with \\notag\\\\ where it was not numbered."""
import re, sys
from texrows import rows_of, cells_of, scan

REL = r'(=|\\equiv|\\approx|\\simeq)'
OPS = ('+', '-', r'\times', r'\cdot', r'\pm', r'\mp')
CLOSE = re.compile(r'^(\\[Bb]igg?[lr]?|\\big[lr]?|\\right)?\s*(\]|\)|\\\}|\\rangle|\|)')

def clean_ws(s):
    s = re.sub(r'(\\ |\{\}|\s)+$', '', s)
    return re.sub(r'[ \t]*\n[ \t]*', ' ', s).strip()

def strip_marks(r):
    labels = re.findall(r'\\label\{[^}]*\}', r)
    r = re.sub(r'\\label\{[^}]*\}', '', r)
    notag = bool(re.search(r'\\(notag|nonumber)\b', r))
    r = re.sub(r'\\(notag|nonumber)\b', '', r)
    return r, labels, notag

def lead_space(c):
    """remove leading spaces and \\, \\; \\: \\! but keep \\quad/\\qquad"""
    return re.sub(r'^(\s|\\[,;:!](?![A-Za-z]))+', '', c)

def norm_cont(c):
    c = lead_space(c)
    m = re.match(r'^((?:\\q?quad\s*)*)(.*)$', c, re.S)
    ind, rest = m.group(1).replace(' ', ''), lead_space(m.group(2))
    if rest.startswith(OPS) or CLOSE.match(rest) or rest == '':
        return ind + rest
    if re.match(REL, rest):
        return None                                   # an equality step; handled by caller
    return ind + r'\times ' + rest if not ind else ind + r'\times ' + rest

def process(body, env):
    rows, seps = rows_of(body)
    trailing = ''
    if rows and rows[-1].strip() == '':
        rows = rows[:-1]; trailing = ''
    cells = [cells_of(r) for r in rows]
    if any(len(c) > 2 for c in cells):
        return None, 'multi&'
    r0 = re.sub(r'\\label\{[^}]*\}', '', rows[0])
    c0 = cells[0]
    if len(c0) == 2:
        L, R = c0
        L = re.sub(r'\\label\{[^}]*\}', '', L)
        Lc = clean_ws(L); Lc = re.sub(r'(\\ |\{\}|\s)+$', '', L)
        Rc = lead_space(R)
        if re.search(REL + r'$', Lc.strip()) or (Lc.strip() == '' and False):
            pass
        elif re.match(REL, Rc) and Lc.strip():
            pass
        else:
            return None, 'other'
    elif len(rows) > 1 and not any(len(c) == 2 for c in cells):
        pass                                           # no alignment at all
    elif len(rows) > 1:
        return None, 'other'
    out = []
    marks = [strip_marks(r) for r in rows]
    pend = []
    lab_at = []
    for k, (r_, labels, notag) in enumerate(marks):
        pend += labels
        numbered = (not notag) and env == 'align'
        if numbered or k == len(rows) - 1:
            lab_at.append(pend); pend = []
        else:
            lab_at.append([])
    for k, (r, cs) in enumerate(zip(rows, cells)):
        r_, labels, notag = marks[k]
        labels = lab_at[k]
        cs = cells_of(r_)
        if len(cs) == 1:
            txt = clean_ws(cs[0])
            st = scan(txt); pos = None
            for m in re.finditer(REL, txt):
                if st[m.start()][0] == 0 and st[m.start()][1] == 0 and txt[m.start() - 1:m.start()] not in ('\\', '<', '>', '!'):
                    pos = m; break
            if pos is not None and not txt.startswith(OPS):
                L, R = txt[:pos.end()], txt[pos.end():]
            else:
                L, R = '', txt
        else:
            L, R = clean_ws(cs[0]), clean_ws(cs[1])
        L = re.sub(r'(\\ |\{\}|\s)+$', '', L)
        R = lead_space(R)
        if L.strip():
            if not re.search(REL + r'$', L):
                m = re.match(REL, R)
                if m:
                    L = L + ' ' + m.group(0); R = lead_space(R[m.end():])
                else:
                    return None, 'row-without-relation'
            line = L + r'\ & ' + R
        else:
            c = norm_cont(R)
            if c is None:
                m = re.match(REL, R)
                line = m.group(0) + r'\ & ' + lead_space(R[m.end():])
            else:
                line = '& ' + c
        line = re.sub(r'\s+$', '', line)
        last = (k == len(rows) - 1)
        tagged = (not notag) and env == 'align'
        line += ''.join(labels)
        if not last:
            line += (r'\notag' if not tagged else '') + r'\\'
        else:
            line += (r'\notag' if notag else '')
        out.append(line)
    return '\n' + '\n'.join(out) + '\n', 'ok'

def run(t):
    stats = {}
    def rep(m):
        env, body = m.group(1), m.group(2)
        new, st = process(body, env.rstrip('*') if env == 'align' else env)
        stats[st] = stats.get(st, 0) + 1
        if new is None: return m.group(0)
        return r'\begin{%s}' % env + new + r'\end{%s}' % env
    t = re.sub(r'\\begin\{(align\*?)\}(.*?)\\end\{\1\}', rep, t, flags=re.S)
    return t, stats

if __name__ == '__main__':
    t = open(sys.argv[1]).read()
    t, st = run(t)
    open(sys.argv[2], 'w').write(t)
    print(st)
