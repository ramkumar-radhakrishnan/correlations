#!/usr/bin/env python3
"""s7s_tex.py -- read the LaTeX of the simplified Section 7 (../sec7_finite_simplified.tex) and convert
(a) the transverse/longitudinal kernels (align environments with \\label{eq:s7-K...}, the part after \\equiv) and
(b) the colour-singlet averages (blocks between the comment lines %<COLOUR name> and %</COLOUR>)
into Python expressions, so that the numerical checks evaluate exactly what is printed in the section.

Kernels: vectors are numpy arrays (x, y, z, w, xp, wp, yp, k), \\cdot -> @, (a)^2 -> sq(a), \\mathcal K -> K,
\\mathcal E -> EE, plus prescriptions [k^+/(p^+(p^++k^+))]_+ -> PL*(...) (PL = 0 or 1 to extract coefficients),
\\int_0^1 d\\xi <integrand> -> INT(lambda xi: <integrand>).
Colour: U(a) -> Uu('a'), U^dagger(a) -> Ud('a') (adjoint matrices), Tr{T^e A T^e B} -> QT(A,B), Tr{A} -> TR(A),
f^{hmn}d^{hst}[A]^{ns}[B]^{tm} -> FD(A,B), d^{abc}<{rho^a(a)rho^b(b)rho^c(c)}_sym> -> SIG('a','b','c'),
<rho^f(a)rho^f(b)> -> NN('a','b'), delta^(2)(a-b) -> DL('a','b'), Q(w',x';w,x) -> QQ('wp','xp','w','x').
"""
import os, re
HERE = os.path.dirname(os.path.abspath(__file__))
TEX = os.path.join(HERE, '..', 'sec7_finite_simplified.tex')

def source():
    return open(TEX).read()

def align_by_label(label, text=None):
    t = source() if text is None else text
    i = t.index(r'\label{%s}' % label)
    a = t.rindex(r'\begin{align}', 0, i)
    b = t.index(r'\end{align}', i)
    return t[a + len(r'\begin{align}'):b]

def colour_block(name, text=None):
    t = source() if text is None else text
    m = re.search(r'%<COLOUR ' + re.escape(name) + r'>\n(.*?)%</COLOUR>', t, re.S)
    assert m, name
    return m.group(1)

def _strip(t):
    t = re.sub(r'%[^\n]*', '', t)
    t = re.sub(r'\\label\{[^}]*\}', '', t)
    for a in (r'\notag', '&', r'\\', r'\qquad', r'\quad', r'\,', r'\;', r'\!', '\n'):
        t = t.replace(a, ' ')
    return t

def _vectors(t):
    t = re.sub(r"\\mathbf\s*(?:\{([a-zA-Z])\}|([a-zA-Z]))('?)", lambda m: ' ' + (m.group(1) or m.group(2)) + ('p' if m.group(3) else '') + ' ', t)
    return t

def _frac(s):
    s = re.sub(r'\\frac(\w)(\w)', r'\\frac{\1}{\2}', s)
    s = re.sub(r'\\frac(\w)\{', r'\\frac{\1}{', s)
    while r'\frac' in s:
        i = s.index(r'\frac'); j = i + 5
        while s[j] == ' ': j += 1
        def grp(j):
            while s[j] == ' ': j += 1
            assert s[j] == '{', s[j:j + 40]
            d = 0; k = j
            while True:
                if s[k] == '{': d += 1
                elif s[k] == '}':
                    d -= 1
                    if d == 0: return s[j + 1:k], k + 1
                k += 1
        a, j = grp(j); b, j = grp(j)
        s = s[:i] + '((' + a + ')/(' + b + '))' + s[j:]
    return s

OPEN = [r'\bigg[', r'\Bigg[', r'\Big[', r'\big[', r'\bigg\{', r'\Bigg\{', r'\Big\{', r'\big\{', r'\bigg(', r'\Big(', r'\big(', r'\left(', r'\left[', r'\{', '[', '(']
CLOSE = [r'\bigg]', r'\Bigg]', r'\Big]', r'\big]', r'\bigg\}', r'\Bigg\}', r'\Big\}', r'\big\}', r'\bigg)', r'\Big)', r'\big)', r'\right)', r'\right]', r'\}', ']', ')']

def _brackets(t):
    for o in OPEN: t = t.replace(o, ' ( ')
    for c in CLOSE: t = t.replace(c, ' ) ')
    return t

TOK = re.compile(r"theta_w|INTXI\(|EE\(|K\(|sq\(|log\(|exp\(|cross\(|abs\(|sqrt\(|arccos\(|PL|P1|P2|P3|xi|xp|yp|wp|kp|pp|"
                 r"[xyzwkDs]|i|\d+\.?\d*|[()+\-*/@,]")

def _implicit(t):
    toks = TOK.findall(t)
    rest = TOK.sub('', t).strip()
    assert rest == '', 'unparsed: ' + repr(rest[:200]) + ' in ' + t[:300]
    out = []
    for tk in toks:
        if out:
            L = out[-1]
            left_atom = L == ')' or re.fullmatch(r'theta_w|PL|P\d|xi|xp|yp|wp|kp|pp|[xyzwkDs]|i|1j|\d+\.?\d*', L)
            right_atom = tk.endswith('(') or re.fullmatch(r'theta_w|PL|P\d|xi|xp|yp|wp|kp|pp|[xyzwkDs]|i|\d+\.?\d*', tk)
            if left_atom and right_atom: out.append('*')
        out.append('1j' if tk == 'i' else ('INT(lambda xi:' if tk == 'INTXI(' else tk))
    return ''.join(out)

def _squares(t):
    # (...)^2 -> sq(...) for balanced parentheses
    while True:
        m = re.search(r'\)\s*\^\s*\{?2\}?', t)
        if not m: return t
        j = m.start(); d = 0; k = j
        while True:
            if t[k] == ')': d += 1
            elif t[k] == '(':
                d -= 1
                if d == 0: break
            k -= 1
        # function call?  e.g. K(...)^2 does not occur; plain parenthesis
        t = t[:k] + 'sq(' + t[k + 1:j] + ')' + t[m.end():]

def kernel_py(t):
    """LaTeX kernel expression -> python expression string"""
    t = _strip(t)
    # jhep-row specific forms (non-bold notation): \Kv
    t = t.replace(r'\Kv', r'\mathcal K')
    # integral of a phase with [1/xi]_+ (jhep rows): -> E
    t = re.sub(r'\\int_\{0\}\^\{1\}d\\xi\s*\\Big\[\\frac\{1\}\{\\xi\}\\Big\]_\{\+\}\s*e\^\{-ik\\cdot\((.*?)\)\s*\\xi\}', r' EE(k\\cdot(\1)) ', t)
    if r'\mathbf' not in t:                      # jhep_final rows: plain letters, primes
        t = re.sub(r"(?<![a-zA-Z\\])([xyzwk])'", r" \1p ", t)
        t = re.sub(r"\\left\(", "(", t); t = re.sub(r"\\right\)", ")", t)
        t = t.replace(r'\left[', '[').replace(r'\right]', ']')
        t = t.replace(r'\frac{1}{\xi\,(1+\xi)}', r'\frac{1}{xi(1+xi)}').replace(r'\frac{1}{\xi (1+\xi)}', r'\frac{1}{xi(1+xi)}')
        t = re.sub(r'\\Big\[\\frac\{1\}\{xi\(1\+xi\)\}\\Big\]_\{\+\}', ' PL*\\\\frac{1}{xi(1+xi)} ', t)
    t = _vectors(t)
    # \sqrt{..} -> sqrt(..), \arccos -> arccos
    while r'\sqrt{' in t:
        i = t.index(r'\sqrt{'); j = i + 6; d = 1; k = j
        while d:
            if t[k] == '{': d += 1
            elif t[k] == '}': d -= 1
            k += 1
        t = t[:i] + ' sqrt(' + t[j:k - 1] + ') ' + t[k:]
    t = t.replace(r'\arccos', ' arccos')
    t = t.replace(r'\theta_{ w }', ' theta_w ').replace(r'\theta_{w}', ' theta_w ')
    t = re.sub(r'\\big\|\s*\((.*?)\)\s*\\times\s*\((.*?)\)\s*\\big\|', r' cross((\1),(\2)) ', t)
    t = t.replace(r'\mathcal K', ' K').replace(r'\mathcal E', ' EE').replace(r'\mathcal P_1', ' P1 ').replace(r'\mathcal P_2', ' P2 ').replace(r'\mathcal P_3', ' P3 ')
    t = re.sub(r'k\^\{\+2\}', ' (kp)^2 ', t)
    t = re.sub(r'k\^\+|k\^\{\+\}', ' kp ', t).replace('p^+', ' pp ').replace('p^{+}', ' pp ')
    t = t.replace(r'\xi', ' xi ').replace(r'\log', ' log').replace(r'\cdot', '@')
    # plus prescriptions -> PL*(...)
    t = re.sub(r'\\Big\[\s*\\frac\{\s*kp\s*\}\{\s*pp\s*\(\s*pp\s*\+\s*kp\s*\)\s*\}\s*\\Big\]_\+', ' PL*\\\\frac{kp}{pp(pp+kp)} ', t)
    t = re.sub(r'\\Big\[\\frac\{1\}\{\s*xi\s*\\,?\s*\(1\+\s*xi\s*\)\}\\Big\]_\{\+\}', ' PL*\\\\frac{1}{xi(1+xi)} ', t)
    # exponentials e^{...}
    while 'e^{' in t:
        i = t.index('e^{'); j = i + 3; d = 1; k = j
        while d:
            if t[k] == '{': d += 1
            elif t[k] == '}': d -= 1
            k += 1
        t = t[:i] + ' exp(' + t[j:k - 1] + ') ' + t[k:]
    # integral over xi: integrand = following \frac{..}{..} and one bracketed group
    while r'\int_0^1dxi' in t.replace(' ', ''):
        i = t.index(r'\int')
        m = re.match(r'\\int_0\^1\s*d\s*xi\s*', t[i:])
        j = i + m.end()
        # \frac group
        assert t[j:j + 5] == r'\frac', t[j:j + 30]
        k = j + 5
        for _ in range(2):
            while t[k] == ' ': k += 1
            d = 0
            while True:
                if t[k] == '{': d += 1
                elif t[k] == '}':
                    d -= 1
                    if d == 0: k += 1; break
                k += 1
        while t[k] == ' ': k += 1
        # bracket group
        o = next(o for o in OPEN if t.startswith(o, k))
        c = CLOSE[OPEN.index(o)]
        d = 0; q = k
        while True:
            if t.startswith(o, q): d += 1; q += len(o); continue
            if t.startswith(c, q):
                d -= 1; q += len(c)
                if d == 0: break
                continue
            q += 1
        t = t[:i] + ' INTXI( (' + t[j:q] + ')) ' + t[q:]
    t = t.replace(r'\times', ' ')
    t = _frac(t)
    t = _brackets(t)
    t = t.replace(r'\Big', ' ').replace(r'\big', ' ')
    t = re.sub(r'\s+', ' ', t)
    t = _squares(t)
    t = re.sub(r'\s+', '', t)
    return _implicit(t.replace('(', '(').strip().rstrip(',').rstrip('.').rstrip(';'))

def kernels(label, text=None):
    """dict name -> python expression for every '\\equiv' definition in the align with this label"""
    raw = align_by_label(label, text)
    raw = _strip(raw)
    parts = re.split(r'\\equiv', raw)
    out = {}
    for a, b in zip(parts[:-1], parts[1:]):
        a = a.rstrip()
        i0 = max(a.rfind(r'\mathfrak K'), a.rfind(r'\mathcal P'))
        nm = a[i0:]
        body = b
        # cut at the next definition
        nxt = re.search(r',\s*(\\mathfrak K|\\mathcal P)', body)
        if nxt: body = body[:nxt.start()]
        out[re.sub(r'\s+', '', nm)] = kernel_py(body)
    return out

# ----------------------------------------------------------------------------------------- colour averages
def _pt(s):
    s = _vectors(s).strip()
    return s

def colour_py(t):
    t = _strip(t).strip()
    t = t.lstrip('=').rstrip().rstrip('.').rstrip(',')
    t = t.replace(r'\mathrm{Tr}', r'{\rm Tr}')
    # three-point function
    t = re.sub(r'd\^\{abc\}\\big\\langle\\big\\\{\\rho\^a\((.*?)\)\s*\\rho\^b\((.*?)\)\s*\\rho\^c\((.*?)\)\\big\\\}_\{\\rm sym\}\\big\\rangle',
               lambda m: " SIG('%s','%s','%s') " % (_pt(m.group(1)), _pt(m.group(2)), _pt(m.group(3))), t)
    t = re.sub(r'\\big\\langle\\rho\^f\((.*?)\)\s*\\rho\^f\((.*?)\)\\big\\rangle',
               lambda m: " NN('%s','%s') " % (_pt(m.group(1)), _pt(m.group(2))), t)
    t = re.sub(r'\\delta\^\{\(2\)\}\((.*?)-(.*?)\)', lambda m: " DL('%s','%s') " % (_pt(m.group(1)), _pt(m.group(2))), t)
    t = re.sub(r'\\mathcal Q\((.*?),(.*?);(.*?),(.*?)\)',
               lambda m: " QQ('%s','%s','%s','%s') " % tuple(_pt(g) for g in m.groups()), t)
    def mat(s):
        s = re.sub(r'U\^\\dagger\((.*?)\)', lambda m: " Ud('%s') " % _pt(m.group(1)), s)
        s = re.sub(r'U\((.*?)\)', lambda m: " Uu('%s') " % _pt(m.group(1)), s)
        s = s.replace(r'\big(', '(').replace(r'\big)', ')').replace(r'\Big(', '(').replace(r'\Big)', ')')
        s = re.sub(r'\s+', '', s)
        s = re.sub(r"\)(?=[U(])", ")@", s)
        return s
    def fd(m): return ' FD(%s,%s) ' % (mat(m.group(1)), mat(m.group(2)))
    t = re.sub(r'f\^\{hmn\}d\^\{hst\}\\big\[(.*?)\\big\]\^\{ns\}\\big\[(.*?)\\big\]\^\{tm\}', fd, t)
    def tr(m):
        c = m.group(1)
        if 'T^e' in c:
            parts = c.split('T^e')
            assert len(parts) == 3 and parts[0].strip() == '', c
            return ' QT(%s,%s) ' % (mat(parts[1]), mat(parts[2]))
        return ' TR(%s) ' % mat(c)
    t = re.sub(r'\{\\rm Tr\}\\big\\\{(.*?)\\big\\\}', tr, t)
    t = t.replace('N_c', ' N ')
    t = _frac(t)
    t = t.replace(r'\times', ' ')
    t = _brackets(t)
    t = t.replace(r'\Big', ' ').replace(r'\big', ' ')
    t = re.sub(r'\(N\^2-4\)', '(N**2-4)', t.replace(' ', ''))
    t = t.replace('N^2', 'N**2')
    # tokens
    tok = re.compile(r"(?:SIG|NN|DL|QQ|FD|QT|TR)\((?:[^()]|\((?:[^()]|\([^()]*\))*\))*\)|N\*\*2|N|i|\d+|[()+\-*/]")
    toks = tok.findall(t); rest = tok.sub('', t)
    assert rest.strip() == '', 'unparsed colour: ' + rest[:300]
    out = []
    for tk in toks:
        if out:
            L = out[-1]
            la = L == ')' or L[-1] == ')' and L[0] in 'SNDQFT' or re.fullmatch(r'N|N\*\*2|i|\d+', L)
            ra = tk == '(' or re.match(r'(SIG|NN|DL|QQ|FD|QT|TR)\(|N|i|\d', tk)
            if la and ra and L not in '(+-*/': out.append('*')
        out.append('1j' if tk == 'i' else tk)
    return ''.join(out)

if __name__ == '__main__':
    for lab in ('eq:s7-K3', 'eq:s7-K5a', 'eq:s7-K5b', 'eq:s7-KII', 'eq:s7-P1', 'eq:s7-K3b', 'eq:s7-KB', 'eq:s7-KA'):
        for k, v in kernels(lab).items(): print(lab, k, len(v), v[:160])
    for nm in ('I2b', 'I3', 'I5a', 'I5bA', 'I5bB', 'Q', 'II4a', 'II4b', 'O3b', 'A', 'B'):
        print(nm, colour_py(colour_block(nm))[:300])
