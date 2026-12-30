#!/usr/bin/env python3
"""s7s_prefactors.py -- reads from ../sec7_finite_simplified.tex the numerical prefactor of every term (the factor between
the '=' and the first integral) and (a) compares the prefactor of each operator with that of its average, (b) compares it
with the prefactor of the draft equation it replaces, transcribed from the PDF, after the conversion dp^+ = k^+ dxi and the
p^+ integral done with Eq. (s7-E) where the simplified form does it (factor 1/(2 pi) from dp^+/(2 pi), k^+ from dp^+).
Usage: python3 -I s7s_prefactors.py   (log: s7s_prefactors.log)"""
import os, re, sys
from fractions import Fraction as F
from math import pi
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import s7s_tex as TX

def first_rel(t, start=0):
    d = 0
    for k in range(start, len(t)):
        c = t[k]
        if c == '{': d += 1
        elif c == '}': d -= 1
        elif c == '=' and d == 0: return k
    raise ValueError(t[:80])

def pref(label, avg=False):
    t = TX._strip(TX.align_by_label(label))
    t = t.replace(r'\notag', '').replace('&', '').replace('\\\\', '')
    t = t[first_rel(t) + 1:]
    m = re.search(r'\\int', t)
    return re.sub(r'\s+|\\,', '', t[:m.start()])

def val(p, gsym='g', Nc=3.0, kp=1.7):
    """numerical value of a prefactor string like -\\frac{1}{(2\\pi)^3}\\frac{ig^4f^{abd}}{8\\pi^5}\\frac{1}{k^+}"""
    q = p.replace('f^{abd}', '').replace('\\pi', '*pi').replace('k^+', '*kp').replace('N_c', '*Nc').replace('g^4', '*g4').replace('g^2', '*g2')
    q = q.replace('i*', '1j*').replace('{i', '{1j').replace('\\frac{', '((').replace('}{', ')/(').replace('}', '))')
    q = re.sub(r'\^(\d)', r'**\1', q)
    q = q.replace('((*', '((1*').replace('(*', '(1*').replace(')(', ')*(')
    q = re.sub(r'\)\(', ')*(', q)
    if q.startswith('*'): q = q[1:]
    q = q.replace('-((', '-1*((').replace('+((', '+1*((')
    return eval(q, {'pi': pi, 'kp': kp, 'Nc': Nc, 'g4': 1.0, 'g2': 1.0})

pairs = [('eq:s7-I2b', 'eq:s7-I2b-avg'), ('eq:s7-I3', 'eq:s7-I3-avg'), ('eq:s7-I5a', 'eq:s7-I5a-avg'), ('eq:s7-I5b', 'eq:s7-I5b-avg'),
         ('eq:s7-II1q', 'eq:s7-II1q-avg'), ('eq:s7-II4', 'eq:s7-II4-avg'), ('eq:s7-NA', 'eq:s7-NA-avg'),
         ('eq:s7-III3b', None), ('eq:s7-NB', None)]
worst = 0
print('(a) operator and average have the same prefactor (strings read from the .tex):')
for a, b in pairs:
    if b is None:
        print('  %-14s %-58s (average given through its colour operator, same equation)' % (a, pref(a))); continue
    pa, pb = pref(a), pref(b, avg=True)
    pa_ = pa.replace(r'f^{abd}', '')
    ok = (pa_ == pb)
    print('  %-14s %-58s %-14s %s  %s' % (a, pa, b, pb, 'same' if ok else 'DIFFERENT'))
    worst = max(worst, 0 if ok else 1)
# (b) draft prefactors (transcribed from the PDF), with the conversion factor the simplified form needs
kp = 1.7
draft = [  # label, draft eq, draft prefactor value, conversion, note
    ('eq:s7-I2b', '(7.7)', -1/(2*pi)**3 * 1/(64*pi**6) / kp, 1.0, 'same form'),
    ('eq:s7-I3', '(7.10) 1st', 1/(2*pi)**3 * 1j/(8*pi**5) / kp, 1.0, 'same form'),
    ('eq:s7-I3', '(7.10) 2nd', -1/(2*pi)**3 * 1j/(4*pi**4) / kp, 1/(2*pi) * (-1),
     'int_0^{k+} dp+/(2pi) [1/p+]_+ = (1/2pi) int_0^1 dxi [1/xi]_+ ; sign of the term in K_(3w) = -E'),
    ('eq:s7-I5a', '(7.13)', 1/(2*pi)**3 * 1j/(16*pi**4) / kp**2, kp/(2*pi), 'int_0^{k+} dp+/(2pi) = (k+/2pi) int_0^1 dxi'),
    ('eq:s7-I5b', '(7.15)', 1/(2*pi)**3 * 1/(8*pi**4) / kp**2, kp/(2*pi), 'int_0^{k+} dp+/(2pi) = (k+/2pi) int_0^1 dxi'),
    ('eq:s7-II1q', '(7.21)-(7.25)', 1/(2*pi)**3 * 1/(8*pi**5) / kp, 1.0, 'same form'),
    ('eq:s7-II4', '(7.31) 1st', 1/(2*pi)**3 * 3.0/(4*pi**3) / kp, 1.0, 'same form (N_c = 3 in both)'),
    ('eq:s7-NA', '(7.45)', -1/(2*pi)**3 * 1j/(16*pi**5) / kp, 1.0, 'same form'),
    ('eq:s7-NB', '(7.48)', 1/(2*pi)**3 * 1j/(8*pi**4) / kp, 1.0, 'same form'),
]
print('(b) prefactor of the simplified term = draft prefactor x conversion factor:')
for lab, d, dv, conv, note in draft:
    p = pref(lab); v = val(p, kp=kp)
    dev = abs(v - dv * conv) / abs(dv * conv)
    worst = max(worst, dev)
    print('  %-12s %-14s %-48s value %.6e%+.6ej  draft x conv %.6e%+.6ej  rel dev %.1e   [%s]' % (lab, d, p, v.real, v.imag, (dv*conv).real, (dv*conv).imag, dev, note))
print('=== largest deviation %.1e -> %s' % (worst, 'ALL OK' if worst < 1e-12 else 'CHECK'))
