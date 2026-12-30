#!/usr/bin/env python3
"""s7s_samemath.py -- verifies that the layout pass (s7s_layout.py and the manual line breaks) changed only the
layout of the equations: the two files, with alignment points, \\notag, \\\\, \\quad/\\qquad, \\times inserted at a
row start, comment lines and white space removed, are identical.
Usage: python3 -I s7s_samemath.py OLD.tex NEW.tex"""
import re, sys
def norm(t):
    t = '\n'.join(l for l in t.split('\n') if not l.lstrip().startswith('%%'))
    t = t.replace(r'\notag', '').replace('&', '')
    t = re.sub(r'\\\\(\s*)(\\q*quad)*\s*\\times', r'\\\\', t)   # '\qquad\times' added at a new row start
    t = t.replace('\\\\', '')
    t = re.sub(r'\\q*quad', '', t).replace(r'\,', '')   # thin spaces
    return re.sub(r'\s+', '', t)
a, b = (open(f).read() for f in sys.argv[1:3])
na, nb = norm(a), norm(b)
if na == nb:
    print('layout only: normalised texts identical (%d characters)' % len(na))
else:
    i = next(k for k in range(min(len(na), len(nb))) if na[k] != nb[k])
    print('DIFFERENCE at %d:\nold: %s\nnew: %s' % (i, na[i-80:i+80], nb[i-80:i+80])); sys.exit(1)
