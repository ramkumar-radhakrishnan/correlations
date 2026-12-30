#!/usr/bin/env python3
"""s7s_layout_manual.py -- line breaks set by hand in rows that the automatic pass (s7s_layout.py) skips because a
%<COLOUR ...> marker sits inside the row.  Only \\notag\\\\, &, \\qquad and \\times are inserted (and thin spaces
dropped); s7s_samemath.py verifies that the mathematics is unchanged.  Usage: python3 -I s7s_layout_manual.py"""
import os
TEX = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'sec7_finite_simplified.tex')
s = open(TEX).read()
BR = '\\notag\\\\\n'
def rep(a, b):
    global s
    assert s.count(a) == 1, a[:70]
    s = s.replace(a, b)
# I.III average, last contact line
rep(r"\big\langle\rho^f(\mathbf y)\,\rho^f(\mathbf x)\big\rangle\,{\rm Tr}\big\{T^eU^\dagger(\mathbf x)\big(U(\mathbf v)-U(\mathbf y)\big)T^e\big(U^\dagger(\mathbf y)-U^\dagger(\mathbf w')\big)U(\mathbf x)\big\}\bigg\}" + "\n%</COLOUR>",
    r"\big\langle\rho^f(\mathbf y)\,\rho^f(\mathbf x)\big\rangle" + BR + r"&\qquad\qquad\times{\rm Tr}\big\{T^eU^\dagger(\mathbf x)\big(U(\mathbf v)-U(\mathbf y)\big)T^e\big(U^\dagger(\mathbf y)-U^\dagger(\mathbf w')\big)U(\mathbf x)\big\}\bigg\}" + "\n%</COLOUR>")
# I.V quadratic average, second colour structure
rep(r"\frac{(\mathbf y-\mathbf x)\cdot\mathcal K(\mathbf y-\mathbf z)}{(\mathbf x-\mathbf z)^2}\Big]" + "\n%<COLOUR I5bB>",
    r"\frac{(\mathbf y-\mathbf x)\cdot\mathcal K(\mathbf y-\mathbf z)}{(\mathbf x-\mathbf z)^2}\Big]" + BR + r"&\qquad\qquad\times" + "\n%<COLOUR I5bB>")
# Q, last row
rep(r"U(\mathbf z)\big\}-{\rm Tr}\big\{T^eU^\dagger(\mathbf z)\big(U(\mathbf x')-U(\mathbf z)\big)T^e\big(U^\dagger(\mathbf w)-U^\dagger(\mathbf z)\big)U(\mathbf z)\big\}\,." + "\n%</COLOUR>",
    r"U(\mathbf z)\big\}" + BR + r"&\quad-{\rm Tr}\big\{T^eU^\dagger(\mathbf z)\big(U(\mathbf x')-U(\mathbf z)\big)T^e\big(U^\dagger(\mathbf w)-U^\dagger(\mathbf z)\big)U(\mathbf z)\big\}\,." + "\n%</COLOUR>")
# II.IV average, second part
rep(r"\cdot\mathcal K(\mathbf x'-\mathbf z)\,\frac{1}{N_c^2-1}\,\big\langle\rho^f(\mathbf x')\,\rho^f(\mathbf x)\big\rangle\," + "\n%<COLOUR II4b>",
    r"\cdot\mathcal K(\mathbf x'-\mathbf z)" + BR + r"&\qquad\times\frac{1}{N_c^2-1}\,\big\langle\rho^f(\mathbf x')\,\rho^f(\mathbf x)\big\rangle\," + "\n%<COLOUR II4b>")
# O3b average
rep(r"\big\langle\mathcal O^{(\mathbf v)}_{(3b)}\big\rangle=\frac{1}{N_c^2-1}\,\big\langle\rho^f(\mathbf x')\,\rho^f(\mathbf x)\big\rangle\Big[" + "\n%<COLOUR O3b>\n" + r"N_c\,{\rm Tr}\big\{\big(U^\dagger(\mathbf v)-U^\dagger(\mathbf x')\big)\big(U(\mathbf x)-U(\mathbf z)\big)\big\}-{\rm Tr}",
    r"\big\langle\mathcal O^{(\mathbf v)}_{(3b)}\big\rangle&=\frac{1}{N_c^2-1}\,\big\langle\rho^f(\mathbf x')\,\rho^f(\mathbf x)\big\rangle\Big[" + "\n%<COLOUR O3b>\n" + r"N_c\,{\rm Tr}\big\{\big(U^\dagger(\mathbf v)-U^\dagger(\mathbf x')\big)\big(U(\mathbf x)-U(\mathbf z)\big)\big\}" + BR + r"&\qquad-{\rm Tr}")
# O_B average: first row and last row
a = "\\big\\langle\\mathcal O^{(\\mathbf v)}_{\\rm B}\\big\\rangle&=\n%<COLOUR B>\n\\frac{2N_c}{(N_c^2-4)(N_c^2-1)}\\,d^{abc}\\big\\langle\\big\\{\\rho^a(\\mathbf x')\\,\\rho^b(\\mathbf y)\\,\\rho^c(\\mathbf x)\\big\\}_{\\rm sym}\\big\\rangle\\Big["
rep(a, a[:-len("\\Big[")] + BR + "&\\qquad\\times\\Big[")
rep(r"U(\mathbf w)\big\}-N_c\,{\rm Tr}\big\{\big(U^\dagger(\mathbf v)-U^\dagger(\mathbf x')\big)\big(U(\mathbf w)-U(\mathbf x)\big)\big\}\Big]\,." + "\n%</COLOUR>",
    r"U(\mathbf w)\big\}" + BR + r"&\qquad-N_c\,{\rm Tr}\big\{\big(U^\dagger(\mathbf v)-U^\dagger(\mathbf x')\big)\big(U(\mathbf w)-U(\mathbf x)\big)\big\}\Big]\,." + "\n%</COLOUR>")
# Group II term I, quadratic, operator and average: first row
for b in (r"\sum_{j=c}^{g}\frac{d^3N^{\rm (II)}_{(1j)}}{d^3k}=\frac{1}{(2\pi)^3}\,\frac{g^4}{8\pi^5}\,\frac{1}{k^+}\int_{\mathbf z,\mathbf w,\mathbf w',\mathbf x,\mathbf x'}e^{-i\mathbf k\cdot(\mathbf w-\mathbf w')}\,",
          r"\sum_{j=c}^{g}\Big\langle\frac{d^3N^{\rm (II)}_{(1j)}}{d^3k}\Big\rangle=\frac{1}{(2\pi)^3}\,\frac{g^4}{8\pi^5}\,\frac{1}{k^+}\int_{\mathbf z,\mathbf w,\mathbf w',\mathbf x,\mathbf x'}e^{-i\mathbf k\cdot(\mathbf w-\mathbf w')}\,"):
    rep(b, b.replace(r"=\frac{1}{(2\pi)^3}", r"&=\frac{1}{(2\pi)^3}") + BR + r"&\qquad\times")
open(TEX, 'w').write(s)
print('manual line breaks inserted')
