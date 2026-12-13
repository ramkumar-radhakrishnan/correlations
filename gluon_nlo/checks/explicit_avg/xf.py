import re
P=r"\\v [a-z]'?"
def sig(a,b,c): return r"d^{abc}\big\langle\big\{\rho^{a}(%s)\,\rho^{b}(%s)\,\rho^{c}(%s)\big\}_{\rm sym}\big\rangle"%(a,b,c)
def nn(a,b): return r"\big\langle\rho^{f}(%s)\,\rho^{f}(%s)\big\rangle"%(a,b)
def xf(s):
    s=re.sub(r"\\sigma\((%s),(%s),(%s)\)"%(P,P,P),lambda m:sig(*m.groups()),s)
    s=re.sub(r"(?<![A-Za-z\\])n\((%s),(%s)\)"%(P,P),lambda m:nn(*m.groups()),s)
    s=re.sub(r"\{\\rm Tr\}\\\{T\^\{h\}(.*?)D\^\{h\}(.*?)\\\}",lambda m:r"f^{hmn}\,d^{hst}\,\big[%s\big]^{ns}\big[%s\big]^{tm}"%(m.group(1).strip(),m.group(2).strip()),s)
    s=s.replace(r"\frac{2i\,N_{c}}",r"\frac{2N_{c}}").replace(r"\frac{i\,N_{c}}",r"\frac{N_{c}}")
    assert 'D^{h}' not in s and r'\sigma' not in s, s[:300]
    return s
def eqbody(src,label):
    i=src.index(r"\label{%s}"%label)+len(r"\label{%s}"%label); j=src.index(r"\end{align}",i)
    return src[i:j].strip()
