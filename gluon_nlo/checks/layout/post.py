import re, sys
t=open(sys.argv[1]).read()
t=t.replace(r'\bibliographystyle{JHEP}', r'\bibliographystyle{JHEP}'+'\n'+r'\allowdisplaybreaks',1)
ENV=r'(align\*?|equation\*?|eqnarray\*?|gather\*?|multline\*?)'
t,nb=re.subn(r'\n[ \t]*\n(?:[ \t]*\n)*([ \t]*\\begin\{'+ENV+r'\})', r'\n\1', t)
t,nf=re.subn(r'\\begin\{figure\}\[h\]', r'\\begin{figure}[t]', t)
t,nn=re.subn(r'\\newpage[ \t]*\n(?=\s*\\section)', '', t)
t,nc=re.subn(r'\n[ \t]*\n([ \t]*\n)+', '\n\n', t)
t=re.sub(r'[ \t]+\n','\n',t)
old=r"""We write the evolution of the valence charge correlator Eq.~\eqref{eq:BFKLrhorho}, as
$\frac{d}{dY}\langle\rho^{f}(\v x)\rho^{f}(\v y)\rangle=-H_{\rm BFKL}\,\langle\rho^{f}(\v x)\rho^{f}(\v y)\rangle$. The BFKL Hamiltonian acts on the projectile correlator as"""
new=r"""We write Eq.~\eqref{eq:BFKLrhorho} as $d\langle\rho^{f}(\v x)\rho^{f}(\v y)\rangle/dY=-H_{\rm BFKL}\,\langle\rho^{f}(\v x)\rho^{f}(\v y)\rangle$.
The BFKL Hamiltonian acts on the projectile correlator as"""
assert t.count(old)==1; t=t.replace(old,new)
t=t.replace('valenec','valence')
open(sys.argv[2],'w').write(t)
print('blank-before',nb,'figs',nf,'newpage',nn,'collapsed',nc)
