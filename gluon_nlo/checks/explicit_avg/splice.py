import re,sys
S='/tmp/claude-0/-home-user-correlations/138228ef-c8e1-57db-863f-e807c2602912/scratchpad'
fin='/home/user/correlations/gluon_nlo/paper/finite_section.tex'
s=open(fin).read(); i=s.index(r"\subsection{Average over a colour-singlet projectile}")
open(fin,'w').write(s[:i]+open(S+'/explicit/new_7273.tex').read())
P=S+'/work/Draft/draft.tex'; s=open(S+'/work/Draft/draft_before_explicit.tex').read()
f=open(fin).read()
f=f.replace(r"\ref{sec:BFKL}", r"\ref{subsec:bfkl}").replace(r"\ref{sec:JIMWLK}", r"\ref{subsec:jimwlk}")
a=f.index(r"\subsection{Average over a colour-singlet projectile}"); b=f.rindex(r"\endgroup")
f=f[:a]+"\\begingroup\\revon\n"+f[a:b]+"\\endgroup\n"+f[b:]
def blue_align(f,head,start=0):
    i=f.index(head,start); j=f.index(r"\begin{align}",i); k=f.index(r"\end{align}",j)+len(r"\end{align}")
    return f[:j]+"\\begingroup\\revon\n"+f[j:k]+"\n\\endgroup"+f[k:]
f=blue_align(f,r"\paragraph{Group I, term III.}")
f=blue_align(f,r"\paragraph{Group II, term IV.}")
q=f.index(r"\subsubsection*{Terms quadratic in the charges}")
f=blue_align(f,r"\paragraph{Group I, term V.}",q)
f=f.replace(r"""\subsection{Finite terms for $\Lambda\to0$ and $\vee\to\infty$}\label{subsec:finite_vee}""",
 r"""\subsection{Finite terms for $\Lambda\to0$ and $\vee\to\infty$}\label{subsec:finite_vee}
\rev{Compared with the previous version, Group I, term III contains the term with the operator $U(\v w)-U(\v y)$, the
upper limit of the $p^{+}$ integral of Group II, term IV is $\infty$, and the last term of the quadratic part of Group I,
term V is written as a $p^{+}$ integral. Subsections~\ref{subsec:finsinglet} and~\ref{subsec:finsum}, which average the
finite terms over a colour singlet projectile and assemble them, are new.}""")
f=re.sub(r"\\log(?![a-zA-Z])", r"\\ln", f)
i0=s.index(r"\begingroup\allowdisplaybreaks"+"\n"+r"\section{Finite terms}\label{sec:finite}"); i1=s.index(r"\section{Concluding remarks}\label{sec:conclusion}")
s=s[:i0]+f+"\n"+s[i1:]
open(P,'w').write(s)
