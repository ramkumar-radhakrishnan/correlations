import json,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'serif','mathtext.fontset':'cm','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#666666','axes.labelcolor':'#191919','xtick.color':'#666666','ytick.color':'#666666'})
B,O,T='#257de0','#f47230','#00b894'; fig,(a,b)=plt.subplots(1,2,figsize=(7.2,3.1))
GH={(w,tuple(r['label'])):r['H'] for w in('dphi','pt') for r in json.load(open('out_obsgluon_%s.json'%w))}
d=[r for r in json.load(open('out_dphi.json')) if ('dphi',tuple(r['label'])) in GH]; p=json.load(open('out_pt.json')); x=sorted({r['label'][0] for r in d}); GL={(w,tuple(r['label'])):r['G'] for w in('dphi','pt') for r in json.load(open('out_gluon_%s.json'%w))}
for w,D in(('dphi',d),('pt',p)):
    for r in D: r['G']=GL[w,tuple(r['label'])]; r['H']=GH[w,tuple(r['label'])]; r['NLO']+=r['G']+r['H']; r['K']=r['NLO']/r['LO']
g=lambda key,m:np.array([r[key] for X in x for r in d if r['label']==[X,m]])*1e10
for key,c,ls in(('LO',O,'--'),('NLO',B,'-'),('H','#666666','-.'),('G',T,':')):
    v=[g(key,m) for m in(.5,1,2)]; a.fill_between(x,np.min(v,0),np.max(v,0),color=c,alpha=.18 if key in('LO','NLO') else 0,lw=0); a.plot(x,v[1],ls,color=c,lw=2,label={'G':'incoming gluon','H':'observed gluon'}.get(key,key))
a.set_xlabel(r'$\Delta\phi$'); a.set_ylabel(r'$d\sigma/(S_\perp dy_\gamma dy_h d^2k\,d^2p_h)$  [$10^{-10}$ GeV$^{-4}$]'); a.set_ylim(0,34); a.set_xlim(.8,np.pi); a.set_xticks([1,1.5,2,2.5,np.pi],['1','1.5','2','2.5',r'$\pi$'])
a.legend(frameon=False,labelcolor='#191919',loc='upper center',ncol=2); a.set_title(r'(a) $|k|=5$, $|p_h|=4$ GeV',fontsize=10,loc='left')
ks=sorted({r['label'][0] for r in p}); dps=sorted({r['label'][1] for r in p})
for dp,c,ls,t in((dps[1],B,'-',r'$\Delta\phi=\pi$'),(dps[0],O,'--',r'$\Delta\phi=2.4$')):
    v=[[r['K'] for k in ks for r in p if r['label']==[k,dp,m]] for m in(.5,1,2)]; b.fill_between(ks,np.min(v,0),np.max(v,0),color=c,alpha=.18,lw=0); b.plot(ks,v[1],ls,color=c,lw=2,marker='o',ms=5,mec='white',label=t)
b.axhline(1,color='#666666',lw=.8); b.set_xlabel(r'$|k|$ [GeV]   ($|p_h|=0.8\,|k|$)'); b.set_ylabel(r'$K=$ NLO / LO'); b.set_ylim(0,4.5); b.legend(frameon=False,labelcolor='#191919'); b.set_title('(b) K-factor',fontsize=10,loc='left')
fig.tight_layout(w_pad=2); fig.savefig('../figures/numerics.pdf')
