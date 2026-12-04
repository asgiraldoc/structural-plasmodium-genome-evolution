#!/usr/bin/env python3
"""PIR gene counts on the species tree; internal nodes = Wagner parsimony (not CAFE5)."""
import csv,re,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
src=open('scripts/16_parsimony.py').read()
exec(src.split("with open('02_tabla/parsimonia")[0])
c={k:int(v) for k,v in next(r for r in rows if r['family']=='PIR').items() if k!='family'}; solve(c)
lens=iter([])
def parse(s):
    tk=re.findall(r'[(),]|:[^(),]+|[^(),:]+',s); j=[0]
    def nd():
        n={'k':[],'n':'','l':0.0}
        if tk[j[0]]=='(':
            j[0]+=1
            while True:
                n['k'].append(nd())
                if tk[j[0]]==',': j[0]+=1
                else: break
            j[0]+=1
        else: n['n']=tk[j[0]]; j[0]+=1
        if j[0]<len(tk) and tk[j[0]][0]==':': n['l']=float(tk[j[0]][1:]); j[0]+=1
        return n
    return nd()
def copyl(a,b):
    a['l']=b['l']
    for x,y in zip(a['k'],b['k']): copyl(x,y)
copyl(R,parse(t))
names={'PbergheiANKA':'P. berghei ANKA','Pyoeliiyoelii17X':'P. yoelii 17X','Pchabaudichabaudi':'P. chabaudi','PvinckeivinckeiCY':'P. vinckei CY','PbrasilianumBolivianI':'P. brasilianum Bolivian I','PmalariaeUG01':'P. malariae UG01','PcoatH':'P. coatneyi H','PknowlesiH':'P. knowlesi H','PknowlesiMalayanPk1A':'P. knowlesi Malayan Pk1A','Pfragile':'P. fragile','PcyBerok':'P. cynomolgi Berok','PcynM':'P. cynomolgi M','Pinui':'P. inui','PvSY56':'P. vivax-like SY56','PvivaxP01':'P. vivax P01','PvivaxPAM':'P. vivax PAM','Pgonderi':'P. gonderi','Poc221':'P. ovale curtisi','Pow222':'P. ovale wallikeri'}
fig,ax=plt.subplots(figsize=(11,9)); y=[0]
def draw(n,x0):
    x=x0+n['l']
    if not n['k']:
        n['y']=y[0]; y[0]+=1; hit=n['n'] in ('Pfragile','Pinui')
        ax.text(x+0.015,n['y'],f"$\\it{{{names[n['n']].replace(' ','~',1).split(' ')[0]}}}$"+''.join(' '+w for w in names[n['n']].replace(' ','~',1).split(' ')[1:])+f"  ({c[n['n']]})",va='center',fontsize=10,color='#c0392b' if hit else 'black',fontweight='bold' if hit else 'normal')
    else:
        for k in n['k']: draw(k,x)
        ys=[k['y'] for k in n['k']]; n['y']=sum(ys)/2; ax.plot([x,x],[min(ys),max(ys)],'k',lw=1)
        a,b=n['r']; ax.text(x-0.004,n['y']-0.12,str(a) if a==b else f'{a}-{b}',ha='right',va='bottom',fontsize=7.5,color='#1f4e79')
    ax.plot([x0,x],[n['y']]*2,color='#c0392b' if n['n'] in ('Pfragile','Pinui') else 'k',lw=2 if n['n'] in ('Pfragile','Pinui') else 1)
draw(R,0); ax.set_xlim(-0.08,1.45); ax.axis('off'); ax.invert_yaxis()
ax.set_title('PIR gene counts (tips) and ancestral states by Wagner parsimony (nodes)',fontsize=12)
for tx in ax.texts: tx.set_text(tx.get_text().replace('vivax-like','vivax\text{-}like'))
for e in ('pdf','png'): fig.savefig(f'04_cafe/plots/PIR_parsimony.{e}',dpi=300,bbox_inches='tight')
