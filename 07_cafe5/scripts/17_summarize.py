#!/usr/bin/env python3
"""Familias con cambio significativo (p de familia y de rama < 0.05, salida CAFE5) por rama terminal."""
import csv,sys
def rd(f): 
    r=list(csv.reader(open(f),delimiter='\t')); h=r[0]; return h,{x[0]:dict(zip(h[1:],x[1:])) for x in r[1:] if x}
def go(d,pre):
    h,ch=rd(f'{d}/{pre}_change.tab'); _,pr=rd(f'{d}/{pre}_branch_probabilities.tab')
    fr={l.split('\t')[0]:l.split('\t')[1] for l in open(f'{d}/{pre}_family_results.txt') if not l.startswith('#')}
    sig={k for k,v in fr.items() if float(v)<0.05}
    out={}
    for c in h[1:]:
        up=[];dn=[]
        for f in sig:
            p=pr.get(f,{}).get(c,'N/A')
            try: p=float(p)
            except: continue
            v=int(ch[f][c])
            if p<0.05 and v: (up if v>0 else dn).append((f,v))
        out[c]=(up,dn)
    return len(sig),out
n,o=go('04_cafe/runs/k3_p_r1','Gamma')
print('ortogrupos con p<0.05:',n)
with open('04_cafe/cambios_significativos_por_rama.tsv','w') as w:
    w.write('branch\tfamily\tchange\n')
    for c,(u,d) in o.items():
        for f,v in u+d: w.write(f'{c}\t{f}\t{v}\n')
for c,(u,d) in o.items():
    if any(x in c for x in ('Pfragile','Pinui','PcoatH','PvSY56','PcynM<','Pgonderi')): print(c,'expansiones',len(u),'contracciones',len(d))
h,ch=rd('04_cafe/multi/pequenas/Base_change.tab'); _,pr=rd('04_cafe/multi/pequenas/Base_branch_probabilities.tab')
print('--- multifamilias (modelo base, lambda fija): cambio(p) en ramas fragile e inui')
for f in ch:
    for c in h[1:]:
        if c.startswith(('Pfragile','Pinui')): print(f,c,ch[f][c],pr.get(f,{}).get(c))
