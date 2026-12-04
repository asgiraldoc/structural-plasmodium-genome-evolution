#!/usr/bin/env python3
"""Productos GFF y especies de los genes sin dominio en OG con <20% de dominio PIR."""
import csv,glob,collections,re
from urllib.parse import unquote
R='/path/to/home/PfragilePinui'
src=open(R+'/DupGen/scripts/prep_inputs.py').read()
P=R+'/geneBrigde/proteomes_clado/'; W='/path/to/home/webpage/plasmoDB/'; F='/path/to/home/PcoatPknow/finalGenomes/'
SP=eval(src[src.index('SP={')+3:src.index('\nOUT=')])
low={r['orthogroup'] for r in csv.DictReader(open('00_pir/auditoria_OG.tsv'),delimiter='\t') if float(r['PIR_fraction'])<0.2 and r['orthogroup']!='OG0000004'}
rd=csv.reader(open(sorted(glob.glob('01_orthofinder/Results*/Orthogroups/Orthogroups.tsv'))[-1]),delimiter='\t'); sp=next(rd)[1:]
ann={r['protein']:r['Pfam'] for r in csv.DictReader(open(R+'/DupGen/ipr/gene_annotation.tsv'),delimiter='\t')}
G={}
for row in rd:
    if row[0] in low:
        for s,c in zip(sp,row[1:]):
            for g in c.split(','):
                g=g.strip()
                if g and not ann.get(g): G[g]=(s,row[0])
prod={}
for s in {v[0] for v in G.values()}:
    want={g for g,v in G.items() if v[0]==s}
    for l in open(SP[s][2]):
        if 'product=' not in l and 'description=' not in l: continue
        m=re.search(r'ID=([^;\n]+)',l); d=re.search(r'(?:product|description)=([^;\n]+)',l)
        if not m or not d: continue
        i=m.group(1); i=re.sub(r':pep$','',i)
        txt=unquote(unquote(d.group(1))); t=re.search(r'term=([^;]+)',txt); txt=t.group(1) if t else txt
        for k in (i,i+'.1',re.sub(r'\.\d+(:.*)?$','',i)):
            if k in want: prod.setdefault(k,txt)
def cls(t):
    if re.search(r'\b(PIR|VIR|CIR|KIR|BIR|YIR)\b|interspersed repeat',t or '',re.I): return 'PIR'
    if not t or re.search('unknown function|hypothetical|unspecified',t,re.I): return 'sin_nombre'
    return 'otro_nombre'
C=collections.Counter(cls(prod.get(g)) for g in G); print('genes',len(G),dict(C))
for og in sorted(low):
    x=[g for g,v in G.items() if v[1]==og]
    print(og,len(x),dict(collections.Counter(cls(prod.get(g)) for g in x)),collections.Counter(prod.get(g,'-')[:45] for g in x).most_common(2),collections.Counter(G[g][0] for g in x).most_common(3))
