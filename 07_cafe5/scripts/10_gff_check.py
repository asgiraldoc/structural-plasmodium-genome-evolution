#!/usr/bin/env python3
"""Cruza genes con nombre PIR/VIR/CIR/KIR/BIR/YIR en el GFF contra el conjunto PIR final."""
import re,csv,collections,os
from urllib.parse import unquote
R='/path/to/home/PfragilePinui'
src=open(R+'/DupGen/scripts/prep_inputs.py').read()
P=R+'/geneBrigde/proteomes_clado/'; W='/path/to/home/webpage/plasmoDB/'; F='/path/to/home/PcoatPknow/finalGenomes/'
SP=eval(src[src.index('SP={')+3:src.index('\nOUT=')])
S={r['gene'] for r in csv.DictReader(open('00_pir/pir_genes_final.tsv'),delimiter='\t')}
rem={r['gene'] for r in csv.DictReader(open('00_pir/pir_removed.tsv'),delimiter='\t')}
rows=[]; miss=[]
for f in sorted(os.listdir('proteomes')):
    if not f.endswith('.faa'): continue
    s=f[:-4]; ids={l[1:].split()[0] for l in open('proteomes/'+f) if l[0]=='>'}; prod={}
    for l in open(SP[s][2]):
        m=re.search(r'ID=([^;\n]+)',l); d=re.search(r'(?:product|description)=([^;\n]+)',l)
        if not m or not d: continue
        i=re.sub(r':pep$','',m.group(1)); t=unquote(unquote(d.group(1))); k_=re.search(r'term=([^;]+)',t); t=k_.group(1) if k_ else t
        for k in (i,i+'.1',re.sub(r'\.\d+$','',i)):
            if k in ids: prod.setdefault(k,t)
    named={g for g,t in prod.items() if re.search(r'\b(PIR|VIR|CIR|KIR|BIR|YIR)\b(?! *domain)',t) and not re.search('CBF1|co-repressor',t)}
    mine=S&ids; out=named-mine
    rows.append((s,len(ids),len(prod),len(mine),len(named),len(named&mine),len(out),len(mine-named)))
    miss+=[(s,g,prod[g],int(g in rem)) for g in out]
with open('00_pir/gff_check.tsv','w') as o:
    o.write('species\tproteins\twith_product\tPIR_set\tGFF_named_PIR\tboth\tGFF_only\tset_only\n'); [o.write('\t'.join(map(str,r))+'\n') for r in rows]
with open('00_pir/gff_only_genes.tsv','w') as o: [o.write('\t'.join(map(str,r))+'\n') for r in miss]
print(open('00_pir/gff_check.tsv').read())
for s in ('Pfragile','Pinui'): print(s,[(m[1],m[2][:40]) for m in miss if m[0]==s][:8])
