#!/usr/bin/env python3
"""Cada multifamilia como PIR: semillas (dominio o nombre GFF) + todo su OG, sin genes con dominios ajenos
ni OG donde la mayoria tiene dominios ajenos. PIR conserva su definicion aprobada."""
import re,csv,glob,collections,os
from urllib.parse import unquote
R='/path/to/home/PfragilePinui'
src=open(R+'/DupGen/scripts/prep_inputs.py').read()
P=R+'/geneBrigde/proteomes_clado/'; W='/path/to/home/webpage/plasmoDB/'; F='/path/to/home/PcoatPknow/finalGenomes/'
SP=eval(src[src.index('SP={')+3:src.index('\nOUT=')])
d=dict(l.rstrip('\n').split('\t',1) for l in open(R+'/DupGen/ipr/term_descriptions.tsv'))
FAM={'MSP7':(r'MSP7',r'merozoite surface protein 7|\bMSP7'),
'MSP3':(None,r'merozoite surface protein 3\b|\bMSP3(\.\d+)?\b'),
'SERA':(r'serine.repeat antigen',r'serine.repeat antigen|\bSERA\d*\b'),
'6-Cys':(r's48/45',r'6-cysteine protein'),
'PHIST':(r'RESA N-terminal|PHIST',r'PHIST'),
'Trp-rich':(r'Tryptophan.threonine',r'tryptophan.rich|\bTRAg|Pv-fam-a\b'),
'DBP_EBL':(r'Duffy.antigen binding|Duffy binding',r'duffy.binding|erythrocyte.binding (antigen|ligand|protein)'),
'RBP':(r'reticulocyte.binding',r'reticulocyte.binding|\bRBP\d'),
'ETRAMP':(r'ETRAMP|early transcribed membrane',r'early transcribed membrane|ETRAMP'),
'Fam-L_M':(r'Fam-L',r'\bfam-[lm]\b'),
'MSP10_like':(None,r'merozoite surface protein 10\b|\bMSP10\b'),
'MACPF':(r'MAC/Perforin',r'perforin.like protein')}
sp=sorted(x[:-4] for x in os.listdir('proteomes') if x.endswith('.faa'))
spec={l[1:].split()[0]:s for s in sp for l in open(f'proteomes/{s}.faa') if l[0]=='>'}
dom={r['protein']:{x for x in (r['Pfam']+';'+r['InterPro']).split(';') if x} for r in csv.DictReader(open(R+'/DupGen/ipr/gene_annotation.tsv'),delimiter='\t') if r['protein'] in spec}
prod={}
for s in sp:
    for l in open(SP[s][2]):
        m=re.search(r'ID=([^;\n]+)',l); p=re.search(r'(?:product|description)=([^;\n]+)',l)
        if not m or not p: continue
        i=re.sub(r':pep$','',m.group(1)); t=unquote(unquote(p.group(1))); k_=re.search(r'term=([^;]+)',t); t=k_.group(1) if k_ else t
        for k in (i,i+'.1',re.sub(r'\.\d+$','',i)):
            if k in spec: prod.setdefault(k,t)
rd=csv.reader(open(glob.glob('01_orthofinder/Results*/Orthogroups/Orthogroups.tsv')[0]),delimiter='\t'); next(rd)
OG={row[0]:[x.strip() for c in row[1:] for x in c.split(',') if x.strip()] for row in rd}
pir={r['gene'] for r in csv.DictReader(open('00_pir/pir_genes_final.tsv'),delimiter='\t')}
fam={}; rows=[]
for k,(pd_,pg) in FAM.items():
    ids={i for i,n in d.items() if pd_ and re.search(pd_,n,re.I)}
    seedD={g for g,x in dom.items() if x&ids}-pir
    seedN={g for g,t in prod.items() if re.search(pg,t,re.I)}-pir
    seeds=seedD|seedN
    c=collections.Counter(x for g in seeds for x in dom.get(g,())); own=ids|{x for x,n in c.items() if n>=0.3*max(1,len(seeds))}
    sel=set(seeds); dropped=[]
    for og,m in OG.items():
        if not set(m)&seeds: continue
        foreign=[g for g in m if g not in seeds and (dom.get(g,set())-own or g in pir)]
        if len(foreign)>0.5*len(m): dropped.append(og); continue
        sel|={g for g in m if g not in foreign}
    fam[k]=sel; rows.append((k,len(seedD),len(seedN),len(sel),len(dropped)))
fam={'PIR':pir,**fam}
with open('02_tabla/multigene_genes.tsv','w') as o:
    o.write('family\tgene\tspecies\n'); [o.write(f'{k}\t{g}\t{spec[g]}\n') for k,v in fam.items() for g in sorted(v)]
with open('02_tabla/multigene_counts.tsv','w') as o:
    o.write('family\t'+'\t'.join(sp)+'\n')
    for k,v in fam.items():
        c=collections.Counter(spec[g] for g in v); o.write(k+'\t'+'\t'.join(str(c[s]) for s in sp)+'\n')
print('familia, semillas_dominio, semillas_nombre, total, OG_descartados'); [print(*r) for r in rows]
ov=collections.Counter(tuple(sorted((a,b))) for a in fam for b in fam if a<b for g in fam[a]&fam[b]); print('solapes',dict(ov))
rod={'PbergheiANKA','Pyoeliiyoelii17X','Pchabaudichabaudi','PvinckeivinckeiCY'}
show=['PvinckeivinckeiCY','PbergheiANKA','Pfragile','PcoatH','PknowlesiH','PcynM','Pinui','PvivaxP01','Pgonderi','PmalariaeUG01']
print('fam',*[s[:8] for s in show],'ambos_lados')
for k,v in fam.items():
    c=collections.Counter(spec[g] for g in v); print(k,*[c[s] for s in show],bool(any(c[s] for s in rod) and any(c[s] for s in sp if s not in rod)))
