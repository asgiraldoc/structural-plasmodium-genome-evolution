#!/usr/bin/env python3
"""Marca PIR: dominio PF05795/PF06022; se propaga a un OG si >=50% de sus genes lo tienen, salvo genes con otro dominio Pfam."""
import csv, glob, collections
R='/path/to/home/PfragilePinui'; PIR={'PF05795','PF06022'}
og_file=sorted(glob.glob(R+'/CAFE5/01_orthofinder/Results*/Orthogroups/Orthogroups.tsv'))[-1]
pf={}
for r in csv.DictReader(open(R+'/DupGen/ipr/gene_annotation.tsv'),delimiter='\t'):
    pf[r['protein']]={x for x in r['Pfam'].split(';') if x}
rd=csv.reader(open(og_file),delimiter='\t'); species=next(rd)[1:]
genes={g:s for s in species for g in [l[1:].split()[0] for l in open(f'{R}/CAFE5/proteomes/{s}.faa') if l[0]=='>']}
dom={g for g in genes if pf.get(g,set())&PIR}; maj=set(dom); anym=set(dom); detail=[]
for row in rd:
    m=[x.strip() for c in row[1:] for x in c.split(',') if x.strip()]
    k=sum(g in dom for g in m)
    if not k: continue
    frac=k/len(m); add=[g for g in m if g not in dom and not pf.get(g)]
    anym.update(m)
    if frac>=0.5: maj.update(add)
    detail.append((row[0],len(m),k,round(frac,3),len(add) if frac>=0.5 else 0))
with open('00_pir/pir_genes.tsv','w') as o:
    o.write('gene\tspecies\tevidence\n')
    for g in sorted(maj): o.write(f"{g}\t{genes[g]}\t{'Pfam_domain' if g in dom else 'orthogroup_majority'}\n")
with open('00_pir/pir_orthogroups.tsv','w') as o:
    o.write('orthogroup\tgenes\twith_domain\tfraction\tadded\n'); [o.write('\t'.join(map(str,d))+'\n') for d in detail]
C=[collections.Counter(genes[g] for g in s) for s in (dom,maj,anym)]
with open('00_pir/pir_counts.tsv','w') as o:
    o.write('species\tdomain_only\tmajority_rule\tany_member\n')
    for s in species: o.write(f'{s}\t{C[0][s]}\t{C[1][s]}\t{C[2][s]}\n')
print('OG con PIR',len(detail),'| OG >=50%',sum(d[3]>=0.5 for d in detail))
print(open('00_pir/pir_counts.tsv').read())
