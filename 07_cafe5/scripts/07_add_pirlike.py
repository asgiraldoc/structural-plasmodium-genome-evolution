#!/usr/bin/env python3
"""Agrega el grupo A (OG PIR-like que el GFF anota como PIR) a la definicion principal y fija conteos y sensibilidades."""
import csv,glob,collections
S={r['gene']:r for r in csv.DictReader(open('00_pir/pir_genes_final.tsv'),delimiter='\t') if r['evidence']!='pirlike_GFF'}
removed={r['gene'] for r in csv.DictReader(open('00_pir/pir_removed.tsv'),delimiter='\t')}
rd=csv.reader(open(sorted(glob.glob('01_orthofinder/Results*/Orthogroups/Orthogroups.tsv'))[-1]),delimiter='\t'); sp=next(rd)[1:]
A=set(open('00_pir/pirlike_A_GFF_dice_PIR.txt').read().split()); B=set(open('00_pir/pirlike_B_sin_nombre.txt').read().split())
spec={}; ga=set(); gb=set(); members={}
for s in sp:
    for l in open(f'proteomes/{s}.faa'):
        if l[0]=='>': spec[l[1:].split()[0]]=s
for row in rd:
    m=[x.strip() for c in row[1:] for x in c.split(',') if x.strip()]; members[row[0]]=m
    for g in m:
        if g in S or g in removed: continue
        if row[0] in A: ga.add(g); S[g]=dict(gene=g,species=spec[g],orthogroup=row[0],evidence='pirlike_GFF',doubtful_OG='0')
        elif row[0] in B: gb.add(g)
with open('00_pir/pir_genes_final.tsv','w') as o:
    w=csv.DictWriter(o,fieldnames=['gene','species','orthogroup','evidence','doubtful_OG'],delimiter='\t'); w.writeheader(); [w.writerow(S[g]) for g in sorted(S)]
dom={g for g,r in S.items() if r['evidence']=='Pfam_domain'}
maj=set(dom)
mc={r['gene'] for r in csv.DictReader(open('00_pir/pir_genes.tsv'),delimiter='\t')}
main=set(S)
sets={'main':main,'domain_only':dom,'majority50':mc,'without_3_doubtful':{g for g,r in S.items() if r['doubtful_OG']!='1'},'main_plus_B':main|gb}
C={k:collections.Counter(spec[g] for g in v) for k,v in sets.items()}
with open('00_pir/pir_counts_final.tsv','w') as o:
    o.write('species\t'+'\t'.join(sets)+'\n')
    for s in sp: o.write(s+'\t'+'\t'.join(str(C[k][s]) for k in sets)+'\n')
print('agregados A',len(ga),'| B',len(gb)); print(open('00_pir/pir_counts_final.tsv').read())
