#!/usr/bin/env python3
"""Conjunto PIR final: cualquier miembro, sin OG0000004 ni genes con otros dominios. Sensibilidad: sin 3 OG dudosos."""
import csv,glob,collections
R='/path/to/home/PfragilePinui'; PF={'PF05795','PF06022'}; OWN=PF|{'IPR008780','IPR006477'}
DOUBT={'OG0000026','OG0000116','OG0000394'}
ann={r['protein']:({x for x in r['Pfam'].split(';') if x},{x for x in (r['Pfam']+';'+r['InterPro']).split(';') if x}) for r in csv.DictReader(open(R+'/DupGen/ipr/gene_annotation.tsv'),delimiter='\t')}
rd=csv.reader(open(sorted(glob.glob('01_orthofinder/Results*/Orthogroups/Orthogroups.tsv'))[-1]),delimiter='\t'); sp=next(rd)[1:]
spec={l[1:].split()[0]:s for s in sp for l in open(f'proteomes/{s}.faa') if l[0]=='>'}
S={}; dom={g for g in spec if ann.get(g,(set(),set()))[0]&PF}
for g in dom: S[g]=('-','Pfam_domain')
removed=[]
for row in rd:
    m=[x.strip() for c in row[1:] for x in c.split(',') if x.strip()]
    if not set(m)&dom: continue
    for g in m:
        if g in dom: S[g]=(row[0],'Pfam_domain')
        elif row[0]=='OG0000004' or ann.get(g,(set(),set()))[1]-OWN: removed.append((g,spec[g],row[0]))
        else: S[g]=(row[0],'orthogroup')
with open('00_pir/pir_genes_final.tsv','w') as o:
    o.write('gene\tspecies\torthogroup\tevidence\tdoubtful_OG\n')
    for g,(og,e) in sorted(S.items()): o.write(f'{g}\t{spec[g]}\t{og}\t{e}\t{int(og in DOUBT and e=="orthogroup")}\n')
with open('00_pir/pir_removed.tsv','w') as o:
    o.write('gene\tspecies\torthogroup\n'); [o.write('\t'.join(r)+'\n') for r in removed]
A=collections.Counter(spec[g] for g in S); B=collections.Counter(spec[g] for g,(og,e) in S.items() if not(og in DOUBT and e=='orthogroup'))
with open('00_pir/pir_counts_final.tsv','w') as o:
    o.write('species\tPIR_main\tPIR_without_3_doubtful_OG\n'); [o.write(f'{s}\t{A[s]}\t{B[s]}\n') for s in sp]
print('eliminados',len(removed),'de OG0000004:',sum(r[2]=='OG0000004' for r in removed))
print(open('00_pir/pir_counts_final.tsv').read())
with open('00_pir/doubtful.faa','w') as o:
    seq={}
    for s in sp:
        n=None
        for l in open(f'proteomes/{s}.faa'):
            if l[0]=='>': n=l[1:].split()[0]; seq[n]=[]
            else: seq[n].append(l.strip())
    for g,(og,e) in S.items():
        if og in DOUBT and e=='orthogroup': o.write(f'>{g}\n{"".join(seq[g])}\n')
