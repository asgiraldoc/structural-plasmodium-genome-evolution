#!/usr/bin/env python3
"""Set PIR para el all-vs-all. 19 genomas: definicion aprobada. Resto de genomas DupGen (cromosomas nucleares):
dominio PF05795/PF06022, o mejor hit DIAMOND contra los 19 proteomas es un PIR (sustituto de 'mismo OG')."""
import csv,os,subprocess,collections
R='/path/to/home/PfragilePinui/DupGen'
def fa(f):
    d={};k=None
    for l in open(f):
        if l[0]=='>': k=l[1:].split()[0]; d[k]=''
        else: d[k]+=l.strip().rstrip('*')
    return d
base={f[:-4]:fa('proteomes/'+f) for f in os.listdir('proteomes') if f.endswith('.faa')}
extra={f[:-4]:fa(f'{R}/prep/{f}') for f in os.listdir(R+'/prep') if f.endswith('.pep') and f[:-4] not in base and f[:-4]!='Hmajoris'}
S={r['gene']:r for r in csv.DictReader(open('00_pir/pir_genes_final.tsv'),delimiter='\t')}
ann={r['protein']:set((r['Pfam']+';'+r['InterPro']).split(';'))-{''} for r in csv.DictReader(open(R+'/ipr/gene_annotation.tsv'),delimiter='\t')}
PIRD={'PF05795','PF06022','IPR008780','IPR006477'}
c=collections.Counter(x for g in S if ann.get(g,set())&PIRD for x in ann[g]); own={x for x,n in c.items() if n>=20}|PIRD
with open('05_allvsall/base19.faa','w') as o:
    for s in base:
        for g,q in base[s].items(): o.write(f'>{g}\n{q}\n')
with open('05_allvsall/extra.faa','w') as o:
    for s in extra:
        for g,q in extra[s].items(): o.write(f'>{g}\n{q}\n')
D='/path/to/home/miniconda3/envs/phylogenomics/bin/diamond'
subprocess.run(f'{D} makedb --in 05_allvsall/base19.faa -d 05_allvsall/base19 --quiet && {D} blastp -q 05_allvsall/extra.faa -d 05_allvsall/base19 -o 05_allvsall/extra_besthit.tsv --very-sensitive -e 1e-5 -k 1 --max-hsps 1 -p 20 --quiet',shell=True,check=True)
best={l.split('\t')[0]:l.split('\t')[1] for l in open('05_allvsall/extra_besthit.tsv')}
rows=[]
for s in base:
    rows+=[(g,s,S[g]['orthogroup'],S[g]['evidence'],base[s][g]) for g in base[s] if g in S]
for s in extra:
    for g,q in extra[s].items():
        x=ann.get(g,set())
        if x&PIRD: rows.append((g,s,'','Pfam_domain',q))
        elif best.get(g) in S and not x-own: rows.append((g,s,'','best_hit_to_PIR',q))
with open('05_allvsall/PIR_all.faa','w') as o:
    for r in rows: o.write(f'>{r[0]}\n{r[4]}\n')
with open('05_allvsall/PIR_genes.tsv','w') as o:
    o.write('gene\tspecies\torthogroup\tevidence\tlength\n')
    for r in rows: o.write('\t'.join(r[:4])+f'\t{len(r[4])}\n')
n=collections.Counter(r[1] for r in rows)
print('genes',len(rows),'unicos',len({r[0] for r in rows}),'genomas con PIR',len(n))
print('genomas extra:',{s:n[s] for s in sorted(extra)})
