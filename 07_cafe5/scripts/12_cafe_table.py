#!/usr/bin/env python3
"""Tabla CAFE5: ortogrupos sin genes PIR + fila unica PIR. Filtra familias ausentes a un lado de la raiz y separa las muy variables."""
import csv,glob,collections
rd=csv.reader(open(glob.glob('01_orthofinder/Results*/Orthogroups/Orthogroups.tsv')[0]),delimiter='\t'); sp=next(rd)[1:]
S=list(csv.DictReader(open('00_pir/pir_genes_final.tsv'),delimiter='\t')); pir={r['gene'] for r in S}
rod={'PbergheiANKA','Pyoeliiyoelii17X','Pchabaudichabaudi','PvinckeivinckeiCY'}
mod=[];big=[];drop=0
for row in rd:
    n=[sum(1 for x in c.split(',') if x.strip() and x.strip() not in pir) for c in row[1:]]
    if not(any(v for s,v in zip(sp,n) if s in rod) and any(v for s,v in zip(sp,n) if s not in rod)): drop+=1; continue
    (big if max(n)-min(n)>=20 or max(n)>=100 else mod).append(['(null)',row[0]]+n)
C=collections.Counter(r['species'] for r in S); P=['(null)','PIR']+[C[s] for s in sp]
def w(f,rows):
    with open(f,'w') as o:
        o.write('Desc\tFamily ID\t'+'\t'.join(sp)+'\n'); [o.write('\t'.join(map(str,r))+'\n') for r in rows]
w('02_tabla/familias_moderadas.tsv',mod); w('02_tabla/familias_grandes.tsv',big+[P]); w('02_tabla/PIR.tsv',[P])
print('moderadas',len(mod),'grandes',len(big),'+PIR | descartadas (sin presencia a ambos lados de la raiz)',drop)
