#!/usr/bin/env python3
"""Audita cada OG con algun gen PIR: otros dominios y respaldo del dominio PIR."""
import csv,glob,collections
R='/path/to/home/PfragilePinui'; P={'PF05795','PF06022','IPR008780','IPR006477'}
ann={r['protein']:{x for x in (r['Pfam']+';'+r['InterPro']).split(';') if x} for r in csv.DictReader(open(R+'/DupGen/ipr/gene_annotation.tsv'),delimiter='\t')}
d=dict(l.rstrip('\n').split('\t',1) for l in open(R+'/DupGen/ipr/term_descriptions.tsv'))
rd=csv.reader(open(sorted(glob.glob('01_orthofinder/Results*/Orthogroups/Orthogroups.tsv'))[-1]),delimiter='\t'); next(rd)
out=[]
for row in rd:
    m=[x.strip() for c in row[1:] for x in c.split(',') if x.strip()]
    pir=[g for g in m if ann.get(g,set())&{'PF05795','PF06022'}]
    if not pir: continue
    oth=[g for g in m if ann.get(g,set())-P and g not in pir]
    mix=sum(bool(ann[g]-P) for g in pir)
    top=collections.Counter(d.get(x,x) for g in oth for x in ann[g]-P).most_common(3)
    out.append((row[0],len(m),len(pir),len(oth),len(m)-len(pir)-len(oth),mix,round(len(pir)/len(m),3),'; '.join(f'{a} ({b})' for a,b in top)))
with open('00_pir/auditoria_OG.tsv','w') as o:
    o.write('orthogroup\tgenes\tPIR_domain\tother_domain_only\tno_domain\tPIR_with_extra_domain\tPIR_fraction\ttop_other_domains\n')
    for r in out: o.write('\t'.join(map(str,r))+'\n')
print('OG auditados',len(out))
print('OG con genes de otros dominios:',sum(r[3]>0 for r in out))
for r in sorted([r for r in out if r[3]>0],key=lambda r:-r[3]): print(r[0],'n=%d pir=%d otros=%d sin=%d'%r[1:5],r[7][:150])
low=[r for r in out if r[6]<0.2 and r[0]!='OG0000004']
print('\nOG con <20% PIR (sin OG0000004):',len(low),'genes sin dominio:',sum(r[4] for r in low))
for r in sorted(low,key=lambda r:-r[1]): print(r[0],'n=%d pir=%d otros=%d sin=%d'%r[1:5])
