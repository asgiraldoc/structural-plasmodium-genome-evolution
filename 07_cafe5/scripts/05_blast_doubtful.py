#!/usr/bin/env python3
"""Clasifica los genes dudosos segun sus hits BLASTp fuera de su propio OG."""
import csv,collections,glob,statistics as st
R='/path/to/home/PfragilePinui'
S={r['gene']:r for r in csv.DictReader(open('00_pir/pir_genes_final.tsv'),delimiter='\t')}
rd=csv.reader(open(sorted(glob.glob('01_orthofinder/Results*/Orthogroups/Orthogroups.tsv'))[-1]),delimiter='\t'); next(rd)
og={g.strip():row[0] for row in rd for c in row[1:] for g in c.split(',') if g.strip()}
Q=[g for g,r in S.items() if r['doubtful_OG']=='1']
length={l.split('\t')[0]:int(l.split('\t')[6]) for l in open('00_pir/doubtful_blastp.tsv')}
H=collections.defaultdict(list)
for l in open('00_pir/doubtful_blastp.tsv'):
    q,s,pid,aln,ev,bit,ql,sl,cov=l.rstrip().split('\t')
    if q!=s: H[q].append((float(bit),s,float(pid),float(ev),float(cov)))
res=[]
for q in Q:
    h=sorted(H[q],reverse=True); dom=[x for x in h if x[1] in S and S[x[1]]['evidence']=='Pfam_domain']
    out=[x for x in h if og.get(x[1])!=S[q]['orthogroup']]
    best=out[0] if out else None
    cat='sin_hit_fuera_de_su_OG' if not best else 'mejor_hit_externo_PIR' if best[1] in S else 'mejor_hit_externo_no_PIR'
    d=dom[0] if dom else None
    res.append((q,S[q]['species'],S[q]['orthogroup'],length.get(q,0),cat,best[1] if best else '-',best[2] if best else '',best[3] if best else '',best[4] if best else '',d[1] if d else '-',d[2] if d else '',d[3] if d else '',d[4] if d else ''))
with open('00_pir/doubtful_summary.tsv','w') as o:
    o.write('gene\tspecies\torthogroup\tlength\tcategory\tbest_outside\tpident\tevalue\tqcov\tbest_PIRdomain_hit\tpident_d\tevalue_d\tqcov_d\n')
    for r in res: o.write('\t'.join(map(str,r))+'\n')
for o_ in sorted({r[2] for r in res}):
    x=[r for r in res if r[2]==o_]; d=[r for r in x if r[9]!='-']
    print(o_,'n=%d largo_mediano=%d'%(len(x),st.median(r[3] for r in x)),dict(collections.Counter(r[4] for r in x)))
    print('   hit a PIR con dominio: %d/%d'%(len(d),len(x)),'identidad mediana %.0f%% cobertura mediana %.0f%% evalue mediano %.1g'%(st.median(r[10] for r in d),st.median(r[12] for r in d),st.median(r[11] for r in d)) if d else '')
    ext=[r for r in x if r[4]!='sin_hit_fuera_de_su_OG']
    if ext: print('   hit externo: identidad %.0f%% cobertura %.0f%%'%(st.median(r[6] for r in ext),st.median(r[8] for r in ext)),'OG',collections.Counter(og.get(r[5],'sin_OG') for r in ext).most_common(3))
