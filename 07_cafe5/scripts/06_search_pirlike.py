#!/usr/bin/env python3
"""BLASTp de proteinas NO marcadas contra PIR con dominio; resume por ortogrupo.
Hit: evalue<=1e-5 y cobertura de la consulta >=50% (seg + soft masking)."""
import csv,glob,collections,subprocess,re,statistics as st
from urllib.parse import unquote
R='/path/to/home/PfragilePinui'; OWN={'PF05795','PF06022','IPR008780','IPR006477'}
S={r['gene']:r for r in csv.DictReader(open('00_pir/pir_genes_final.tsv'),delimiter='\t')}
removed={r['gene'] for r in csv.DictReader(open('00_pir/pir_removed.tsv'),delimiter='\t')}
seq={};spec={}
for f in glob.glob('proteomes/*.faa'):
    s=f.split('/')[1][:-4]
    for l in open(f):
        if l[0]=='>': n=l[1:].split()[0]; seq[n]=[]; spec[n]=s
        else: seq[n].append(l.strip())
with open('00_pir/dom.faa','w') as a:
    for g,r in S.items():
        if r['evidence']=='Pfam_domain': a.write(f'>{g}\n{"".join(seq[g])}\n')
with open('00_pir/unmarked.faa','w') as b:
    for g in seq:
        if g not in S and g not in removed: b.write(f'>{g}\n{"".join(seq[g])}\n')
subprocess.run('makeblastdb -in 00_pir/dom.faa -dbtype prot -out 00_pir/dom -logfile 00_pir/makeblastdb_dom.log',shell=True,check=True)
subprocess.run('blastp -query 00_pir/unmarked.faa -db 00_pir/dom -evalue 1e-5 -seg yes -soft_masking true -max_target_seqs 25 -num_threads 24 -mt_mode 1 -outfmt "6 qseqid sseqid pident length evalue bitscore qcovs" -out 00_pir/unmarked_vs_PIR.tsv',shell=True,check=True)
best={}
for l in open('00_pir/unmarked_vs_PIR.tsv'):
    q,s,pid,aln,ev,bit,cov=l.split()
    if float(cov)>=50 and (q not in best or float(bit)>best[q][0]): best[q]=(float(bit),float(pid),float(cov),float(ev))
ann={r['protein']:{x for x in (r['Pfam']+';'+r['InterPro']).split(';') if x} for r in csv.DictReader(open(R+'/DupGen/ipr/gene_annotation.tsv'),delimiter='\t')}
rd=csv.reader(open(sorted(glob.glob('01_orthofinder/Results*/Orthogroups/Orthogroups.tsv'))[-1]),delimiter='\t'); next(rd)
OG={row[0]:[x.strip() for c in row[1:] for x in c.split(',') if x.strip()] for row in rd}
src=open(R+'/DupGen/scripts/prep_inputs.py').read()
P=R+'/geneBrigde/proteomes_clado/'; W='/path/to/home/webpage/plasmoDB/'; F='/path/to/home/PcoatPknow/finalGenomes/'
SP=eval(src[src.index('SP={')+3:src.index('\nOUT=')]); prod={}
for s in set(spec.values()):
    for l in open(SP[s][2]):
        if 'product=' not in l and 'description=' not in l: continue
        m=re.search(r'ID=([^;\n]+)',l); d=re.search(r'(?:product|description)=([^;\n]+)',l)
        if not m or not d: continue
        i=re.sub(r':pep$','',m.group(1)); t=unquote(unquote(d.group(1))); k_=re.search(r'term=([^;]+)',t); t=k_.group(1) if k_ else t
        for k in (i,i+'.1',re.sub(r'\.\d+$','',i)):
            if k in seq: prod.setdefault(k,t)
out=[]
for og,m in OG.items():
    u=[g for g in m if g not in S and g not in removed]
    h=[g for g in u if g in best]
    if len(u)<2 or len(h)/len(u)<0.5: continue
    other=sum(bool(ann.get(g,set())-OWN) for g in u)
    c=collections.Counter(spec[g] for g in u)
    out.append(dict(orthogroup=og,genes=len(u),with_hit=len(h),fraction=round(len(h)/len(u),2),median_identity=round(st.median(best[g][1] for g in h)),median_qcov=round(st.median(best[g][2] for g in h)),other_domain_genes=other,
      Pfragile=c['Pfragile'],Pinui=c['Pinui'],species=';'.join(f'{k}:{v}' for k,v in c.most_common()),products=' | '.join(f'{k[:40]} ({v})' for k,v in collections.Counter(prod.get(g,'-') for g in u).most_common(3))))
if len(set(S)&set(OG.get(out[0]['orthogroup'],[]))) if out else 0: pass
out.sort(key=lambda r:-r['genes'])
with open('00_pir/pirlike_candidate_OG.tsv','w') as o:
    w=csv.DictWriter(o,fieldnames=list(out[0]),delimiter='\t'); w.writeheader(); w.writerows(out)
clean=[r for r in out if r['other_domain_genes']/r['genes']<0.1]
print('OG candidatos',len(out),'| sin otros dominios',len(clean),'genes',sum(r['genes'] for r in clean))
C=collections.Counter()
for r in clean:
    for x in r['species'].split(';'): k,v=x.split(':'); C[k]+=int(v)
print('genes candidatos por especie',dict(sorted(C.items())))
for r in clean[:15]: print(r['orthogroup'],r['genes'],'frac',r['fraction'],'id',r['median_identity'],'cov',r['median_qcov'],r['species'][:70],'||',r['products'][:100])
print('con fragile/inui:',[(r['orthogroup'],r['Pfragile'],r['Pinui'],r['other_domain_genes'],r['products'][:60]) for r in out if r['Pfragile'] or r['Pinui']])
