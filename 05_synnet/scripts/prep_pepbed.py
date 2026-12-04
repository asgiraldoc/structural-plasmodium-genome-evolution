#!/usr/bin/env python3
"""Prepara <code>.pep y <code>.bed (MCScanX) para las 33 especies de OrthoFinder Results_Oct09.
 - IDs de gen = <code>_<id_proteina_original> (unicos entre especies)
 - cromosoma  = <uid2><nombre_cromosoma>  -> MCScanX identifica la especie por las 2 PRIMERAS letras del
   cromosoma, asi que cada especie recibe un prefijo de 2 caracteres UNICO (aa, ab, ac, ...)
 - solo proteinas con coordenadas en el GFF; informa cobertura por especie."""
import re, sys, os, string, itertools, collections
OF='/path/to/home/PfragilePinui/OrthoFinderResults/Results_Oct09/WorkingDirectory'
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=HERE+'/input_nuc'; os.makedirs(OUT,exist_ok=True)
NUC14=True   # solo los 14 cromosomas nucleares (los 14 contigs con mas genes); excepcion: Hmaj (scaffolds, sin cromosomas)
EXC={'Hmaj'}
def fasta(p):
    n=None;s=[]
    for l in open(p):
        if l[0]=='>':
            if n: yield n,''.join(s)
            n=l[1:].split()[0]; s=[]
        else: s.append(l.strip())
    if n: yield n,''.join(s)
def of_fasta(idx):
    ids={}
    for l in open(OF+'/SequenceIDs.txt'):
        k,v=l.rstrip('\n').split(': ',1)
        if k.startswith('%d_'%idx): ids[k]=v.split()[0]
    for n,s in fasta('%s/Species%d.fa'%(OF,idx)): yield ids[n],s
def attrs(a):
    d={}
    for kv in a.strip().split(';'):
        if '=' in kv: k,v=kv.split('=',1); d[k]=v
    return d
def read_gff(p):
    m={}
    cds=collections.defaultdict(list)
    for l in open(p):
        if l[0]=='#' or not l.strip(): continue
        f=l.rstrip('\n').split('\t')
        if len(f)==1: f=l.split()
        if len(f)==4 and f[2].isdigit():          # formato BED: chr id start end
            m.setdefault(f[1],(f[0],int(f[2]),int(f[3]))); continue
        if len(f)<9: continue
        c,t,s,e=f[0],f[2],int(f[3]),int(f[4]); a=attrs(f[8])
        if t.endswith('gene') or t in('mRNA','transcript'):
            if 'ID' in a: m.setdefault(a['ID'],(c,s,e))
        elif t=='CDS':
            for k in ('protein_id','ID'):
                if k in a: cds[a[k]].append((c,s,e))
            if 'Parent' in a:
                for pa in a['Parent'].split(','): cds[pa].append((c,s,e))
    for k,v in cds.items():
        if k not in m: m[k]=(v[0][0],min(x[1] for x in v),max(x[2] for x in v))
    return m
def lookup(m,i):
    cands=[i,re.sub(r'\.\d+$','',i),re.sub(r'-p(\d+)$',r'-t26_\1',i),re.sub(r'-p\d+$','',i),i+'.1',i.replace('-p','-t')]
    for c in cands:
        if c in m: return m[c]
uids=(a+b for a in string.ascii_lowercase for b in string.ascii_lowercase)
rep=[]
for line in open(os.path.dirname(os.path.abspath(__file__))+'/species.tsv'):
    if line[0]=='#' or not line.strip(): continue
    code,name,faa,gff=line.rstrip('\n').split('\t'); uid=next(uids)
    seqs=list(of_fasta(int(faa[4:]))) if faa.startswith('@OF:') else list(fasta(faa))
    m=read_gff(gff)
    recs=[]; seen=set()
    for i,s_ in seqs:
        r=lookup(m,i)
        if r is None or i in seen: continue
        seen.add(i); recs.append((i,s_,r,re.sub(r'[^A-Za-z0-9]','',r[0])))
    cnt=collections.Counter(x[3] for x in recs); top=cnt.most_common()
    keepc=set(c for c,_ in top[:14]) if (NUC14 and code not in EXC) else set(cnt)
    gap=(top[13][1],top[14][1]) if len(top)>14 else (top[-1][1],0)
    nfound=0; pep=open('%s/%s.pep'%(OUT,code),'w'); bed=open('%s/%s.bed'%(OUT,code),'w'); chrs=set()
    for i,s_,r,cc in recs:
        if cc not in keepc: continue
        gid='%s_%s'%(code,i); c='%s%s'%(uid,cc)
        pep.write('>%s\n%s\n'%(gid,s_.rstrip('*'))); bed.write('%s\t%s\t%d\t%d\n'%(c,gid,r[1],r[2])); nfound+=1; chrs.add(c)
    print('   cromosomas usados (%d): %s | genes #14=%d #15=%d'%(len(keepc),','.join(sorted(keepc))[:230],gap[0],gap[1]))
    rep.append((code,uid,name,len(seqs),nfound,len(chrs),os.path.basename(gff)))
    print('%-5s %s %-24s prot=%5d  con_coord=%5d (%5.1f%%)  cromosomas/contigs=%d  [%s]'%(code,uid,name,len(seqs),nfound,100*nfound/max(1,len(seqs)),len(chrs),os.path.basename(gff)),flush=True)
open(OUT+'/species_map.tsv','w').write('\n'.join('%s\t%s\t%s\t%d\t%d'%(r[0],r[1],r[2],r[3],r[4]) for r in rep)+'\n')
