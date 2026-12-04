#!/usr/bin/env python3
"""Busca dominios PIR (PF05795, PF06022) en ORFs de los 14 cromosomas nucleares y los cruza con los genes anotados."""
import re,csv,subprocess,collections,os,sys
from itertools import product
from multiprocessing import Pool
R='/path/to/home/PfragilePinui'
HMM='pir.hmm'  # HMM profile of PIR domains; not distributed here
if not os.path.exists('00_pir/dna/pir.hmm'): open('00_pir/dna/pir.hmm','w').write(open(HMM).read())
SEARCH='/path/to/home/miniconda3/envs/interproscan_env/bin/hmmsearch'
src=open(R+'/DupGen/scripts/prep_inputs.py').read()
P=R+'/geneBrigde/proteomes_clado/'; W='/path/to/home/webpage/plasmoDB/'; F='/path/to/home/PcoatPknow/finalGenomes/'
SP=eval(src[src.index('SP={')+3:src.index('\nOUT=')])
code=dict(zip((''.join(c) for c in product('TCAG',repeat=3)),'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
rc=str.maketrans('ACGTN','TGCAN')
fasta={l.split('\t')[0]:l.split('\t')[3].strip() for l in open('00_pir/genomas.tsv')}; fasta['PvSY56']='/path/to/home/PcyGenomes2025/genomes/PvlSY56.fasta'
S={r['gene']:r for r in csv.DictReader(open('00_pir/pir_genes_final.tsv'),delimiter='\t')}
def run(s):
    ids={l.split('\t')[1] for l in open(f'{R}/DupGen/prep/{s}.gff')}
    seqs=set()
    for l in open(SP[s][2]):
        f=l.rstrip('\n').split('\t')
        if len(f)==1: f=l.split()
        if len(f)>=9 and f[2] in('mRNA','gene','protein_coding_gene'):
            m=re.search(r'ID=([^;]+)',f[8])
            if m and (m.group(1) in ids or re.sub(r'\.\d+$','',m.group(1)) in ids or m.group(1)+'.1' in ids): seqs.add(f[0])
        elif len(f)==4 and (f[1] in ids or re.sub(r'\.\d+$','',f[1]) in ids): seqs.add(f[0])
    if len(seqs)!=14: return s,f'ERROR secuencias={len(seqs)}'
    lab={c:'%s%02d'%(SP[s][0],i+1) for i,c in enumerate(sorted(seqs))}
    g={}; n=None
    for l in open(fasta[s],errors='ignore'):
        if l[0]=='>': n=l[1:].split()[0]; g[n]=[]
        elif n in seqs: g[n].append(l.strip().upper())
    miss=seqs-{k for k,v in g.items() if v}
    if miss: return s,f'ERROR faltan {len(miss)} cromosomas en {fasta[s]}'
    orf=f'00_pir/dna/{s}.orf.faa'; coord={}; k=0
    with open(orf,'w') as o:
        for c in sorted(seqs):
            x=''.join(g[c]); L=len(x)
            for strand,y in(('+',x),('-',x.translate(rc)[::-1])):
                for fr in range(3):
                    p=''.join(code.get(y[i:i+3],'X') for i in range(fr,L-2,3)); pos=0
                    for seg in p.split('*'):
                        if len(seg)>=60:
                            a=fr+pos*3; b=a+len(seg)*3
                            k+=1; coord[f'o{k}']=(lab[c],a+1,b) if strand=='+' else (lab[c],L-b+1,L-a)
                            o.write(f'>o{k}\n{seg}\n')
                        pos+=len(seg)+1
    tbl=f'00_pir/dna/{s}.tbl'
    subprocess.run([SEARCH,'--cpu','1','-E','1e-3','--tblout',tbl,'00_pir/dna/pir.hmm',orf],stdout=subprocess.DEVNULL,check=True)
    os.remove(orf)
    hits=sorted({coord[l.split()[0]] for l in open(tbl) if l[0]!='#'})
    loci=[]
    for c,a,b in hits:
        if loci and loci[-1][0]==c and a-loci[-1][2]<1500: loci[-1][2]=max(loci[-1][2],b)
        else: loci.append([c,a,b])
    genes=collections.defaultdict(list)
    for l in open(f'{R}/DupGen/prep/{s}.gff'):
        c,i,a,b=l.split('\t'); genes[c].append((int(a),int(b),i))
    cnt=collections.Counter(); found=set(); un=[]
    for c,a,b in loci:
        ov=[i for x,y,i in genes[c] if x<=b and y>=a]; found|=set(ov)
        if any(i in S for i in ov): cnt['en_gen_PIR']+=1
        elif ov: cnt['en_otro_gen']+=1
        else: cnt['sin_gen_anotado']+=1; un.append((c,a,b))
    with open(f'00_pir/dna/{s}.unannotated.tsv','w') as o: [o.write(f'{c}\t{a}\t{b}\n') for c,a,b in un]
    dom=[i for i,r in S.items() if r['species']==s and r['evidence']=='Pfam_domain']
    rec=sum(i in found for i in dom)
    return s,dict(annot_PIR=sum(r['species']==s for r in S.values()),dom=len(dom),dom_recuperados=rec,loci=len(loci),**{k:cnt[k] for k in('en_gen_PIR','en_otro_gen','sin_gen_anotado')})
if __name__=='__main__':
    sp=sorted(x[:-4] for x in os.listdir('proteomes') if x.endswith('.faa'))
    with Pool(19) as p: res=p.map(run,sp)
    keys=['annot_PIR','dom','dom_recuperados','loci','en_gen_PIR','en_otro_gen','sin_gen_anotado']
    with open('00_pir/dna_check.tsv','w') as o:
        o.write('species\t'+'\t'.join(keys)+'\n')
        for s,r in res: o.write(s+'\t'+(r if isinstance(r,str) else '\t'.join(str(r[k]) for k in keys))+'\n')
    print(open('00_pir/dna_check.tsv').read())
