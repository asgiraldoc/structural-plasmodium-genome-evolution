#!/usr/bin/env python3
"""Localiza el FASTA genomico de cada especie: el que contiene las 14 secuencias usadas en el GFF."""
import re,glob,os
R='/path/to/home/PfragilePinui'
src=open(R+'/DupGen/scripts/prep_inputs.py').read()
P=R+'/geneBrigde/proteomes_clado/'; W='/path/to/home/webpage/plasmoDB/'; F='/path/to/home/PcoatPknow/finalGenomes/'
SP=eval(src[src.index('SP={')+3:src.index('\nOUT=')])
pool=glob.glob(W+'*Genome*.fasta')+glob.glob(R+'/*_results/*genome*.fasta')
for d in ['/path/to/home/PcyGenomes2025','/path/to/home/SpeciesPaper/genomes/copy/zips','/path/to/home/PcoatPknow','/path/to/home/PcoatPknow/finalGenomes']:
    for pat in ('*.fa','*.fasta','*.fna','*/*.fa','*/*.fasta','*/*.fna','*/*/*.fasta','*/*/*.fa'):
        pool+=glob.glob(f'{d}/{pat}')
pool=[f for f in dict.fromkeys(pool) if os.path.getsize(f)>1.5e7 and os.path.getsize(f)<8e7 and not re.search('prot|pep|cds|transcript|all',os.path.basename(f),re.I)]
heads={f:{l[1:].split()[0] for l in open(f,errors='ignore') if l.startswith('>')} for f in pool}
for s in sorted(x[:-4] for x in os.listdir('proteomes') if x.endswith('.faa')):
    ids={l[1:].split()[0] for l in open(f'proteomes/{s}.faa') if l[0]=='>'}
    seqs=set()
    for l in open(SP[s][2]):
        f=l.rstrip('\n').split('\t')
        if len(f)>=9 and f[2] in('mRNA','gene','protein_coding_gene'):
            m=re.search(r'ID=([^;]+)',f[8])
            if m and (m.group(1) in ids or re.sub(r'\.1$','',m.group(1)) in ids): seqs.add(f[0])
        elif len(f)==4 and f[1] in ids: seqs.add(f[0])
    ok=[f for f in pool if seqs and seqs<=heads[f]]
    ok.sort(key=lambda f:(s.lower() not in os.path.basename(f).lower(),len(heads[f])))
    print(s,len(seqs),len(ok),ok[0] if ok else 'NO_ENCONTRADO',sep='\t')
