#!/usr/bin/env python3
import re, sys
OLD='/path/to/home/PcoatPknow/pangenomes/chromosome_fastas5/chr'
NEW={'Pfragile':'/path/to/home/PfragilePinui/pfragile_results/pfragile_genome_scaffolds.fasta',
     'Pinui':'/path/to/home/PfragilePinui/pinui_results/pinui_genome_scaffolds.fasta'}
def rd(p):
    n=None;s=[]
    for l in open(p):
        if l[0]=='>':
            if n: yield n,''.join(s)
            n=l[1:].split()[0];s=[]
        else: s.append(l.strip())
    if n: yield n,''.join(s)
chrs={}
for sp,p in NEW.items():
    for n,s in rd(p):
        m=re.search(r'_chr(\d\d)_',n)
        if m: chrs.setdefault(m.group(1),[]).append((sp,s))
for c in sorted(chrs):
    with open('chr%s.fasta'%c,'w') as o:
        o.write(open('%s/chr%s.fasta'%(OLD,c)).read().rstrip('\n')+'\n')
        for sp,s in chrs[c]:
            o.write('>%s_%s#1#%s\n'%(sp,c,c))
            for i in range(0,len(s),80): o.write(s[i:i+80]+'\n')
    print(c,len(chrs[c]))
