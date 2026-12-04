#!/usr/bin/env python3
"""Prepara para DupGen_finder: pep canonico (isoforma mas larga por gen), gff 4 col (solo 14 cromosomas nucleares)."""
import re, sys, collections, os
R='/path/to/home/PfragilePinui'
P=R+'/geneBrigde/proteomes_clado/'; W='/path/to/home/webpage/plasmoDB/'; F='/path/to/home/PcoatPknow/finalGenomes/'
SP={ # nombre: (prefijo 2 letras unico, faa, gff)
 'Pfragile':('Pf',P+'Pfragile.faa',R+'/pfragile_results/pfragile_annotation.gff3'),
 'Pinui':   ('Pi',P+'Pinui.faa',R+'/pinui_results/pinui_annotation.gff3'),
 'PcyBerok':('Pb',P+'PcyBerok.faa','/path/to/home/PcyGenomes2025/annotation/PcyBerok.gff3'),
 'Pgonderi':('Pg',P+'Pgonderi.faa','/path/to/home/SpeciesPaper/genomes/copy/zips/Pgonderi/pseudo.out.gff3'),
 'PcynM':   ('Pm',P+'PcynM.faa','/path/to/home/PcyGenomes2025/annotation/PcyM.gff3'),
 'PcoatH':  ('Pt',P+'PcoatH.faa','/path/to/home/PcoatPknow/pangenomes/chromosome_fastas5/agora/scripts/PcoatH_v2.gff3'),
 'PknowlesiA1H1':('Qa',P+'PknowlesiA1H1.faa',W+'PlasmoDB-69_PknowlesiA1H1.gff'),
 'PknowlesiH':('Qh',P+'PknowlesiH.faa',W+'PlasmoDB-69_PknowlesiH.gff'),
 'PknowlesiMalayanPk1A':('Qm',P+'PknowlesiMalayanPk1A.faa',W+'PlasmoDB-69_PknowlesiMalayanPk1A.gff'),
 'PvivaxP01':('Va',P+'PvivaxP01.faa',W+'PlasmoDB-69_PvivaxP01.gff'),
 'PvivaxPAM':('Vb',P+'PvivaxPAM.faa',W+'PlasmoDB-69_PvivaxPAM.gff'),
 'PvivaxPw1':('Vc',P+'PvivaxPw1.faa',W+'PlasmoDB-69_PvivaxPvW1.gff'),
 'PvMHC087':('Vd',P+'PvMHC087.faa',F+'PvMHC087_genome/PvMHC087_genome.gff'),
 'PvSY43':  ('Ve',P+'PvSY43.faa',F+'PvSY43_genome/PvSY43_genome.gff'),
 'Hmajoris':('Ha','/path/to/home/agoraHP/proteomes/Hmajoris.faa','/path/to/home/agoraHP/scripts/Hmajoris.gff3'),
 'PadleriG01':('Aa','/path/to/home/PfragilePinui/proteomes/PadleriG01.faa','/path/to/home/webpage/plasmoDB/PlasmoDB-69_PadleriG01.gff'),
 'PbergheiANKA':('Ab','/path/to/home/PfragilePinui/proteomes/PbergheiANKA.faa','/path/to/home/webpage/plasmoDB/PlasmoDB-69_PbergheiANKA.gff'),
 'PbillcollinsiG01':('Ac','/path/to/home/PfragilePinui/proteomes/PbillcollinsiG01.faa','/path/to/home/webpage/plasmoDB/PlasmoDB-69_PbillcollinsiG01.gff'),
 'PblacklockiG01':('Ad','/path/to/home/PfragilePinui/proteomes/PblacklockiG01.faa','/path/to/home/webpage/plasmoDB/PlasmoDB-69_PblacklockiG01.gff'),
 'PbrasilianumBolivianI':('Ae','/path/to/home/PfragilePinui/proteomes/PbrasilianumBolivianI.faa','/path/to/home/webpage/plasmoDB/PlasmoDB-69_PbrasilianumBolivianI.gff'),
 'Pchabaudichabaudi':('Af','/path/to/home/PfragilePinui/proteomes/Pchabaudichabaudi.faa','/path/to/home/webpage/plasmoDB/PlasmoDB-69_Pchabaudichabaudi.gff'),
 'Pfalciparum3D7':('Fa','/path/to/home/PfragilePinui/proteomes/Pfalciparum3D7.faa','/path/to/home/webpage/plasmoDB/PlasmoDB-69_Pfalciparum3D7.gff'),
 'Pfalciparum7G8':('Fb','/path/to/home/PfragilePinui/proteomes/Pfalciparum7G8.faa','/path/to/home/webpage/plasmoDB/PlasmoDB-69_Pfalciparum7G8.gff'),
 'PgaboniSY75':('Ga','/path/to/home/PfragilePinui/proteomes/PgaboniSY75.faa','/path/to/home/webpage/plasmoDB/PlasmoDB-69_PgaboniSY75.gff'),
 'PmalariaeUG01':('Ma','/path/to/home/PfragilePinui/proteomes/PmalariaeUG01.faa','/path/to/home/webpage/plasmoDB/PlasmoDB-69_PmalariaeUG01.gff'),
 'PpraefalciparumG01':('Ra','/path/to/home/PfragilePinui/proteomes/PpraefalciparumG01.faa','/path/to/home/webpage/plasmoDB/PlasmoDB-69_PpraefalciparumG01.gff'),
 'PreichenowiCDC':('Rb','/path/to/home/PfragilePinui/proteomes/PreichenowiCDC.faa','/path/to/home/webpage/plasmoDB/PlasmoDB-69_PreichenowiCDC.gff'),
 'PrelictumSGS1like':('Rc','/path/to/home/PfragilePinui/proteomes/PrelictumSGS1like.faa','/path/to/home/webpage/plasmoDB/PlasmoDB-69_PrelictumSGS1-like.gff'),
 'PvinckeivinckeiCY':('Yb','/path/to/home/PfragilePinui/proteomes/PvinckeivinckeiCY.faa','/path/to/home/webpage/plasmoDB/PlasmoDB-69_PvinckeivinckeiCY.gff'),
 'Pyoeliiyoelii17X':('Yc','/path/to/home/PfragilePinui/proteomes/Pyoeliiyoelii17X.faa','/path/to/home/webpage/plasmoDB/PlasmoDB-69_Pyoeliiyoelii17X.gff'),
 'Poc221':('Oa','/path/to/home/PfragilePinui/proteomes/Poc221.faa','/path/to/home/SpeciesPaper/genomes/copy/zips/Poc221/Poc221.gff3'),
 'Pow222':('Ob','/path/to/home/PfragilePinui/proteomes/Pow222.faa','/path/to/home/SpeciesPaper/genomes/copy/zips/Pow222/Pow222.gff3'),
 'PvSY56':  ('Vf',P+'PvSY56.faa',F+'PvSY56_genome/PvSY56_genome.gff'),
}
OUT=R+'/DupGen/prep'; NCHR=14
def fasta(p):
    n=None;s=[]
    for l in open(p):
        if l[0]=='>':
            if n: yield n,''.join(s)
            n=l[1:].split()[0]; s=[]
        else: s.append(l.strip())
    if n: yield n,''.join(s)
def attrs(a):
    return dict(kv.split('=',1) for kv in a.strip().split(';') if '=' in kv)
for sp,(pf,faa,gff) in SP.items():
    gene={}; m2g={}
    for l in open(gff):
        if l[0]=='#' or not l.strip(): continue
        f=l.rstrip('\n').split('\t')
        if len(f)==1: f=l.split()
        if len(f)==4 and f[2].isdigit(): gene[f[1]]=(f[0],int(f[2]),int(f[3])); continue
        if len(f)<9: continue
        a=attrs(f[8])
        if f[2] in('gene','protein_coding_gene','ncRNA_gene') and 'ID' in a: gene[a['ID']]=(f[0],min(int(f[3]),int(f[4])),max(int(f[3]),int(f[4])))
        elif f[2]=='mRNA' and 'ID' in a and 'Parent' in a: m2g[a['ID']]=a['Parent']
    best={}; nprot=0
    for n,s in fasta(faa):
        nprot+=1; s=s.rstrip('*')
        g=m2g.get(n) or m2g.get(n+'.1') or (n if n in gene else (n+'.1') if (n+'.1') in gene else re.sub(r'\.\d+$','',n))
        if g not in gene: continue
        if g not in best or len(s)>len(best[g][1]): best[g]=(n,s)
    cnt=collections.Counter(gene[g][0] for g in best)
    top=cnt.most_common(); keep=[c for c,_ in (top if sp=='Hmajoris' else top[:NCHR])]
    keep_sorted=sorted(keep); lab={c:'%s%03d'%(pf,i+1) if sp=='Hmajoris' else '%s%02d'%(pf,i+1) for i,c in enumerate(keep_sorted)}
    pep=open('%s/%s.pep'%(OUT,sp),'w'); g4=open('%s/%s.gff'%(OUT,sp),'w'); k=0
    for g,(n,s) in sorted(best.items(),key=lambda x:(lab.get(gene[x[0]][0],'zz'),gene[x[0]][1])):
        c,st,en=gene[g]
        if c not in lab: continue
        pep.write('>%s\n%s\n'%(n,s)); g4.write('%s\t%s\t%d\t%d\n'%(lab[c],n,st,en)); k+=1
    print('%-9s prot=%d genes_con_coord=%d nucleares=%d (gap #14=%d #15=%d)'%(sp,nprot,len(best),k,top[min(13,len(top)-1)][1],top[14][1] if len(top)>14 else 0))
    print('   ',', '.join('%s=%s(%d)'%(lab[c],c,cnt[c]) for c in keep_sorted))
