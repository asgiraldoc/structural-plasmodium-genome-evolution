import os, re, csv
BASE='/path/to/home/PfragilePinui'; ERC=f'{BASE}/ERC'
DUP=f'{BASE}/DupGen/out_PrelictumSGS1like'; CFG='d10_s50'
ORG=re.compile(r'_(API|MIT|MT)')
PFX={'PadleriG01':'PADL01','PbergheiANKA':'PBANKA','PbillcollinsiG01':'PBILCG01','PblacklockiG01':'PBLACG01',
'PbrasilianumBolivianI':'MKS88','Pchabaudichabaudi':'PCHAS','PcoatH':'PcoatH','PcyBerok':'PcyBerok','PcynM':'PcyM',
'Pfalciparum3D7':'PF3D7','Pfalciparum7G8':'Pf7G8','Pfragile':'Pfragile','PgaboniSY75':'PGSY75','Pgonderi':'Pgon',
'Pinui':'Pinui','PknowlesiA1H1':'PKA1H','PknowlesiH':'PKNH','PknowlesiMalayanPk1A':'PKNOH','PmalariaeUG01':'PmUG01',
'Poc221':'Poc221','Pow222':'Pow222','PpraefalciparumG01':'PPRFG01','PreichenowiCDC':'PRCDC','PrelictumSGS1like':'PRELSG',
'PvinckeivinckeiCY':'PVVCY','PvivaxP01':'PVP01','PvivaxPAM':'PVPAM','PvivaxPw1':'PVW1','PvMHC087':'PvivaxMHC087',
'PvSY43':'PvSY43','PvSY56':'PvSY56','Pyoeliiyoelii17X':'PY17X'}
SEA=['PcoatH','PcyBerok','PcynM','Pfragile','Pgonderi','Pinui','PknowlesiA1H1','PknowlesiH','PknowlesiMalayanPk1A','PvivaxP01','PvivaxPAM','PvivaxPw1','PvMHC087','PvSY43','PvSY56']
CATS=['tandem','proximal','transposed','dispersed']
CLADES={'sea':(SEA,10,'Pgonderi'),'all':(sorted(PFX),16,'PrelictumSGS1like')}
os.makedirs('lists',exist_ok=True); jobs=[]
for clade,(sps,r,og) in CLADES.items():
    pf=sorted(os.listdir(f'proteomes_nuc_{clade}')); sp_in=[f[:-4] for f in pf]
    assert sorted(sp_in)==sorted(sps), clade
    for sp in sps:
        pass
    mp=f'maps_{clade}.csv'
    with open(mp,'w') as h:
        h.write('Prefix,SpeciesID\n')
        for sp in sp_in: h.write(f'{PFX[sp]},{sp}\n')
    focal=SEA   # same focal species for both clades
    for sp in focal:
        for c in CATS:
            fn=f'{DUP}/{sp}/{CFG}/out/{sp}.{c}.genes'
            genes=sorted({l.split('\t')[0] for l in list(open(fn))[1:] if l.strip() and not ORG.search(l.split('\t')[0])})
            if not genes: continue
            lst=f'lists/{sp}_{c}_genes.txt'; open(lst,'w').write('\n'.join(genes)+'\n')
            jobs.append((clade,f'{sp}_{c}_{clade}',sp,lst,r,og))
    jobs.append((clade,f'allSpecies_{clade}','-','-',r,og)) if clade=='all' else None
with open('jobs.tsv','w') as h:
    for j in jobs: h.write('\t'.join(map(str,j))+'\n')
print(len(jobs),'jobs'); 
