#!/usr/bin/env python3
"""Conteos por familia multigenica (dominio Pfam/InterPro) en los 19 genomas; PIR usa su definicion propia."""
import csv,re,collections,os
R='/path/to/home/PfragilePinui'
d=dict(l.rstrip('\n').split('\t',1) for l in open(R+'/DupGen/ipr/term_descriptions.tsv'))
F={'MSP7':r'MSP7','MSP3':r'merozoite surface protein 3|MSP3','SERA_papain':r'^Papain family|serine.repeat antigen|SERA','6-Cys_s48/45':r's48/45',
'PHIST':r'RESA N-terminal|PHIST','Trp-Thr-rich':r'Tryptophan.threonine','SICAvar':r'SICA|Schizont-infected cell agglutination','Duffy/DBL':r'Duffy.antigen binding|Duffy binding',
'RBP':r'reticulocyte.binding','ETRAMP':r'ETRAMP|early transcribed membrane','Fam-L/M':r'Fam-L','MSP1_EGF':r'Merozoite surface protein 1|MSP1','SPAM/MSP':r'\(SPAM\)','MSP10_TRAg':r'MSP10','MACPF':r'MAC/Perforin','CPW-WPC':r'CPW.WPC','LCCL':r'LCCL'}
ids={k:{i for i,n in d.items() if re.search(p,n,re.I)} for k,p in F.items()}
sp=sorted(x[:-4] for x in os.listdir('proteomes') if x.endswith('.faa'))
keep={l[1:].split()[0]:s for s in sp for l in open(f'proteomes/{s}.faa') if l[0]=='>'}
C={k:collections.Counter() for k in F}
for r in csv.DictReader(open(R+'/DupGen/ipr/gene_annotation.tsv'),delimiter='\t'):
    g=r['protein']
    if g not in keep: continue
    x=set((r['Pfam']+';'+r['InterPro']).split(';'))
    for k in F:
        if x&ids[k]: C[k][keep[g]]+=1
pir=collections.Counter(r['species'] for r in csv.DictReader(open('00_pir/pir_genes_final.tsv'),delimiter='\t'))
C={'PIR':pir,**C}
with open('02_tabla/multigene_domain_counts.tsv','w') as o:
    o.write('family\t'+'\t'.join(sp)+'\n'); [o.write(k+'\t'+'\t'.join(str(c[s]) for s in sp)+'\n') for k,c in C.items()]
rod={'PbergheiANKA','Pyoeliiyoelii17X','Pchabaudichabaudi','PvinckeivinckeiCY'}
show=['PvinckeivinckeiCY','Pfragile','PcoatH','PknowlesiH','PcynM','Pinui','PvivaxP01','Pgonderi','Poc221','PmalariaeUG01']
print('familia | IDs | roedores | ambos lados | min-max |',' '.join(s[:9] for s in show))
for k,c in C.items():
    print(k,len(ids.get(k,[])),sum(c[s] for s in rod),bool(sum(c[s] for s in rod) and sum(c[s] for s in sp if s not in rod)),f'{min(c[s] for s in sp)}-{max(c[s] for s in sp)}',' '.join(str(c[s]) for s in show),sep=' | ')
