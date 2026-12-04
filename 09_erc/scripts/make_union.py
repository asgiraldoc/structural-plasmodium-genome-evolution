"""make_union.py <nombre> <clade> <job...|ALL> : crea una vista de OrthoFinder con solo los HOGs que piden esos jobs"""
import sys, os
import pandas as pd
from config import *
name,clade,*sel=sys.argv[1:]
J=jobs()
if sel==['ALL']: sel=[j for j,v in J.items() if v[0]==clade]
n0=pd.read_csv(f'{OF[clade]}/Phylogenetic_Hierarchical_Orthogroups/N0.tsv',sep='\t',dtype=str)
keep=pd.Series(False,index=n0.index)
for j in sel:
    c,sp,lst=J[j]; assert c==clade,j
    genes=open(f'{ERC}/{lst}').read().split()
    keep|=n0[sp].str.contains('|'.join(genes),case=False,na=False)   # misma seleccion que Phylogenomics.py -a
view=f'{ERC}/v2/union/{name}/OFview'
os.makedirs(f'{view}/Phylogenetic_Hierarchical_Orthogroups',exist_ok=True)
for d in ('Species_Tree','Resolved_Gene_Trees','Orthogroup_Sequences'):
    if not os.path.islink(f'{view}/{d}'): os.symlink(f'{OF[clade]}/{d}',f'{view}/{d}')
n0[keep].to_csv(f'{view}/Phylogenetic_Hierarchical_Orthogroups/N0.tsv',sep='\t',index=False)
print(name,clade,'jobs:',len(sel),'HOGs en la union (antes de filtros -p/-r):',int(keep.sum()))
