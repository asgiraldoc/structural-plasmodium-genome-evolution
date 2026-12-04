"""Control: ERC sobre el MISMO set de familias partiendo de distintas corridas de arboles"""
import os, glob, shutil, subprocess
import pandas as pd
from config import ERC
SRC={'A_v1_Pinui':f'{ERC}/v1_perjob/jobs/Pinui_tandem_sea/OUT_Pinui_tandem_sea',
     'B_v1_PcoatH':f'{ERC}/v1_perjob/jobs/PcoatH_tandem_sea/OUT_PcoatH_tandem_sea',
     'C_v2_union':f'{ERC}/v2/union/test_sea/OUT_union',
     'A2_v1_Pinui_repetido':f'{ERC}/v1_perjob/jobs/Pinui_tandem_sea/OUT_Pinui_tandem_sea'}
ids=None
for s in SRC.values():
    h={os.path.basename(f).split('_')[0] for f in glob.glob(f'{s}/DLCpar/*.dlcpar.locus.recon')}
    ids=h if ids is None else ids&h
print('familias compartidas:',len(ids))
env=dict(os.environ,PATH=os.path.expanduser('~/.local/share/mamba/envs/ERCnet_env/bin')+':'+os.environ['PATH'])
res={}
for k,s in SRC.items():
    W=f'{ERC}/v2/control/{k}'; O=f'{W}/OUT_{k}'; shutil.rmtree(W,ignore_errors=True); os.makedirs(f'{O}/DLCpar')
    for f in glob.glob(f'{ERC}/*.py')+glob.glob(f'{ERC}/*.R'): shutil.copy(f,W)
    df=pd.read_csv(f'{s}/Filtered_genefam_dataset.csv',dtype=str); df=df[df.HOG.str.split('.').str[1].isin(ids)].sort_values('HOG'); df.to_csv(f'{O}/Filtered_genefam_dataset.csv',index=False)
    for f in ('Species_mapping.csv','Seq_counts_per_species.csv'): shutil.copy(f'{s}/{f}',O)
    for f in ('SpeciesTree_rooted_node_labels.txt','speciesIDs.smap'): shutil.copy(f'{s}/DLCpar/{f}',f'{O}/DLCpar')
    for h in ids:
        for f in glob.glob(f'{s}/DLCpar/{h}_NODES_BL.txt*'): shutil.copy(f,f'{O}/DLCpar')
    subprocess.call(['./ERC_analyses.py','-j',k,'-m','4','-b','BXB','-s','Pinui'],cwd=W,env=env,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
    d=pd.read_csv(f'{O}/ERC_results/ERC_results_BXB.tsv',sep='\t')
    d['par']=[' '.join(sorted(x)) for x in zip(d.GeneA_HOG,d.GeneB_HOG)]; res[k]=d.set_index('par')
def sig(d): return set(d.index[(d.P_R2>=0.5)&(d.P_Pval<=0.05)])
for x,y in [('A_v1_Pinui','A2_v1_Pinui_repetido'),('A_v1_Pinui','B_v1_PcoatH'),('A_v1_Pinui','C_v2_union'),('B_v1_PcoatH','C_v2_union')]:
    a,b=res[x],res[y]; m=a.join(b,lsuffix='_1',rsuffix='_2',how='inner'); s1,s2=sig(a),sig(b)
    print(f'{x:12s} vs {y:22s} pares={len(m)} r(P_R2)={m.P_R2_1.corr(m.P_R2_2):.3f} r(S_R2)={m.S_R2_1.corr(m.S_R2_2):.3f} hits_red={len(s1)}/{len(s2)} comunes={len(s1&s2)} Jaccard={len(s1&s2)/max(len(s1|s2),1):.2f}')
