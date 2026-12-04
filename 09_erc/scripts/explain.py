import itertools
import numpy as np, pandas as pd
from config import *
fam={}; edges={}
for c in ('sea','all'):
    st=[]
    for j,(cl,sp,_) in jobs().items():
        if cl!=c: continue
        cat=j.split('_')[-2]; O=f'{ERC}/v2/jobs/{j}/OUT_{j}'
        d=pd.read_csv(f'{O}/ERC_results/ERC_results_BXB.tsv',sep='\t',usecols=['GeneA_HOG','GeneB_HOG','Overlapping_branches','P_R2','P_Pval','Slope','P_FDR_Corrected_Pval'])
        hit=(d.P_R2>=0.5)&(d.P_Pval<=0.05)
        st.append((cat,len(pd.read_csv(f'{O}/Filtered_genefam_dataset.csv')),len(d),d.Overlapping_branches.median(),100*hit.mean(),100*(hit&(d.Slope>0)).sum()/max(hit.sum(),1),int((hit&(d.P_FDR_Corrected_Pval<=0.05)).sum()),int(hit.sum())))
        if cat=='dispersed':
            fam[(c,sp)]=set(pd.read_csv(f'{O}/Filtered_genefam_dataset.csv').HOG.str.split('.').str[1])
            edges[(c,sp)]={frozenset(x) for x in zip(d.GeneA_HOG[hit],d.GeneB_HOG[hit])}
    s=pd.DataFrame(st,columns=['cat','familias','pares','ramas','pct_pasan','pct_pendiente_positiva','pasan_FDR','pasan'])
    g=s.groupby('cat').agg(familias=('familias','median'),pares=('pares','median'),ramas=('ramas','median'),pct_pasan=('pct_pasan','median'),pct_pos=('pct_pendiente_positiva','median'),FDR=('pasan_FDR','sum'),total=('pasan','sum'))
    print('==',c); print(g.round(2).to_string())
    S=[sp for (cl,sp) in fam if cl==c]
    jf=[]; shared=[]; 
    for a,b in itertools.combinations(S,2):
        A,B=fam[c,a],fam[c,b]; I=A&B; jf.append(len(I)/len(A|B))
        ea={e for e in edges[c,a] if e<=I}; eb={e for e in edges[c,b] if e<=I}
        shared.append(len(ea&eb)/max(len(ea|eb),1))
    print(f'dispersed entre especies: familias compartidas (Jaccard mediana)={np.median(jf):.2f}; pares significativos compartidos entre familias comunes (Jaccard mediana)={np.median(shared):.2f}')
