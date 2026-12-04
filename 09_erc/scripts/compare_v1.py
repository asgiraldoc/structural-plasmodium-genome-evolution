"""compare_v1.py <job...> : compara resultados ERC del metodo nuevo (v2) contra el viejo (v1_perjob)"""
import sys
import pandas as pd
from config import *
for j in sys.argv[1:]:
    a=pd.read_csv(f'{ERC}/v1_perjob/jobs/{j}/OUT_{j}/ERC_results/ERC_results_BXB.tsv',sep='\t')
    b=pd.read_csv(f'{ERC}/v2/jobs/{j}/OUT_{j}/ERC_results/ERC_results_BXB.tsv',sep='\t')
    fa=pd.read_csv(f'{ERC}/v1_perjob/jobs/{j}/OUT_{j}/Filtered_genefam_dataset.csv').HOG
    fb=pd.read_csv(f'{ERC}/v2/jobs/{j}/OUT_{j}/Filtered_genefam_dataset.csv').HOG
    print(f'\n== {j}\nfamilias v1={len(fa)} v2={len(fb)} identicas={set(fa)==set(fb)}')
    for d in (a,b): d['par']=[' '.join(sorted(x)) for x in zip(d.GeneA_HOG,d.GeneB_HOG)]
    m=a.merge(b,on='par',suffixes=('_1','_2'))
    print(f'pares v1={len(a)} v2={len(b)} comunes={len(m)}')
    for c in [c for c in a.columns if c in ('Overlapping_branches','Slope','P_R2','S_R2','K_Tau')]:
        x,y=pd.to_numeric(m[c+'_1'],errors='coerce'),pd.to_numeric(m[c+'_2'],errors='coerce')
        print(f'  {c}: correlacion v1/v2={x.corr(y):.4f}  |dif| mediana={(x-y).abs().median():.4g}  pares con |dif|>0.1: {int(((x-y).abs()>0.1).sum())}')
    print('columnas:',list(a.columns)[:12])
