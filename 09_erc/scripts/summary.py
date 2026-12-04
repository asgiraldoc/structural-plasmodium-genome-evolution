"""Resumen de los 120 jobs -> v2/resumen_jobs.tsv"""
import os, glob
import pandas as pd
from config import *
rows=[]
for j,(c,sp,lst) in jobs().items():
    W=f'{ERC}/v2/jobs/{j}'; O=f'{W}/OUT_{j}'; log=open(f'{W}/job.log',errors='ignore').read() if os.path.exists(f'{W}/job.log') else ''
    r=dict(job=j,clado=c,especie=sp,categoria=j.split('_')[-2],genes_lista=len(open(f'{ERC}/{lst}').read().split()))
    f=f'{O}/Filtered_genefam_dataset.csv'; r['familias']=len(pd.read_csv(f)) if os.path.exists(f) else 0
    r['reconciliadas']=len(glob.glob(f'{O}/DLCpar/*.locus.recon'))
    e=f'{O}/ERC_results/ERC_results_BXB.tsv'; r['pares_ERC']=sum(1 for _ in open(e))-1 if os.path.exists(e) else 0
    h=glob.glob(f'{O}/ERC_results/Filtered_results/*.tsv'); r['pares_filtro_pearson']=sum(1 for _ in open(h[0]))-1 if h else 0
    r['red_pdf']=len(glob.glob(f'{O}/Network_analyses/*.pdf'))
    if 'SIN_DATOS' in log: s='sin_datos'
    elif 'Traceback' in log: s='REVISAR_traceback'
    elif r['pares_ERC']<1: s='REVISAR_sin_ERC'
    elif r['red_pdf']: s='ok'
    elif 'not enough ERC results' in log: s='ok_sin_red_(pocos_pares)'
    else: s='REVISAR_sin_red'
    r['estado']=s; rows.append(r)
d=pd.DataFrame(rows); d.to_csv(f'{ERC}/v2/resumen_jobs.tsv',sep='\t',index=False)
print(d.groupby(['clado','estado']).size().to_string())
print(d[d.estado!='ok'][['job','familias','pares_ERC','pares_filtro_pearson','estado']].to_string(index=False))
print(d[d.especie.isin(['Pinui','Pfragile','PcyBerok'])][['job','genes_lista','familias','pares_ERC','pares_filtro_pearson','estado']].to_string(index=False))
