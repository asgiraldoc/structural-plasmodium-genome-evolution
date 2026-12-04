"""Nodos, aristas y comunidades (fast-greedy) por job -> v2/resumen_clusters.tsv"""
import glob
import pandas as pd
from config import *
rows=[]
for j,(c,sp,_) in jobs().items():
    N=f'{ERC}/v2/jobs/{j}/OUT_{j}/Network_analyses'
    r=dict(clado=c,especie=sp,categoria=j.split('_')[-2],nodos=0,aristas=0,comunidades=0,comunidades_3omas=0,mayor=0)
    v=glob.glob(f'{N}/Text_network_vertices*.tsv'); e=glob.glob(f'{N}/Text_network_edges*.tsv'); s=glob.glob(f'{N}/Network_stats*.csv')
    if v and e: r['nodos']=len(pd.read_csv(v[0],sep='\t')); r['aristas']=len(pd.read_csv(e[0],sep='\t'))
    if s:
        z=pd.read_csv(s[0]).groupby('Community_num').size()
        r.update(comunidades=len(z),comunidades_3omas=int((z>=3).sum()),mayor=int(z.max()))
    r['archivos_Comm']=len([f for f in glob.glob(f'{N}/Communities/Comm_*') if 'BACKGROUND' not in f])
    rows.append(r)
d=pd.DataFrame(rows); d.to_csv(f'{ERC}/v2/resumen_clusters.tsv',sep='\t',index=False)
order=['tandem','proximal','transposed','dispersed']
for c in ('sea','all'):
    x=d[d.clado==c].copy()
    x['t']=x.comunidades.astype(str)+' ('+x.comunidades_3omas.astype(str)+')'
    print(f'\n== {c}: comunidades (de 3+ genes)'); print(x.pivot(index='especie',columns='categoria',values='t')[order].to_string())
    x['n']=x.nodos.astype(str)+'/'+x.aristas.astype(str)
    print(f'-- {c}: nodos/aristas'); print(x.pivot(index='especie',columns='categoria',values='n')[order].to_string())
print('\ncoinciden Comm_ y stats:',(d.archivos_Comm==d.comunidades).sum(),'/',len(d))
print(d[d.archivos_Comm!=d.comunidades][['clado','especie','categoria','comunidades','archivos_Comm']].head(8).to_string(index=False))
