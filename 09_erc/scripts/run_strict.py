"""Redes SEA en modo estricto (-S: pendiente>0, R2>0.5, FDR<0.05) en v2/strict_sea/"""
import os, glob, shutil, subprocess
import pandas as pd
from concurrent.futures import ThreadPoolExecutor
from config import *
env=dict(os.environ,PATH=os.path.expanduser('~/.local/share/mamba/envs/ERCnet_env/bin')+':'+os.environ['PATH'])
def one(item):
    j,(c,sp,_)=item
    S=f'{ERC}/v2/jobs/{j}/OUT_{j}'; W=f'{ERC}/v2/strict_sea/{j}'; O=f'{W}/OUT_{j}'
    shutil.rmtree(W,ignore_errors=True); os.makedirs(f'{O}/ERC_results'); os.makedirs(f'{O}/benchmark')
    for f in glob.glob(f'{ERC}/*.py')+glob.glob(f'{ERC}/*.R'):
        if not f.endswith('gen_jobs.py'): shutil.copy(f,W)
    for d in (W,f'{O}/ERC_results'): os.symlink(f'{S}/ERC_results/ERC_results_BXB.tsv',f'{d}/ERC_results_BXB.tsv')
    for f in ('Species_mapping.csv','Filtered_genefam_dataset.csv'): shutil.copy(f'{S}/{f}',O)
    pfx=pd.read_csv(f'{O}/Species_mapping.csv').set_index('SpeciesID').loc[sp,'Prefix']
    with open(f'{W}/job.log','w') as log:
        subprocess.call(['./Network_analyses.py','-j',j,'-f','ERC_results_BXB.tsv','-y','fg','-s',pfx,'-S'],cwd=W,env=env,stdout=log,stderr=log,stdin=subprocess.DEVNULL)
    t=open(f'{W}/job.log').read()
    s='red' if glob.glob(f'{O}/Network_analyses/*.pdf') else ('sin_red_pocos_pares' if 'not enough ERC results' in t else 'REVISAR')
    return j,s
sea=[(j,v) for j,v in jobs().items() if v[0]=='sea']
with ThreadPoolExecutor(8) as ex: res=list(ex.map(one,sea))
print(pd.Series([s for _,s in res]).value_counts().to_string())
for j,s in res:
    if s!='red': print(j,s)
