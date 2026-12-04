"""derive_job.py <union> <job> [hilos] : arma el job con SOLO sus familias y corre ERC + red"""
import sys, os, glob, shutil, subprocess
import pandas as pd
from config import *
union,job=sys.argv[1:3]; thr=sys.argv[3] if len(sys.argv)>3 else '4'
clade,sp,lst=jobs()[job]
U=f'{ERC}/v2/union/{union}/OUT_union'
W=f'{ERC}/v2/jobs/{job}'; O=f'{W}/OUT_{job}'
shutil.rmtree(W,ignore_errors=True); os.makedirs(f'{O}/DLCpar')
for f in glob.glob(f'{ERC}/*.py')+glob.glob(f'{ERC}/*.R'):
    if os.path.basename(f)!='gen_jobs.py': shutil.copy(f,W)
genes=open(f'{ERC}/{lst}').read().split()
df=pd.read_csv(f'{U}/Filtered_genefam_dataset.csv',dtype=str)
df=df[df[sp].str.contains('|'.join(genes),case=False,na=False)]
df.to_csv(f'{O}/Filtered_genefam_dataset.csv',index=False)
open(f'{W}/A_priori_genes.csv','w').write(sp+'\n'+'\n'.join(genes)+'\n')
for f in ('Species_mapping.csv','Seq_counts_per_species.csv'): shutil.copy(f'{U}/{f}',O)
for f in ('SpeciesTree_rooted_node_labels.txt','speciesIDs.smap'): shutil.copy(f'{U}/DLCpar/{f}',f'{O}/DLCpar')
n=0
for h in df['HOG']:
    fs=glob.glob(f'{U}/DLCpar/{h.split(".",1)[1]}_NODES_BL.txt*')
    n+=any(x.endswith('.dlcpar.locus.recon') for x in fs)
    for x in fs: shutil.copy(x,f'{O}/DLCpar')
log=open(f'{W}/job.log','w')
print(f'familias del job: {len(df)}  con reconciliacion: {n}',file=log,flush=True)
if n<2: print('SIN_DATOS: menos de 2 familias\nDONE',file=log); sys.exit(0)
env=dict(os.environ,PATH=os.path.expanduser('~/.local/share/mamba/envs/ERCnet_env/bin')+':'+os.environ['PATH'])
def run(cmd): return subprocess.call(cmd,cwd=W,env=env,stdout=log,stderr=log,stdin=subprocess.DEVNULL)
run(['./ERC_analyses.py','-j',job,'-m',thr,'-b','BXB','-s',sp])
res=f'{O}/ERC_results/ERC_results_BXB.tsv'
if not os.path.exists(res) or sum(1 for _ in open(res))<2: print('ERROR: ERC sin resultados',file=log); sys.exit(1)
shutil.copy(res,W)
pfx=pd.read_csv(f'{O}/Species_mapping.csv').set_index('SpeciesID').loc[sp,'Prefix']
run(['./Network_analyses.py','-j',job,'-f','ERC_results_BXB.tsv','-y','fg','-s',pfx])
print('DONE',file=log)
