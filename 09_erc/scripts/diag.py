import glob, os, re
from Bio import Phylo
ERC='/path/to/home/PfragilePinui/ERC'
def cmp(A,B,label):
    print('==',label)
    for sub,suf in [('HOG_seqs','.fa'),('Alns','.fa'),('Gb_alns','.fa'),('BS_trees','_BS.treefile'),('Rearranged_trees','_BS.treefile_recs.nwk'),('BL_trees','_BL.treefile'),('DLCpar','_NODES_BL.txt'),('DLCpar','_NODES_BL.txt.dlcpar.locus.recon')]:
        same=diff=0
        for f in glob.glob(f'{A}/{sub}/*'):
            n=os.path.basename(f)
            if not n.endswith(suf) or not os.path.isfile(f'{B}/{sub}/{n}'): continue
            x,y=open(f).read(),open(f'{B}/{sub}/{n}').read()
            if sub in('HOG_seqs','Alns'): x,y=sorted(x.split('>')),sorted(y.split('>'))
            same+=x==y; diff+=x!=y
        print(f'  {sub:17s}{suf:36s} iguales={same} distintos={diff}')
    d=[]
    for f in glob.glob(f'{A}/BL_trees/*_BL.treefile'):
        g=f'{B}/BL_trees/{os.path.basename(f)}'
        if os.path.exists(g):
            a=Phylo.read(f,'newick').total_branch_length(); b=Phylo.read(g,'newick').total_branch_length(); d.append(abs(a-b)/max(a,1e-9))
    d.sort(); print(f'  diferencia relativa de largo total BL: mediana={d[len(d)//2]:.4f} max={d[-1]:.3f}')
cmp(f'{ERC}/v1_perjob/jobs/Pinui_tandem_sea/OUT_Pinui_tandem_sea', f'{ERC}/v2/union/test_sea/OUT_union','v1 Pinui_tandem vs union test_sea')
cmp(f'{ERC}/v1_perjob/jobs/Pinui_tandem_sea/OUT_Pinui_tandem_sea', f'{ERC}/v1_perjob/jobs/PcoatH_tandem_sea/OUT_PcoatH_tandem_sea','CONTROL: v1 Pinui_tandem vs v1 PcoatH_tandem (familias compartidas, metodo ORIGINAL)')
