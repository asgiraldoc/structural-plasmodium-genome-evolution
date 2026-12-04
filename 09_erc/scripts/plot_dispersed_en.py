import numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.transforms import blended_transform_factory
D='/path/to/home/PfragilePinui/ERC/v2/function_sea/figuras'
P=pd.read_csv(f'{D}/datos_matriz_puntos.tsv',sep='\t'); P=P[(P['cat']=='dispersed')&(P.sp!='Pgonderi')].copy()
INK,MUTED,GRID,GRAY='#0b0b0b','#52514e','#e1e0d9','#c3c2b7'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'text.color':INK,'axes.edgecolor':GRAY,'pdf.fonttype':42,'svg.fonttype':'none'})
SP=[('P. vivax',[('PvivaxP01','P01'),('PvivaxPAM','PAM'),('PvivaxPw1','Pw1'),('PvMHC087','MHC087'),('PvSY43','SY43'),('PvSY56','SY56')]),
 ('P. cynomolgi',[('PcynM','M'),('PcyBerok','Berok')]),('P. inui',[('Pinui','Shortti')]),('P. fragile',[('Pfragile','Sri Lanka')]),('P. coatneyi',[('PcoatH','Hackeri')]),
 ('P. knowlesi',[('PknowlesiH','H'),('PknowlesiA1H1','A1H1'),('PknowlesiMalayanPk1A','Pk1A')])]
x={}; groups=[]; pos=0.0
for name,gs in SP:
    start=pos
    for g,_ in gs: x[g]=pos; pos+=1
    groups.append((name,start,pos-1)); pos+=0.6
EN={'Dineína (cadena pesada)':'Dynein heavy chain','Kinesina':'Kinesin','Chaperonina TCP-1':'TCP-1 chaperonin','Antígeno RESA':'RESA antigen','Ubiquitina E2':'Ubiquitin-conjugating enzyme E2',
 'Reparación MutS':'MutS mismatch repair','Metiltransferasa de ARN RsmB/NOP2':'RsmB/NOP2 RNA methyltransferase','aminoacil-tRNA sintetasa':'Aminoacyl-tRNA synthetase',
 'Transporte transmembrana':'Transmembrane transport','Fosfodiesterasa de AMPc/GMPc':'Cyclic nucleotide phosphodiesterase','Superfamilia HAD':'HAD superfamily'}
sp_of={g:n for n,gs in SP for g,_ in gs}; P['species']=P.sp.map(sp_of); P['function']=P.fun.map(EN); assert P['function'].notna().all()
c=P.groupby('function').agg(ns=('species','nunique'),ng=('sp','nunique')).sort_values(['ns','ng'],ascending=False); labs=list(c.index)
P['v']=-np.log10(P.fdr); cmap=LinearSegmentedColormap.from_list('b',['#86b6ef','#2a78d6','#0d366b']); norm=Normalize(-np.log10(.05),4)
size=lambda k:22+16*np.minimum(k,12)
H=0.42*len(labs)+2.6
fig,ax=plt.subplots(figsize=(9.6,H))
sc=ax.scatter(P.sp.map(x),P['function'].map(labs.index),s=size(P.k),c=P.v,cmap=cmap,norm=norm,zorder=3,edgecolor='white',linewidth=1)
ticks=[(x[g],lab) for _,gs in SP for g,lab in gs]
ax.set_xticks([t for t,_ in ticks],[l for _,l in ticks],rotation=90,fontsize=8,color=MUTED)
ax.set_yticks(range(len(labs)),labs); ax.set_ylim(len(labs)-.4,-.6); ax.set_xlim(-.7,pos-.6-.3)
ax.set_axisbelow(True); ax.grid(color=GRID,lw=.8); ax.tick_params(length=0)
for s in ('top','right'): ax.spines[s].set_visible(False)
tr=blended_transform_factory(ax.transData,ax.transAxes)
for name,a,b in groups:
    ax.plot([a-.35,b+.35],[1.025,1.025],transform=tr,color=MUTED,lw=1.2,clip_on=False)
    ax.text((a+b)/2 if b>a else a,1.045,name,transform=tr,ha='center' if b>a else 'left',va='bottom',rotation=0 if b>a else 45,rotation_mode='anchor',style='italic',fontsize=8.5,clip_on=False)
for i,f in enumerate(labs): ax.text(1.025,i,f'{c.ns[f]}/6',transform=blended_transform_factory(ax.transAxes,ax.transData),ha='center',va='center',color=MUTED)
ax.text(1.025,1.025,'Species',transform=ax.transAxes,ha='center',va='bottom',color=MUTED)
cax=fig.add_axes([.99,.3,.015,.42]); cb=fig.colorbar(sc,cax=cax,extend='max'); cb.set_label('-log10 enrichment FDR'); cb.outline.set_visible(False)
h=[ax.scatter([],[],s=size(k),color=MUTED) for k in (2,5,12)]
ax.legend(h,['2','5','≥12'],title='Gene families with the function in the cluster',loc='upper center',bbox_to_anchor=(.5,-.17),ncol=3,frameon=False,labelspacing=1)
fig.suptitle('Enriched functions in ERC clusters of dispersed duplicates, Southeast Asian clade',y=1.07,fontsize=11.5)
for ext in ('png','pdf','svg'): fig.savefig(f'{D}/dotmatrix_dispersed_SEA_en.{ext}',dpi=300,bbox_inches='tight')
print(c.to_string())
