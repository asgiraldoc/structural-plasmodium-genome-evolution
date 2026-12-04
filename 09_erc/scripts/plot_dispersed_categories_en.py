import re, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.transforms import blended_transform_factory
D='/path/to/home/PfragilePinui/ERC/v2/function_sea/figuras'
R=pd.read_csv(f'{D}/datos_todas_funciones_dispersed.tsv',sep='\t'); R=R[R.especie!='Pgonderi'].copy()
CATS=[ # (categoria, regex sobre el nombre de la funcion); el primero que casa gana
 ('Dynein heavy chain',r'^Dynein'),
 ('Kinesin',r'^Kinesin'),
 ('Microtubule & cytoskeleton (other)',r'^Microtubule|motile cilium|SF-assemblin|tubulin binding|cytoskeletal|cell projection|organelle assembly'),
 ('Chaperones & protein folding',r'TCP-1|isomerase activity$|isomerase activity|DnaJ'),
 ('Ubiquitin & RING zinc fingers',r'Ubiquitin|Zinc finger'),
 ('Kinases, phosphorylation & protein modification',r'kinase|phosphorylation|phosphotransferase|phosphorus-containing|phosphate-containing|phosphatase|modification|^transferase activity$'),
 ('Methyltransferases (RsmB/NOP2, SAM)',r'methyltransferase'),
 ('Aminoacyl-tRNA synthetases',r'tRNA synthetase'),
 ('RNA & DNA helicases',r'helicase|SNF2'),
 ('DNA repair, replication & recombination',r'DNA|MutS|MCM|replication fork|Spo11|nuclease|exonuclease'),
 ('RNA metabolism, transcription & translation',r'RNA|mRNA|Translation|RPB3|OB-fold'),
 ('Parasite exported & surface antigens',r'RESA|TWTR|PHIST|CPW-WPC'),
 ('Membrane transporters',r'transporter|ABC'),
 ('Vesicle trafficking (COPII, Arf)',r'COPII|endomembrane|localization$|GTPase activating|Arf'),
 ('Cyclic nucleotide signalling (PDE)',r'phosphodiesterase'),
 ('Peptidases',r'Peptidase|peptidase|aminohydrolase'),
 ('WD40, RCC1 & WW repeat domains',r'WD|RCC1|WW domain'),
 ('Metabolism & redox',r'acetyl-CoA|oxidoreductase|NAD/FAD|AhpC|Rossmann|Triosephosphate|aminoacyltransferase'),
 ('AAA+/P-loop ATPases & nucleotide binding',r'ATP binding|P-loop|AAA|acid anhydrides|nucleoside phosphate|small molecule|anion binding|carbohydrate derivative|heterocyclic|ion binding|^binding$'),
 ('Generic GO terms',r'.'),
]
def cat(f):
    for n,rx in CATS:
        if re.search(rx,f): return n
R['categoria']=R.funcion.map(cat)
M=R.groupby('categoria').funcion.apply(lambda x:' ; '.join(sorted(set(x)))); M.to_csv(f'{D}/mapeo_funciones_a_categorias.tsv',sep='\t')
P=R.sort_values('fdr').groupby(['categoria','especie']).agg(k=('k','max'),fdr=('fdr','min'),n_func=('funcion','nunique')).reset_index().rename(columns={'especie':'sp','categoria':'function'})
P.to_csv(f'{D}/datos_categorias_dispersed.tsv',sep='\t',index=False)
INK,MUTED,GRID,GRAY='#0b0b0b','#52514e','#e1e0d9','#c3c2b7'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'text.color':INK,'axes.edgecolor':GRAY,'pdf.fonttype':42,'svg.fonttype':'none'})
SP=[('P. vivax',[('PvivaxP01','P01'),('PvivaxPAM','PAM'),('PvivaxPw1','Pw1'),('PvMHC087','MHC087'),('PvSY43','SY43'),('PvSY56','SY56')]),
 ('P. cynomolgi',[('PcynM','M'),('PcyBerok','Berok')]),('P. inui',[('Pinui','Shortti')]),('P. fragile',[('Pfragile','Sri Lanka')]),('P. coatneyi',[('PcoatH','Hackeri')]),
 ('P. knowlesi',[('PknowlesiH','H'),('PknowlesiA1H1','A1H1'),('PknowlesiMalayanPk1A','Pk1A')])]
x={}; groups=[]; pos=0.0
for name,gs in SP:
    s=pos
    for g,_ in gs: x[g]=pos; pos+=1
    groups.append((name,s,pos-1)); pos+=0.6
P['species']=P.sp.map({g:n for n,gs in SP for g,_ in gs})
c=P.groupby('function').agg(ns=('species','nunique'),ng=('sp','nunique'),kk=('k','max')).sort_values(['ns','ng','kk'],ascending=False)
c=c.drop('Generic GO terms').append(c.loc[['Generic GO terms']]) if hasattr(c,'append') else pd.concat([c.drop('Generic GO terms'),c.loc[['Generic GO terms']]])
labs=list(c.index)
P['v']=-np.log10(P.fdr); cmap=LinearSegmentedColormap.from_list('b',['#86b6ef','#2a78d6','#0d366b']); norm=Normalize(-np.log10(.05),4)
size=lambda k:25+18*np.minimum(k,25)/2
fig,ax=plt.subplots(figsize=(9.8,0.42*len(labs)+2.4)); fig.subplots_adjust(top=.87,bottom=.16,left=.34,right=.88)
sc=ax.scatter(P.sp.map(x),P['function'].map(labs.index),s=size(P.k),c=P.v,cmap=cmap,norm=norm,zorder=3,edgecolor='white',linewidth=1)
ticks=[(x[g],l) for _,gs in SP for g,l in gs]
ax.set_xticks([t for t,_ in ticks],[l for _,l in ticks],rotation=90,fontsize=8,color=MUTED)
ax.set_yticks(range(len(labs)),labs,fontsize=8.5); ax.set_ylim(len(labs)-.4,-.6); ax.set_xlim(-.7,pos-.9)
ax.set_axisbelow(True); ax.grid(color=GRID,lw=.8); ax.tick_params(length=0)
for s in ('top','right'): ax.spines[s].set_visible(False)
tr=blended_transform_factory(ax.transData,ax.transAxes)
for name,a,b in groups:
    ax.plot([a-.35,b+.35],[1.012,1.012],transform=tr,color=MUTED,lw=1.2,clip_on=False)
    ax.text((a+b)/2 if b>a else a,1.025,name,transform=tr,ha='center' if b>a else 'left',va='bottom',rotation=0 if b>a else 45,rotation_mode='anchor',style='italic',fontsize=8.5,clip_on=False)
for i,f in enumerate(labs): ax.text(1.02,i,f'{c.ns[f]}/6',transform=blended_transform_factory(ax.transAxes,ax.transData),ha='center',va='center',color=MUTED)
ax.text(1.02,1.012,'Species',transform=ax.transAxes,ha='center',va='bottom',color=MUTED)
cax=fig.add_axes([.93,.45,.015,.2]); cb=fig.colorbar(sc,cax=cax,extend='max'); cb.set_label('-log10 enrichment FDR'); cb.outline.set_visible(False)
h=[ax.scatter([],[],s=size(k),color=MUTED) for k in (2,10,25)]
ax.legend(h,['2','10','≥25'],title='Gene families in the cluster carrying the function',loc='upper center',bbox_to_anchor=(.5,-.13),ncol=3,frameon=False,labelspacing=1)
fig.text(.02,.995,'Functional categories enriched in ERC clusters of dispersed duplicates, Southeast Asian clade',fontsize=11.5,va='top')
for ext in ('png','pdf','svg'): fig.savefig(f'{D}/dotmatrix_dispersed_SEA_categories_en.{ext}',dpi=300,bbox_inches='tight')
print(len(labs),'categorias'); print(c.to_string()); print((R.groupby('categoria').funcion.nunique()).to_string())
