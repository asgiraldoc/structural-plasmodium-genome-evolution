import re, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
D='/path/to/home/PfragilePinui/ERC/v2/function_sea'
G=pd.read_csv(f'{D}/clusters_genes.tsv',sep='\t'); E=pd.read_csv(f'{D}/clusters_enriquecimiento.tsv',sep='\t')
INK,MUTED,GRID,BLUE,GRAY='#0b0b0b','#52514e','#e1e0d9','#2a78d6','#c3c2b7'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'text.color':INK,'axes.labelcolor':MUTED,'xtick.color':MUTED,'ytick.color':INK,'axes.edgecolor':GRAY,'pdf.fonttype':42})
CATS=['tandem','proximal','transposed','dispersed']
def clean(ax):
    for s in ('top','right'): ax.spines[s].set_visible(False)
F=G.groupby('HOG').agg(cats=('categoria',lambda x:frozenset(x)),anot=('InterPro',lambda x:x.notna().any()))
T=F.groupby(['cats','anot']).size().unstack(fill_value=0); T=T.reindex(columns=[True,False],fill_value=0); T['n']=T[True]+T[False]; T=T.sort_values('n',ascending=False)
fig=plt.figure(figsize=(9,5.6)); gs=fig.add_gridspec(2,2,width_ratios=[1,3.6],height_ratios=[3,1.4],hspace=.05,wspace=.28)
ax=fig.add_subplot(gs[0,1]); x=np.arange(len(T))
ax.bar(x,T[True],.6,color=BLUE,label='con dominio InterPro',edgecolor='white',linewidth=1)
ax.bar(x,T[False],.6,bottom=T[True],color=GRAY,label='sin dominio InterPro',edgecolor='white',linewidth=1)
for i,n in enumerate(T.n): ax.text(i,n+8,str(n),ha='center',va='bottom',color=INK)
ax.set_xticks([]); ax.set_ylabel('Familias en la intersección'); ax.set_xlim(-.6,len(T)-.4); ax.legend(frameon=False); clean(ax)
ax.set_title('Familias en clusters ERC (SEA, FDR<0.05) por tipo de duplicación',loc='left',fontsize=11)
m=fig.add_subplot(gs[1,1],sharex=ax)
for i,s in enumerate(T.index):
    ys=[CATS.index(c) for c in s]
    m.scatter([i]*4,range(4),s=55,color=GRID); m.scatter([i]*len(ys),ys,s=55,color=INK,zorder=3)
    if len(ys)>1: m.plot([i,i],[min(ys),max(ys)],color=INK,lw=2,zorder=2)
m.set_ylim(3.5,-.5); m.axis('off')
b=fig.add_subplot(gs[1,0],sharey=m); tot=[sum(c in s for s in F.cats) for c in CATS]
b.barh(range(4),tot,.6,color=MUTED); b.invert_xaxis(); b.set_yticks(range(4),CATS); b.yaxis.tick_right(); b.set_xlabel('Total por tipo'); b.set_xlim(max(tot)*1.35,0)
for i,n in enumerate(tot): b.text(n+15,i,str(n),va='center',ha='right')
for s in ('top','left','right'): b.spines[s].set_visible(False)
b.tick_params(right=False)
for ext in ('png','pdf'): fig.savefig(f'{D}/figuras/upset_familias_por_duptype.{ext}',dpi=200,bbox_inches='tight')
FUN=[('Dineína (cadena pesada)',r'[Dd]ynein heavy|dynein motor'),('Kinesina',r'[Kk]inesin'),('Chaperonina TCP-1',r'TCP-1|Cpn60'),
 ('Ubiquitina E2',r'[Uu]biquitin-conjugating'),('Reparación MutS',r'MutS'),('Metiltransferasa de ARN RsmB/NOP2',r'RsmB'),('aminoacil-tRNA sintetasa',r'tRNA synthetase|tRNA ligase'),
 ('Antígeno RESA',r'RESA'),('6-Cys (PRIS)',r'6-Cys'),('MACPF / perforina',r'MACPF|MAC/Perforin'),('Fosfodiesterasa de AMPc/GMPc',r'cyclic nucleotide phosphodiesterase|cyclic-nucleotide phosphodiesterase'),
 ('EMP3 / KAHRP',r'EMP3'),('Superfamilia HAD',r'HAD superfamily'),('Transporte transmembrana',r'transmembrane transport')]
SP=['Pgonderi','PvivaxP01','PvivaxPAM','PvivaxPw1','PvMHC087','PvSY43','PvSY56','PcynM','PcyBerok','Pinui','Pfragile','PcoatH','PknowlesiH','PknowlesiA1H1','PknowlesiMalayanPk1A']
rows=[]
for lab,rx in FUN:
    z=E[E.nombre.str.contains(rx,regex=True)]
    for (sp,cat),g in z.groupby(['especie','categoria']): rows.append((lab,sp,cat,g.en_cluster.max(),g.FDR.min()))
P=pd.DataFrame(rows,columns=['fun','sp','cat','k','fdr']); P.to_csv(f'{D}/figuras/datos_matriz_puntos.tsv',sep='\t',index=False)
cmap=LinearSegmentedColormap.from_list('b',['#86b6ef','#2a78d6','#0d366b']); P['v']=-np.log10(P.fdr); norm=Normalize(-np.log10(.05),max(4,P.v.quantile(.95)))
size=lambda k:18+14*np.minimum(k,12)
fig,axs=plt.subplots(1,4,figsize=(19,6),sharey=True,gridspec_kw={'wspace':.06})
labs=[f for f,_ in FUN]
for ax,cat in zip(axs,CATS):
    z=P[P['cat']==cat]
    sc=ax.scatter([SP.index(s) for s in z.sp],[labs.index(f) for f in z.fun],s=size(z.k),c=z.v,cmap=cmap,norm=norm,zorder=3,edgecolor='white',linewidth=1)
    ax.set_xticks(range(len(SP)),SP,rotation=90,fontsize=8); ax.set_xlim(-.7,len(SP)-.3); ax.set_title(cat,loc='left',fontsize=11)
    ax.set_axisbelow(True); ax.grid(color=GRID,lw=.8); ax.tick_params(length=0); clean(ax)
axs[0].set_yticks(range(len(labs)),labs); axs[0].set_ylim(len(labs)-.4,-.6)
cb=fig.colorbar(sc,ax=axs,fraction=.012,pad=.01,extend='max'); cb.set_label('-log10 FDR del enriquecimiento')
h=[axs[0].scatter([],[],s=size(k),color=MUTED) for k in (2,5,12)]
fig.legend(h,['2','5','12 o más'],title='Familias con la función en el cluster',loc='lower center',ncol=3,frameon=False,bbox_to_anchor=(.5,-.27))
fig.suptitle('Funciones enriquecidas en clusters ERC del clado SEA, por especie y tipo de duplicación',x=.125,ha='left',fontsize=12)
for ext in ('png','pdf'): fig.savefig(f'{D}/figuras/matriz_funcion_especie_duptype.{ext}',dpi=200,bbox_inches='tight')
print(T.to_string()); print(P.groupby('fun').sp.nunique().to_string())
