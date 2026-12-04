#!/usr/bin/env python3
"""Simple summary figure (English): is each function enriched in each duplication mode, in each species?"""
import os, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.lines import Line2D
from scipy.stats import hypergeom
from statsmodels.stats.multitest import multipletests
os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
A=[('Pfragile','P. fragile'),('PcoatH','P. coatneyi'),('PknowlesiH','P. knowlesi'),('PcynM','P. cynomolgi'),('Pinui','P. inui'),('PvSY56','P. vivax-like'),('PvivaxP01','P. vivax')]
B=A+[('Pgonderi','P. gonderi'),('PmalariaeUG01','P. malariae'),('PbrasilianumBolivianI','P. brasilianum'),('Poc221','P. ovale curtisi'),('Pow222','P. ovale wallikeri'),
 ('Pfalciparum3D7','P. falciparum'),('PpraefalciparumG01','P. praefalciparum'),('PreichenowiCDC','P. reichenowi'),('PgaboniSY75','P. gaboni'),('PblacklockiG01','P. blacklocki'),('PbillcollinsiG01','P. billcollinsi'),('PadleriG01','P. adleri'),
 ('PbergheiANKA','P. berghei'),('Pchabaudichabaudi','P. chabaudi'),('Pyoeliiyoelii17X','P. yoelii'),('PvinckeivinckeiCY','P. vinckei')]
ROWS=[('TD','Papain family cysteine protease','Cysteine proteases (papain)'),('TD','Sexual stage antigen s48/45 domain','s48/45 sexual-stage antigens'),
 ('TD','Plasmodium RESA N-terminal','PHIST/RESA exported proteins †'),
 ('PD','MAC/Perforin domain','MAC/Perforin proteins'),('PD','Plasmodium RESA N-terminal','PHIST/RESA exported proteins †'),
 ('TRD','ATP binding','ATP binding'),
 ('DSD','TCP-1/cpn60 chaperonin family','Chaperonins'),('DSD','Protein kinase domain','Protein kinases'),('DSD','Ras family','Ras GTPases'),
 ('DSD','PIR','PIR proteins †'),('DSD','SICA extracellular alpha domain','SICAvar variant antigens †')]
TITLE={'TD':'Tandem','PD':'Proximal','TRD':'Transposed','DSD':'Dispersed'}
for st,sp,label in(('A',A,'Southeast Asian clade (outgroup: P. gonderi)'),('B',B,'All species (outgroup: P. relictum)')):
    e=pd.read_csv(f'results/{st}_todos_enriquecimiento_completo.tsv.gz',sep='\t')
    g=pd.read_csv('results/tabla_maestra_genes.tsv',sep='\t'); g=g[(g.set==st)&g.Pfam.notna()]
    new=[]
    for k,_ in sp:
        u=g[g.especie==k]; pir=u.Pfam.str.contains('PF05795|PF06022'); dup=u.modo=='DSD'
        N,K,n,x=len(u),int(pir.sum()),int(dup.sum()),int((pir&dup).sum())
        if K<5: continue
        pv=hypergeom.sf(x-1,N,K,n)
        others=e[(e.especie==k)&(e.modo=='DSD')&(e.ontologia=='Pfam')&~e.termino.isin(['PF05795','PF06022'])].p
        q=multipletests(np.r_[pv,others],method='fdr_bh')[1][0]
        new.append(dict(especie=k,modo='DSD',nombre='PIR',q=q,OR=(x+.5)*(N-K-n+x+.5)/((K-x+.5)*(n-x+.5))))
        print(st,k,'PIR genes',K,'dispersed',x,'OR %.1f q %.2g'%(new[-1]['OR'],q))
    e=pd.concat([e,pd.DataFrame(new)],ignore_index=True)
    fig,ax=plt.subplots(figsize=(4.6+.42*len(sp),7.2)); norm=LogNorm(2,200); cmap=plt.get_cmap('viridis_r')
    y=0; yt=[]; yl=[]; prev=None
    for mode,term,lab in ROWS:
        if mode!=prev:
            ax.text(-0.7,y,TITLE[mode]+' duplicates',fontweight='bold',fontsize=9.5,va='center'); y+=1; prev=mode
        x=e[(e.modo==mode)&(e.nombre==term)].set_index('especie')
        for i,(k,_) in enumerate(sp):
            if k not in x.index: ax.text(i,y,'‡' if term=='PIR' and k in('Pfragile','Pinui') else '–',ha='center',va='center',color='#999999'); continue
            r=x.loc[k]
            if r.q<0.05: ax.scatter(i,y,s=110,color=cmap(norm(min(max(r.OR,2),200))),edgecolor='black',linewidth=.4)
            else: ax.scatter(i,y,s=45,facecolor='white',edgecolor='#999999')
        yt.append(y); yl.append(lab); y+=1
    ax.set_xlim(-.7,len(sp)-.3); ax.set_ylim(y-.4,-.6)
    ax.set_xticks(range(len(sp)),[n for _,n in sp],rotation=55,ha='right',style='italic',fontsize=9)
    ax.set_yticks(yt,yl,fontsize=9); ax.tick_params(length=0)
    for s in ax.spines.values(): s.set_visible(False)
    if st=='B':
        keys=[k for k,_ in sp]
        for first,last in(('Pfalciparum3D7',None),('PbergheiANKA',None),('Pgonderi',None)): ax.axvline(keys.index(first)-.5,color='#bbbbbb',lw=1)
    ax.set_title('Which functions are over-represented in each duplication type?\n'+label,fontsize=11,loc='left')
    cb=fig.colorbar(plt.cm.ScalarMappable(norm=norm,cmap=cmap),ax=ax,shrink=.45,pad=.02); cb.set_label('Enrichment strength (odds ratio)')
    cb.set_ticks([2,5,10,20,50,100,200],labels=['≤2','5','10','20','50','100','≥200'])
    h=[Line2D([],[],marker='o',ls='',color='#444444',ms=9,label='Significantly enriched (FDR < 0.05)'),
       Line2D([],[],marker='o',ls='',mfc='white',mec='#999999',ms=6,label='Tested, not significant'),
       Line2D([],[],marker='_',ls='',color='#999999',ms=8,label='Not testable (<5 annotated genes or term too broad)')]
    fig.legend(handles=h,loc='lower left',bbox_to_anchor=(0,.055 if st=='A' else 0),fontsize=8.5,frameon=False,ncol=1 if st=='A' else 3)
    fig.text(.02 if st=='A' else .99,.01,'† multigene families\n‡ very few PIR genes',ha='left' if st=='A' else 'right',fontsize=8)
    fig.tight_layout(rect=(0,.14 if st=='A' else .06,1,1))
    for ext in('png','pdf'): fig.savefig(f'figuras/Summary_{st}.{ext}',dpi=200)
