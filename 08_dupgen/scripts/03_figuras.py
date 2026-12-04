#!/usr/bin/env python3
"""Heatmaps log2(OR) termino x especie por modo."""
import os, pandas as pd, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); os.makedirs('figuras',exist_ok=True)
SEA="Pfragile PcoatH PknowlesiA1H1 PknowlesiH PknowlesiMalayanPk1A PcynM PcyBerok Pinui PvSY43 PvSY56 PvMHC087 PvivaxPAM PvivaxPw1 PvivaxP01".split()
OTH="Pgonderi PmalariaeUG01 PbrasilianumBolivianI Poc221 Pow222 Pfalciparum3D7 Pfalciparum7G8 PpraefalciparumG01 PreichenowiCDC PgaboniSY75 PblacklockiG01 PbillcollinsiG01 PadleriG01 PbergheiANKA Pchabaudichabaudi Pyoeliiyoelii17X PvinckeivinckeiCY".split()
FULL=dict(TD="tandem",PD="proximal",TRD="transposed",DSD="dispersed")
G=dict(Pfragile="fragile",PcoatH="coatneyi H",PknowlesiA1H1="knowlesi A1H1",PknowlesiH="knowlesi H",PknowlesiMalayanPk1A="knowlesi MalayanPk1A",PcynM="cynomolgi M",PcyBerok="cynomolgi Berok",Pinui="inui",PvSY43="vivax-like SY43",PvSY56="vivax-like SY56",PvMHC087="vivax MHC087",PvivaxPAM="vivax PAM",PvivaxPw1="vivax PvW1",PvivaxP01="vivax P01",Pgonderi="gonderi",PmalariaeUG01="malariae UG01",PbrasilianumBolivianI="brasilianum Bolivian I",Poc221="ovale curtisi 221",Pow222="ovale wallikeri 222",Pfalciparum3D7="falciparum 3D7",Pfalciparum7G8="falciparum 7G8",PpraefalciparumG01="praefalciparum G01",PreichenowiCDC="reichenowi CDC",PgaboniSY75="gaboni SY75",PblacklockiG01="blacklocki G01",PbillcollinsiG01="billcollinsi G01",PadleriG01="adleri G01",PbergheiANKA="berghei ANKA",Pchabaudichabaudi="chabaudi",Pyoeliiyoelii17X="yoelii 17X",PvinckeivinckeiCY="vinckei CY")
NAMES={k:"P. "+v for k,v in G.items()}
for st,order in(('A',SEA),('B',SEA+OTH)):
    for f in('todos','sin_variantes'):
        e=pd.read_csv(f'results/{st}_{f}_enriquecimiento_completo.tsv.gz',sep='\t')
        for m in('TD','PD','TRD','DSD'):
            x=e[(e.modo==m)&~e.nombre.astype(str).str.startswith('obsolete')]; n=x[x.q<0.05].groupby('termino').especie.nunique().sort_values(ascending=False)
            if n.empty: continue
            M=x[x.termino.isin(n.index)].pivot_table(index='termino',columns='especie',values='k').fillna(0)
            keep=M.loc[n.index].drop_duplicates().index
            v=x[x.termino.isin(keep)].assign(l=np.log2(x.OR)).pivot_table(index='termino',columns='especie',values='l').var(axis=1)
            top=list(keep[:20]); top+=[t for t in v[keep].sort_values(ascending=False).index if t not in top][:15]
            sub=x[x.termino.isin(top)]
            P=lambda c: sub.pivot_table(index='termino',columns='especie',values=c).reindex(index=top,columns=order)
            L=np.log2(P('OR')); Q=P('q'); nom=sub.drop_duplicates('termino').set_index('termino').nombre
            fig,ax=plt.subplots(figsize=(5+.3*len(order),1.8+.26*len(top)))
            cm=plt.get_cmap('RdBu_r').copy(); cm.set_bad('#dddddd')
            im=ax.imshow(np.ma.masked_invalid(L.values),cmap=cm,vmin=-6,vmax=6,aspect='auto')
            for i,j in zip(*np.where(Q.values<0.05)): ax.text(j,i,'*',ha='center',va='center',fontsize=8)
            ax.set_xticks(range(len(order)),[NAMES[o] for o in order],rotation=90,fontsize=7,style='italic'); ax.set_yticks(range(len(top)),[str(nom.get(t,t))[:60] for t in top],fontsize=7)
            if len(top)>20: ax.axhline(19.5,color='k',lw=1)
            if st=='B': ax.axvline(len(SEA)-.5,color='k',lw=1)
            ax.set_title(f'Set {st} · {FULL[m]} duplicates · {dict(todos="all genes",sin_variantes="variant families excluded")[f]}  (* FDR<0.05; top: most shared, bottom: most variable)',fontsize=9)
            fig.colorbar(im,ax=ax,shrink=.5,label='Enrichment (log2 odds ratio)')
            fig.tight_layout(); fig.savefig(f'figuras/{st}_{f}_{m}.png',dpi=180); fig.savefig(f'figuras/{st}_{f}_{m}.pdf'); plt.close(fig)
