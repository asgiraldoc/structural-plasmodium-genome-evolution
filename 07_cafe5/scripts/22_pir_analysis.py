#!/usr/bin/env python3
"""Analisis solo de PIR a partir de 05_allvsall (PIR_genes.tsv y allvsall.tsv). Ejecutar desde CAFE5/."""
import csv,collections as C,statistics as st
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, numpy as np
D='05_allvsall/'; O=D+'analisis/'
G={r['gene']:r for r in csv.DictReader(open(D+'PIR_genes.tsv'),delimiter='\t')}
col={r['species']:r['colour'] for r in csv.DictReader(open(D+'species_colours.csv'))}
SP=[s for s in col if any(r['species']==s for r in G.values())]   # orden: roedores, relacionados, SEA
rod={'PbergheiANKA','Pyoeliiyoelii17X','Pchabaudichabaudi','PvinckeivinckeiCY'}
rel={'Pgonderi','Poc221','Pow222','PmalariaeUG01','PbrasilianumBolivianI'}
clade={s:'Rodent' if s in rod else 'Related' if s in rel else 'SEA' for s in SP}
E={}
for l in open(D+'allvsall.tsv'):
    q,s,pid,ln,ql,sl,ev,bs,qc=l.split('\t')
    if q==s: continue
    k=(q,s) if q<s else (s,q); bs=float(bs)
    if k not in E or bs>E[k][0]: E[k]=(bs,float(pid),min(1,int(ln)/max(int(ql),int(sl))))
def write(name,head,rows):
    with open(O+name,'w') as o:
        w=csv.writer(o,delimiter='\t'); w.writerow(head); w.writerows(rows)
def species(s):
    for pre,n in (('Pknowlesi','knowlesi'),('Pvivax','vivax'),('Pcy','cynomolgi'),('PvSY','vivax-like'),('PvMHC','vivax')):
        if s.startswith(pre): return n
    return s
genes=C.defaultdict(list)
for g,r in G.items(): genes[r['species']].append(g)

EV=['Pfam_domain','orthogroup','pirlike_GFF','best_hit_to_PIR']
write('1_counts.tsv',['species','clade','total']+EV+['median_length'],
 [[s,clade[s],len(genes[s])]+[sum(G[g]['evidence']==e for g in genes[s]) for e in EV]+[st.median(int(G[g]['length']) for g in genes[s])] for s in SP])

rows=[]
for name,mi,mc in [('id30_cov50',30,.5),('id50_cov70',50,.7),('id70_cov70',70,.7)]:
    par={g:g for g in G}
    def f(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for (a,b),v in E.items():
        if G[a]['species']==G[b]['species'] and v[1]>=mi and v[2]>=mc: par[f(a)]=f(b)
    for s in SP:
        v=sorted(C.Counter(f(g) for g in genes[s]).values(),reverse=True); n=len(genes[s])
        rows.append([name,s,clade[s],n,len(v),sum(x==1 for x in v),round(100*sum(x for x in v if x>1)/n,1),v[0],round(100*v[0]/n,1),round(1/sum((x/n)**2 for x in v),1)])
write('2_within_species_groups.tsv',['filter','species','clade','PIR_genes','groups','singletons','pct_genes_with_paralog','largest','pct_in_largest','effective_n_groups'],rows)
W=rows

own={};oth={}
for (a,b),(bs,pid,cl) in E.items():
    if cl<.5: continue
    for x,y in ((a,b),(b,a)):
        if G[x]['species']==G[y]['species']: d=own
        elif species(G[x]['species'])!=species(G[y]['species']): d=oth
        else: continue
        if x not in d or bs>d[x][0]: d[x]=(bs,pid,y)
write('3_nearest_relative.tsv',['gene','species','best_same_genome','identity_same','best_other_species','other_species_genome','identity_other','closer'],
 [[g,r['species']]+([own[g][2],own[g][1]] if g in own else ['',''])+([oth[g][2],G[oth[g][2]]['species'],oth[g][1]] if g in oth else ['','',''])
  +['none' if g not in own and g not in oth else 'same_genome' if g in own and (g not in oth or own[g][0]>oth[g][0]) else 'other_species' if g in oth and (g not in own or oth[g][0]>own[g][0]) else 'tie'] for g,r in G.items()])
near=[]
for s in SP:
    n=len(genes[s]); c=C.Counter()
    for g in genes[s]:
        a=own.get(g,(0,))[0]; b=oth.get(g,(0,))[0]
        c['none' if not a and not b else 'same' if a>b else 'other' if b>a else 'tie']+=1
    med=lambda d:round(st.median(v),1) if (v:=[d[g][1] for g in genes[s] if g in d]) else ''
    near.append([s,clade[s],n]+[round(100*c[k]/n,1) for k in ('same','other','tie','none')]+[med(own),med(oth)])
write('4_nearest_by_species.tsv',['species','clade','PIR_genes','pct_closer_same_genome','pct_closer_other','pct_tie','pct_none','median_identity_same_genome','median_identity_other'],near)

nb=C.defaultdict(set)
for (a,b),v in E.items():
    if v[1]>=50 and v[2]>=.7: nb[a].add(G[b]['species']); nb[b].add(G[a]['species'])
M=np.array([[100*sum(t in nb[g] for g in genes[s])/len(genes[s]) for t in SP] for s in SP])
write('5_species_sharing_id50.tsv',['species']+SP,[[s]+[round(x,1) for x in M[i]] for i,s in enumerate(SP)])

def save(n): plt.tight_layout(); plt.savefig(O+n+'.pdf'); plt.savefig(O+n+'.png',dpi=200); plt.close()
y=np.arange(len(SP))
def axis(ax): ax.set_yticks(y,SP,fontsize=8); ax.invert_yaxis()
fig,ax=plt.subplots(figsize=(8,7)); n=[len(genes[s]) for s in SP]
ax.barh(y,n,color=[col[s] for s in SP]); axis(ax)
for i,v in enumerate(n): ax.text(v+10,i,v,va='center',fontsize=7)
ax.set_xlabel('PIR genes'); ax.set_title('PIR repertoire size'); save('fig1_counts')
R={r[1]:r for r in W if r[0]=='id50_cov70'}
fig,a=plt.subplots(1,3,figsize=(13,7),sharey=True)
for ax,i,t in zip(a,(6,8,9),('% genes with a paralog','% genes in largest group','Effective number of groups')):
    ax.barh(y,[R[s][i] for s in SP],color=[col[s] for s in SP]); ax.set_title(t,fontsize=10)
axis(a[0]); fig.suptitle('Within-genome PIR groups (identity >= 50%, coverage >= 70%)'); save('fig2_within_groups')
fig,ax=plt.subplots(figsize=(8,7)); left=np.zeros(len(SP))
for i,l,c in [(3,'same genome','#D55E00'),(4,'other species','#0072B2'),(5,'tie','#999999'),(6,'no hit','#DDDDDD')]:
    v=np.array([r[i] for r in near]); ax.barh(y,v,left=left,color=c,label=l); left+=v
axis(ax); ax.set_xlabel('% of PIR genes'); ax.set_title('Where is the closest PIR relative?'); ax.legend(loc='upper center',bbox_to_anchor=(.5,-.08),ncol=4,fontsize=8); save('fig3_nearest_relative')
fig,ax=plt.subplots(figsize=(10,9)); im=ax.imshow(M,cmap='viridis',vmin=0,vmax=100)
ax.set_xticks(y,SP,rotation=90,fontsize=7); ax.set_yticks(y,SP,fontsize=7)
fig.colorbar(im,label='% of row-species PIRs with a homolog in column species'); ax.set_title('PIR sharing (identity >= 50%, coverage >= 70%)'); save('fig4_sharing')

for f in ('1_counts','2_within_species_groups','4_nearest_by_species'):
    print('=====',f); print(open(O+f+'.tsv').read())
print('===== fragile / inui')
for l in open(O+'3_nearest_relative.tsv'):
    p=l.rstrip('\n').split('\t')
    if p[1] in('Pfragile','Pinui'): g=p[0]; print(p, G[g]['length'],G[g]['evidence'],G[g]['orthogroup'])
