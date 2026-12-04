#!/usr/bin/env python3
"""nodes/edges para Gephi + resumen de grupos (OrthoFinder y componentes de similitud) por especie."""
import csv,collections,statistics as st
D='05_allvsall/'
G={r['gene']:r for r in csv.DictReader(open(D+'PIR_genes.tsv'),delimiter='\t')}
rod={'PbergheiANKA','Pyoeliiyoelii17X','Pchabaudichabaudi','PvinckeivinckeiCY'}
rel={'Pgonderi','Poc221','Pow222','PmalariaeUG01','PbrasilianumBolivianI'}
clade=lambda s:'Rodent' if s in rod else 'Related' if s in rel else 'SEA'
self_={};E={}
for l in open(D+'allvsall.tsv'):
    q,s,pid,ln,ql,sl,ev,bs,qc=l.split('\t'); pid,bs,ln,ql,sl=float(pid),float(bs),int(ln),int(ql),int(sl)
    if q==s: self_[q]=bs; continue
    k=(q,s) if q<s else (s,q)
    if k not in E or bs>E[k][0]: E[k]=(bs,pid,ln,ev,min(1,ln/min(ql,sl)),min(1,ln/max(ql,sl)))
def edge(k):
    bs,pid,ln,ev,cs,cl=E[k]
    r=min(1,bs/max(1,min(self_.get(k[0],bs),self_.get(k[1],bs))))
    return [k[0],k[1],'Undirected',round(r,4),pid,round(100-pid,2),round(1-r,4),ln,round(100*cs,1),round(100*cl,1),bs,ev,
            'same_species' if G[k[0]]['species']==G[k[1]]['species'] else 'between_species']
H=['Source','Target','Type','Weight','identity','divergence','bitscore_distance','aln_length','cov_shorter','cov_longer','bitscore','evalue','pair_type']
F={'id30_cov50':(30,.5),'id50_cov70':(50,.7),'id70_cov70':(70,.7)}
comp={}
for name,(mi,mc) in F.items():
    par={g:g for g in G}
    def f(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    n=0
    with open(D+f'edges_{name}.csv','w') as o:
        w=csv.writer(o); w.writerow(H)
        for k,v in E.items():
            if v[1]>=mi and v[5]>=mc: w.writerow(edge(k)); n+=1; par[f(k[0])]=f(k[1])
    roots=collections.Counter(f(g) for g in G); order={r:i+1 for i,(r,_) in enumerate(roots.most_common())}
    comp[name]={g:(f'C{order[f(g)]}',roots[f(g)]) for g in G}
    print(name,'aristas',n,'componentes',len(roots),'mayor',roots.most_common(1)[0][1],'singletons',sum(v==1 for v in roots.values()))
with open(D+'nodes.csv','w') as o:
    w=csv.writer(o); w.writerow(['Id','Label','species','clade','orthogroup','OG_size','evidence','length']+[x for n in F for x in (f'cluster_{n}',f'size_{n}')])
    og=collections.Counter(r['orthogroup'] for r in G.values() if r['orthogroup'])
    for g,r in G.items():
        w.writerow([g,g,r['species'],clade(r['species']),r['orthogroup'] or 'not_in_OrthoFinder',og.get(r['orthogroup'],''),r['evidence'],r['length']]+[x for n in F for x in comp[n][g]])
def summ(groups):
    v=sorted(groups.values(),reverse=True); t=sum(v)
    return [t,len(v),round(t/len(v),1),st.median(v),v[0],round(100*sum(v[:5])/t,1),round(sum((x/t)**2 for x in v)**-1,1)]
by=collections.defaultdict(list)
for g,r in G.items(): by[r['species']].append(g)
with open(D+'summary_groups_by_species.csv','w') as o:
    w=csv.writer(o); w.writerow(['grouping','species','clade','PIR_genes','n_groups','mean_genes_per_group','median','largest','pct_in_top5','effective_n_groups'])
    for name in ['OrthoFinder']+list(F):
        for s,gs in sorted(by.items(),key=lambda x:(clade(x[0]),x[0])):
            c=collections.Counter(G[g]['orthogroup'] if name=='OrthoFinder' else comp[name][g][0] for g in gs); c.pop('',None)
            if c: w.writerow([name,s,clade(s)]+summ(c))
