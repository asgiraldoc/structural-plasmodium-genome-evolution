"""Anotacion y enriquecimiento de clusters SEA (>=3 familias) de las redes estrictas, y comparacion entre especies"""
import glob, os, itertools, collections, csv
import numpy as np, pandas as pd
from scipy.stats import hypergeom
from config import *
D='/path/to/home/PfragilePinui/DupGen'; OUT=f'{ERC}/v2/function_sea'; csv.field_size_limit(10**9)
par=collections.defaultdict(set); name={}; alt={}; obsolete=set(); cur=None; term=False
for l in open(f'{D}/analysis/go-basic.obo'):
    l=l.strip()
    if l.startswith('['): term=l=='[Term]'; cur=None
    elif not term: continue
    elif l.startswith('id: '): cur=l[4:]
    elif l.startswith('name: '): name[cur]=l[6:]
    elif l.startswith('alt_id: '): alt[l[8:]]=cur
    elif l.startswith('is_a: '): par[cur].add(l.split()[1])
    elif l.startswith('relationship: part_of '): par[cur].add(l.split()[2])
    elif l=='is_obsolete: true': obsolete.add(cur)
for l in open(f'{D}/ipr/term_descriptions.tsv'):
    k,v=l.rstrip('\n').split('\t',1); name[k]=v
memo={}
def anc(t):
    if t not in memo:
        memo[t]={t}
        for p in par.get(t,()): memo[t]|=anc(p)
    return memo[t]
ROOTS={'GO:0008150','GO:0003674','GO:0005575'}
ann={}
for r in csv.DictReader(open(f'{D}/ipr/gene_annotation.tsv'),delimiter='\t'):
    go=set()
    for g in filter(None,r['GO'].split(';')):
        g=alt.get(g,g)
        if g not in obsolete: go|=anc(g)
    ann[r['protein']]={'GO':go-ROOTS,'InterPro':set(filter(None,r['InterPro'].split(';'))),'Pfam':set(filter(None,r['Pfam'].split(';')))}
def terms(genes,db): return set().union(*[ann.get(g,{}).get(db,set()) for g in genes]) if genes else set()
def split(s): return [x.strip() for x in str(s).split(',') if x.strip() and x!='nan']
DBS=('GO','InterPro','Pfam')
def bh(p):
    p=np.asarray(p); o=np.argsort(p); q=p[o]*len(p)/np.arange(1,len(p)+1); q=np.minimum.accumulate(q[::-1])[::-1]; r=np.empty_like(q); r[o]=np.minimum(q,1); return r
genes_rows=[]; enr=[]; clusters={}
for j,(c,sp,_) in jobs().items():
    if c!='sea': continue
    cat=j.split('_')[-2]
    s=glob.glob(f'{ERC}/v2/strict_sea/{j}/OUT_{j}/Network_analyses/Network_stats*.csv')
    if not s: continue
    st=pd.read_csv(s[0]); fam=pd.read_csv(f'{ERC}/v2/jobs/{j}/OUT_{j}/Filtered_genefam_dataset.csv',dtype=str)
    bg={h.split('.')[1]:split(g) for h,g in zip(fam.HOG,fam[sp])}
    bgt={db:{h:terms(g,db) for h,g in bg.items()} for db in DBS}
    for num,z in st.groupby('Community_num'):
        hogs=sorted(set(z.HOG_ID))
        if len(hogs)<3: continue
        cid=f'{sp}|{cat}|C{num}'; sig=[]
        for h in hogs:
            g=bg.get(h,[])
            genes_rows.append(dict(cluster=cid,especie=sp,categoria=cat,HOG=h,genes=';'.join(g),
              **{db:';'.join(sorted(terms(g,db))) if db!='GO' else ';'.join(sorted(terms(g,db))) for db in DBS},
              nombres_InterPro=';'.join(name.get(t,t) for t in sorted(terms(g,'InterPro')))))
        for db in DBS:
            T=bgt[db]; U=[h for h in T if T[h]]; N=len(U); inside=[h for h in hogs if T.get(h)]; n=len(inside)
            if n<2: continue
            K=collections.Counter(t for h in U for t in T[h]); k=collections.Counter(t for h in inside for t in T[h])
            test=[t for t in k if k[t]>=2]
            if not test: continue
            p=[hypergeom.sf(k[t]-1,N,K[t],n) for t in test]
            for t,pv,q in zip(test,p,bh(p)):
                if q<=0.05:
                    enr.append(dict(cluster=cid,especie=sp,categoria=cat,base=db,termino=t,nombre=name.get(t,t),en_cluster=k[t],anotadas_cluster=n,en_fondo=K[t],fondo=N,fold=(k[t]/n)/(K[t]/N),p=pv,FDR=q)); sig.append((db,t))
        clusters[cid]=dict(especie=sp,categoria=cat,hogs=set(hogs),sig=set(sig),anot=sum(bool(bgt['InterPro'].get(h) or bgt['GO'].get(h)) for h in hogs))
G=pd.DataFrame(genes_rows); E=pd.DataFrame(enr).sort_values(['cluster','base','FDR'])
G.to_csv(f'{OUT}/clusters_genes.tsv',sep='\t',index=False); E.to_csv(f'{OUT}/clusters_enriquecimiento.tsv',sep='\t',index=False)
def top(ts,n=4):
    ts=sorted(ts,key=lambda x:x[1]); return '; '.join(name.get(t,t) for t,_ in ts[:n])
rows=[]
for cid,v in clusters.items():
    e=E[E.cluster==cid].sort_values('FDR')
    rows.append(dict(cluster=cid,especie=v['especie'],categoria=v['categoria'],familias=len(v['hogs']),familias_anotadas=v['anot'],terminos_significativos=len(e),
        top_GO='; '.join(e[e.base=='GO'].nombre.head(4)),top_InterPro='; '.join(e[e.base=='InterPro'].nombre.head(4))))
S=pd.DataFrame(rows); S.to_csv(f'{OUT}/clusters_resumen.tsv',sep='\t',index=False)
J=lambda a,b: len(a&b)/len(a|b) if a|b else 0
parent={c:c for c in clusters}
def find(x):
    while parent[x]!=x: parent[x]=parent[parent[x]]; x=parent[x]
    return x
for a,b in itertools.combinations(clusters,2):
    A,B=clusters[a],clusters[b]
    if A['categoria']==B['categoria'] and A['especie']!=B['especie'] and J(A['hogs'],B['hogs'])>=0.3: parent[find(a)]=find(b)
groups=collections.defaultdict(list)
for c in clusters: groups[find(c)].append(c)
gr=[]
for i,m in enumerate(sorted(groups.values(),key=lambda m:(-len({clusters[c]['especie'] for c in m}),-len(m))),1):
    sps={clusters[c]['especie'] for c in m}
    cnt=collections.Counter(); 
    for sp in sps:
        for t in set().union(*[clusters[c]['sig'] for c in m if clusters[c]['especie']==sp]): cnt[t]+=1
    half=[(t,k) for t,k in cnt.items() if k>=max(2,len(sps)/2)]
    q={t:E[(E.cluster.isin(m))&(E.base==t[0])&(E.termino==t[1])].FDR.median() for t,_ in half}
    half.sort(key=lambda x:(-x[1],q[x[0]]))
    pj=[J(clusters[a]['hogs'],clusters[b]['hogs']) for a,b in itertools.combinations(m,2) if clusters[a]['especie']!=clusters[b]['especie']]
    gr.append(dict(grupo=i,categoria=clusters[m[0]]['categoria'],n_especies=len(sps),n_clusters=len(m),familias_mediana=int(np.median([len(clusters[c]['hogs']) for c in m])),
        jaccard_familias_mediana=round(float(np.median(pj)),2) if pj else np.nan,
        especies_con_algun_termino=sum(any(clusters[c]['sig'] for c in m if clusters[c]['especie']==s) for s in sps),
        n_terminos_en_mitad_o_mas=len(half),funciones_compartidas='; '.join(f'{name.get(t[1],t[1])} [{t[0]} {k}/{len(sps)}]' for t,k in half[:8]),clusters=';'.join(sorted(m))))
R=pd.DataFrame(gr); R.to_csv(f'{OUT}/grupos_entre_especies.tsv',sep='\t',index=False)
n0=pd.read_csv(f"{OF['sea']}/Phylogenetic_Hierarchical_Orthogroups/N0.tsv",sep='\t',dtype=str)
n0.index=n0.HOG.str.split('.').str[1]
SP=list(n0.columns[3:])
inclu=G.groupby('HOG').especie.nunique()
orows=[]
for h in inclu.index:
    r=n0.loc[h]; per={s:split(r[s]) for s in SP if split(r[s])}
    rec=dict(HOG=h,especies_con_ortologo=len(per),especies_donde_esta_en_cluster=int(inclu[h]))
    for db in DBS:
        t={s:frozenset(terms(g,db)) for s,g in per.items()}; a=[v for v in t.values() if v]
        rec[f'{db}_anotadas']=len(a)
        rec[f'{db}_jaccard_medio']=round(float(np.mean([J(x,y) for x,y in itertools.combinations(a,2)])),3) if len(a)>1 else np.nan
        core=set.intersection(*map(set,a)) if a else set()
        rec[f'{db}_comun_a_todas']=';'.join(sorted(core))
        rec[f'{db}_variable']=';'.join(sorted((set().union(*a) if a else set())-core))
        rec[f'{db}_sin_anotacion_en']=';'.join(s for s,v in t.items() if not v) if a else ''
    rec['nombres_InterPro_comunes']=';'.join(name.get(x,x) for x in filter(None,rec['InterPro_comun_a_todas'].split(';')))
    ji=rec['InterPro_jaccard_medio']
    rec['estado']=('sin_anotacion' if rec['InterPro_anotadas']==0 else 'una_sola_anotada' if rec['InterPro_anotadas']==1 else
        'identica' if ji==1 and rec['InterPro_anotadas']==len(per) else 'identica_pero_faltan_especies' if ji==1 else 'similar(J>=0.8)' if ji>=0.8 else 'distinta')
    orows.append(rec)
O=pd.DataFrame(orows); O.to_csv(f'{OUT}/ortologos_funcion.tsv',sep='\t',index=False)
print('clusters >=3:',len(S),' con >=1 termino significativo:',(S.terminos_significativos>0).sum())
print(S.groupby('categoria').agg(clusters=('cluster','size'),con_funcion=('terminos_significativos',lambda x:(x>0).sum()),familias_mediana=('familias','median')).to_string())
print('\n== grupos con >=5 especies'); 
for _,g in R[R.n_especies>=5].iterrows(): print(f"G{g.grupo} {g.categoria} esp={g.n_especies} fam~{g.familias_mediana} J={g.jaccard_familias_mediana} conTerm={g.especies_con_algun_termino} :: {g.funciones_compartidas[:330]}")
print('\ngrupos totales por categoria y n especies:'); print(R.assign(b=pd.cut(R.n_especies,[0,1,4,9,15],labels=['1','2-4','5-9','10-15'])).groupby(['categoria','b'],observed=False).size().unstack().to_string())
print('\n== ortologos (InterPro), familias en algun cluster:',len(O)); print(O.estado.value_counts().to_string())
for db in DBS: print(db,'jaccard medio mediana=',O[f'{db}_jaccard_medio'].median(),' media=',round(O[f'{db}_jaccard_medio'].mean(),3))
