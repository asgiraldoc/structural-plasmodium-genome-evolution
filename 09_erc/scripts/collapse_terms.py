import re
import pandas as pd
D='/path/to/home/PfragilePinui/ERC/v2/function_sea'
E=pd.read_csv(f'{D}/clusters_enriquecimiento.tsv',sep='\t'); d=E[(E.categoria=='dispersed')&(E.especie!='Pgonderi')].copy()
d['key']=d.cluster+'#'+d.en_cluster.astype(str)
T=d.groupby('nombre').agg(ks=('key',frozenset),cl=('cluster',frozenset)).reset_index()
par=list(range(len(T)))
def f(i):
    while par[i]!=i: par[i]=par[par[i]]; i=par[i]
    return i
for i in range(len(T)):
    for j in range(i+1,len(T)):
        a,b=T.ks[i],T.ks[j]; ca,cb=T.cl[i],T.cl[j]
        if len(a&b)/len(a|b)>=0.6: par[f(i)]=f(j)
T['g']=[f(i) for i in range(len(T))]; d['g']=d.nombre.map(dict(zip(T.nombre,T.g)))
def lab(x):
    x=x.sort_values('FDR'); y=x[x.base!='GO']; y=y if len(y) else x
    return y.groupby('nombre').size().sort_values(ascending=False).index[0] if len(y) else x.nombre.iloc[0]
L=d.groupby('g').apply(lab, include_groups=False)
RULES=[('Dynein heavy chain',r'[Dd]ynein'),('Kinesin',r'[Kk]inesin'),('Microtubule motor (GO)',r'microtubule motor|microtubule-based movement|cytoskeletal motor'),
 ('TCP-1 chaperonin',r'TCP-1|Cpn60|chaperonin'),('RESA antigen',r'RESA'),('Ubiquitin-conjugating enzyme E2',r'[Uu]biquitin-conjugating'),('MutS mismatch repair',r'MutS'),
 ('RsmB/NOP2 RNA methyltransferase',r'RsmB|C5-cytosine'),('Aminoacyl-tRNA synthetase',r'tRNA synthetase|tRNA ligase|tRNA aminoacylation'),('TWTR antigen',r'Tryptophan.?[Tt]hreonine')]
def rule(l):
    for n,rx in RULES:
        if re.search(rx,l): return n
    return l
L=L.map(rule); d['funcion']=d.g.map(L)
R=d.groupby(['funcion','especie','cluster']).agg(k=('en_cluster','max'),fdr=('FDR','min'),terminos=('nombre',lambda x:' ; '.join(sorted(set(x))))).reset_index()
R=R.sort_values('fdr').drop_duplicates(['funcion','especie'])  # mejor cluster por genoma
R.to_csv(f'{D}/figuras/datos_todas_funciones_dispersed.tsv',sep='\t',index=False)
print(T.g.nunique(),'funciones;',R.funcion.nunique())
