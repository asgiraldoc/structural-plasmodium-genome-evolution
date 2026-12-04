#!/usr/bin/env python3
"""Enriquecimiento y comparacion entre especies de los modos de duplicacion (A: SEA/Pgonderi; B: 31/Prelictum)."""
import os,re,csv,collections,itertools
import numpy as np, pandas as pd
from scipy.stats import hypergeom, chi2, chi2_contingency
from statsmodels.stats.multitest import multipletests
os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
R='/path/to/home/PfragilePinui'; os.makedirs('results',exist_ok=True)
MODES={'tandem':'TD','proximal':'PD','transposed':'TRD','dispersed':'DSD'}
SEA="Pfragile PcoatH PknowlesiA1H1 PknowlesiH PknowlesiMalayanPk1A PcynM PcyBerok Pinui PvSY43 PvSY56 PvMHC087 PvivaxPAM PvivaxPw1 PvivaxP01".split()
ALL=sorted(f[:-4] for f in os.listdir('../prep') if f.endswith('.pep') and f[:-4] not in('Hmajoris','PrelictumSGS1like'))
SETS={'A':SEA,'B':ALL}
REPS="Pfragile PcoatH PknowlesiH PcynM Pinui PvSY56 PvivaxP01 Pgonderi PmalariaeUG01 PbrasilianumBolivianI Poc221 Pow222 Pfalciparum3D7 PpraefalciparumG01 PreichenowiCDC PgaboniSY75 PblacklockiG01 PbillcollinsiG01 PadleriG01 PbergheiANKA Pchabaudichabaudi Pyoeliiyoelii17X PvinckeivinckeiCY".split()
def clade(s):
    if s in SEA: return 'SEA'
    if s in('PbergheiANKA','Pchabaudichabaudi','Pyoeliiyoelii17X','PvinckeivinckeiCY'): return 'Roedor'
    if s in('Pfalciparum3D7','Pfalciparum7G8','PpraefalciparumG01','PreichenowiCDC','PgaboniSY75','PblacklockiG01','PbillcollinsiG01','PadleriG01'): return 'Laverania'
    return 'Otros'
name,ns,par,alt={}, {}, collections.defaultdict(set), {}
for block in open('go-basic.obo').read().split('\n\n'):
    if not block.startswith('[Term]'): continue
    t=None
    for l in block.split('\n'):
        if l.startswith('id: '): t=l[4:]
        elif l.startswith('name: '): name[t]=l[6:]
        elif l.startswith('namespace: '): ns[t]=l[11:]
        elif l.startswith('alt_id: '): alt[l[8:]]=t
        elif l.startswith('is_a: '): par[t].add(l.split()[1])
        elif l.startswith('relationship: part_of '): par[t].add(l.split()[2])
cache={}
def anc(t):
    if t not in cache: cache[t]={t}.union(*[anc(p) for p in par[t]]) if par[t] else {t}
    return cache[t]
for l in open('../ipr/term_descriptions.tsv'):
    k,v=l.rstrip('\n').split('\t',1); name[k]=v
VAR=re.compile(r'\b(pir|vir|kir|cir|bir|yir)\b|plasmodium variant antigen|variant surface|sicavar|schizont.infected cell agglutination|pfemp1|duffy.binding|duffy-antigen|\bDBL|rifin|stevor|surfin|phist|ring.infected|tryptophan.threonine|tryptophan-rich|maurer|variable surface|var gene|cytoadherence|pv-fam|2TM|RESA N-terminal|Fam-L, Fam-M',re.I)
ann={}; famhits=collections.Counter()
for r in csv.DictReader(open('../ipr/gene_annotation.tsv'),delimiter='\t'):
    go={a for g in r['GO'].split(';') if g for a in anc(alt.get(g,g)) if a in ns}
    dom=[x for x in (r['InterPro']+';'+r['Pfam']).split(';') if x]
    hit=[d for d in dom if VAR.search(name.get(d,'')) and not re.search('CBF1|BIR repeat',name.get(d,''))]
    famhits.update(hit)
    ann[r['protein']]={'GO':go,'Pfam':{x for x in r['Pfam'].split(';') if x},'var':bool(hit)}
pd.DataFrame([(d,name.get(d),n) for d,n in famhits.most_common()],columns=['dominio','descripcion','genes']).to_csv('results/familias_variantes_marcadas.tsv',sep='\t',index=False)
genes={s:[l.split('\t')[1] for l in open(f'../prep/{s}.gff')] for s in ALL}
def load(st,s,d):
    m={}
    for k,v in MODES.items():
        for l in open(f'{st}/{s}/d{d}/out/{s}.{k}.genes-unique'):
            g=l.split('\t')[0].strip()
            if g and g!='Duplicate': m[g]=v
    return m
mode={(st,s,d):load(st,s,d) for st,sp in SETS.items() for s in sp for d in (5,10,15,20)}
og={}
r=csv.reader(open(R+'/OrthoFinderResults/Results_Oct09/Orthogroups/Orthogroups.tsv'),delimiter='\t'); next(r)
for row in r:
    for c in row[1:]:
        for x in c.split(','):
            if x.strip(): og[x.strip()]=row[0]
with open('results/tabla_maestra_genes.tsv','w') as o:
    o.write('set\tespecie\tgen\tmodo\tortogrupo\tfamilia_variante\tGO\tPfam\n')
    for st,sp in SETS.items():
        for s in sp:
            for g in genes[s]:
                a=ann[g]; o.write('\t'.join([st,s,g,mode[st,s,10].get(g,'sin_dup'),og.get(g,'-'),str(int(a['var'])),';'.join(sorted(a['GO'])),';'.join(sorted(a['Pfam']))])+'\n')
rows=[]; summ=[]
for st,sp in SETS.items():
    tab=np.array([[sum(v==m for v in mode[st,s,10].values()) for m in MODES.values()]+[len(genes[s])-len(mode[st,s,10])] for s in sp])
    X,p,df,E=chi2_contingency(tab); V=np.sqrt(X/(tab.sum()*(min(tab.shape)-1)))
    summ.append((st,X,df,p,V))
    n=tab.sum(1,keepdims=True); c=tab.sum(0,keepdims=True)
    res=(tab-E)/np.sqrt(E*(1-n/tab.sum())*(1-c/tab.sum()))
    q=multipletests(2*(1-__import__('scipy').stats.norm.cdf(abs(res))).ravel(),method='fdr_bh')[1].reshape(res.shape)
    for i,s in enumerate(sp):
        for j,m in enumerate(list(MODES.values())+['sin_dup']):
            rows.append((st,s,clade(s),m,tab[i,j],tab[i].sum(),tab[i,j]/tab[i].sum(),res[i,j],q[i,j]))
pd.DataFrame(rows,columns='set especie clado modo genes total proporcion residuo_std q'.split()).to_csv('results/proporciones_modos.tsv',sep='\t',index=False)
pd.DataFrame(summ,columns='set chi2 gl p cramerV'.split()).to_csv('results/proporciones_chi2_global.tsv',sep='\t',index=False)
def enrich(st,s,d,filt):
    uni=[g for g in genes[s] if not(filt=='sin_variantes' and ann[g]['var'])]
    out=[]
    for ont in('GO','Pfam'):
        U=[g for g in uni if ann[g][ont]]; N=len(U)
        T=collections.defaultdict(list)
        for g in U:
            for t in ann[g][ont]: T[t].append(g)
        T={t:v for t,v in T.items() if 5<=len(v)<=0.2*N}
        for m in MODES.values():
            S={g for g in U if mode[st,s,d].get(g)==m}; n=len(S)
            K=np.array([len(v) for v in T.values()]); k=np.array([sum(g in S for g in v) for v in T.values()])
            p=hypergeom.sf(k-1,N,K,n); q=multipletests(p,method='fdr_bh')[1]
            OR=((k+.5)*(N-K-n+k+.5))/((K-k+.5)*(n-k+.5))
            for t,a,b,o_,p_,q_ in zip(T,k,K,OR,p,q):
                out.append((s,m,ont,t,int(a),int(b),n,N,o_,p_,q_))
    return pd.DataFrame(out,columns='especie modo ontologia termino k K n N OR p q'.split())
E={}
for st,sp in SETS.items():
    for filt in('todos','sin_variantes'):
        e=pd.concat([enrich(st,s,10,filt) for s in sp],ignore_index=True)
        e['nombre']=e.termino.map(name); e['aspecto']=e.termino.map(ns).fillna('dominio')
        E[st,filt]=e
        e[e.q<0.05].to_csv(f'results/{st}_{filt}_enriquecidos.tsv',sep='\t',index=False)
        e.to_csv(f'results/{st}_{filt}_enriquecimiento_completo.tsv.gz',sep='\t',index=False)
for (st,filt),e in E.items():
    reps=[s for s in SETS[st] if s in REPS]; out=[]
    x=e[e.especie.isin(reps)]
    for (m,ont,t),g in x.groupby(['modo','ontologia','termino']):
        sig=g[(g.q<0.05)]
        if sig.empty or len(g)<max(3,len(reps)//2): continue
        a=g.k.values+.5; b=g.K.values-g.k.values+.5; c=g.n.values-g.k.values+.5; d=g.N.values-g.K.values-g.n.values+g.k.values+.5
        y=np.log(a*d/(b*c)); w=1/(1/a+1/b+1/c+1/d)
        Q=(w*(y-(w*y).sum()/w.sum())**2).sum(); df=len(g)-1
        out.append((m,ont,t,name.get(t),len(g),len(sig),np.exp((w*y).sum()/w.sum()),np.exp(y.min()),np.exp(y.max()),Q,df,max(0,(Q-df)/Q) if Q>0 else 0,chi2.sf(Q,df),','.join(sorted(sig.especie))))
    h=pd.DataFrame(out,columns='modo ontologia termino nombre especies_evaluadas especies_enriquecidas OR_combinado OR_min OR_max Q gl I2 p_het especies'.split())
    h['q_het']=h.groupby(['modo','ontologia']).p_het.transform(lambda p:multipletests(p,method='fdr_bh')[1])
    frac=h.especies_enriquecidas/h.especies_evaluadas
    h['categoria']=np.where(h.q_het<0.05,'difiere_entre_especies',np.where(frac>=0.7,'conservado','sin_evidencia_de_diferencia'))
    h.sort_values(['modo','ontologia','q_het']).to_csv(f'results/{st}_{filt}_heterogeneidad.tsv',sep='\t',index=False)
rng=np.random.default_rng(1); perm=[]
def permanova(D,lab,nperm=9999):
    lab=np.array(lab); n=len(lab); D2=D**2
    def F(l):
        sst=D2.sum()/(2*n); ssw=sum(D2[np.ix_(l==g,l==g)].sum()/(2*(l==g).sum()) for g in set(l))
        a=len(set(l)); return ((sst-ssw)/(a-1))/(ssw/(n-a)), (sst-ssw)/sst
    f,r2=F(lab); c=sum(F(rng.permutation(lab))[0]>=f for _ in range(nperm))
    return f,r2,(c+1)/(nperm+1)
for (st,filt),e in E.items():
    for m in MODES.values():
        x=e[e.modo==m]; keep=set(x[x.q<0.05].termino)
        M=x[x.termino.isin(keep)].assign(l=lambda d:np.log2(d.OR)).pivot_table(index='especie',columns='termino',values='l').fillna(0)
        M.to_csv(f'results/{st}_{filt}_{m}_matriz_log2OR.tsv',sep='\t')
        if st=='B' and M.shape[1]>2:
            M2=M.loc[[s for s in M.index if s in REPS]]
            D=np.sqrt(((M2.values[:,None,:]-M2.values[None,:,:])**2).sum(-1))
            f,r2,p=permanova(D,[clade(s) for s in M2.index]); perm.append((filt,m,len(M2),M2.shape[1],f,r2,p))
pd.DataFrame(perm,columns='filtro modo especies terminos pseudoF R2 p'.split()).to_csv('results/B_permanova_clado.tsv',sep='\t',index=False)
J=lambda a,b: len(a&b)/len(a|b) if a|b else np.nan
rows=[(s,m,J(*[{g for g,v in mode[st,s,10].items() if v==m} for st in 'AB']),J(*[set(E[st,'todos'].query('especie==@s and modo==@m and q<0.05').termino) for st in 'AB'])) for s in SEA for m in MODES.values()]
pd.DataFrame(rows,columns='especie modo jaccard_genes jaccard_terminos'.split()).to_csv('results/A_vs_B.tsv',sep='\t',index=False)
rows=[]
for st,sp in SETS.items():
    base={(r.especie,r.modo,r.termino) for r in E[st,'todos'].query('q<0.05').itertuples()}
    for d in(5,15,20):
        e=pd.concat([enrich(st,s,d,'todos') for s in sp])
        alt_={(r.especie,r.modo,r.termino) for r in e.query('q<0.05').itertuples()}
        for m in MODES.values():
            rows.append((st,d,m,J({x for x in base if x[1]==m},{x for x in alt_ if x[1]==m}),J({(s,g) for s in sp for g,v in mode[st,s,10].items() if v==m},{(s,g) for s in sp for g,v in mode[st,s,d].items() if v==m})))
pd.DataFrame(rows,columns='set d modo jaccard_terminos_vs_d10 jaccard_genes_vs_d10'.split()).to_csv('results/sensibilidad_d.tsv',sep='\t',index=False)
rows=[]
for st,sp in SETS.items():
    reps=[s for s in sp if s in REPS]
    for m in MODES.values():
        P=collections.defaultdict(set)
        for s in reps:
            for g,v in mode[st,s,10].items():
                if v==m and g in og: P[og[g]].add(s)
        pd.DataFrame([[o]+[int(s in v) for s in reps] for o,v in sorted(P.items())],columns=['ortogrupo']+reps).to_csv(f'results/{st}_{m}_presencia_OG.tsv',sep='\t',index=False)
        n=[len(v) for v in P.values()]
        rows.append((st,m,len(reps),len(n),sum(i==1 for i in n),sum(1<i<0.8*len(reps) for i in n),sum(i>=0.8*len(reps) for i in n)))
pd.DataFrame(rows,columns='set modo especies OG_total OG_en_1 OG_intermedios OG_en_80pct'.split()).to_csv('results/ortogrupos_resumen.tsv',sep='\t',index=False)
txt=open(R+'/OrthoFinderResults/Results_Oct09/Species_Tree/SpeciesTree_rooted.txt').read().strip().rstrip(';').replace('PcynBerok','PcyBerok')
tok=re.findall(r'[(),]|:[^(),]+|[^(),:]+',txt); paths={}; stack=[[]]; last=None; nid=0
for i,t in enumerate(tok):
    if t=='(': stack.append([])
    elif t==')': last=stack.pop(); stack[-1]+=last
    elif t==',': pass
    elif t[0]==':':
        nid+=1; L=float(t[1:])
        for leaf in last: paths.setdefault(leaf,{})[nid]=L
    elif i and tok[i-1]==')': pass
    else: stack[-1].append(t); last=[t]
def vcv(sp): return np.array([[sum(L for k,L in paths[a].items() if k in paths[b]) for b in sp] for a in sp])
def K(y,C):
    Ci=np.linalg.inv(C); o=np.ones(len(y)); a=(o@Ci@y)/(o@Ci@o); r=y-a
    return ((r@r)/(r@Ci@r))/((np.trace(C)-len(y)/(o@Ci@o))/(len(y)-1))
def ll(y,C,lam):
    V=C*lam; np.fill_diagonal(V,np.diag(C)); Vi=np.linalg.inv(V); n=len(y); o=np.ones(n)
    a=(o@Vi@y)/(o@Vi@o); r=y-a; s2=(r@Vi@r)/n
    return -0.5*(n*np.log(2*np.pi*s2)+np.linalg.slogdet(V)[1]+n)
prop=pd.read_csv('results/proporciones_modos.tsv',sep='\t'); rows=[]
for st,sp in SETS.items():
    reps=[s for s in sp if s in REPS]; C=vcv(reps)
    for m in MODES.values():
        y=prop[(prop.set==st)&(prop.modo==m)].set_index('especie').loc[reps].proporcion.values
        k=K(y,C); p=(sum(K(rng.permutation(y),C)>=k for _ in range(9999))+1)/1e4
        g=np.linspace(0,1,1001); L=[ll(y,C,l) for l in g]; i=int(np.argmax(L))
        rows.append((st,m,len(reps),k,p,g[i],chi2.sf(max(0,2*(L[i]-L[0])),1)))
pd.DataFrame(rows,columns='set modo especies K p_K lambda p_lambda'.split()).to_csv('results/senal_filogenetica.tsv',sep='\t',index=False)
print('LISTO')
