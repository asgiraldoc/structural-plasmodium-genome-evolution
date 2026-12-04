#!/usr/bin/env python3
"""Parsimonia de Wagner (costo = |cambio|): intervalo de conteos ancestrales optimos (MPR) por familia y nodo."""
import re,csv
t=open('04_cafe/tree_ultrametric.nwk').read().strip().rstrip(';')
tok=re.findall(r'[(),]|:[^(),]+|[^(),:]+',t); i=0
def node():
    global i
    n={'k':[],'n':''}
    if tok[i]=='(':
        i+=1
        while True:
            n['k'].append(node())
            if tok[i]==',': i+=1
            else: break
        i+=1
    else: n['n']=tok[i]; i+=1
    if i<len(tok) and tok[i][0]==':': i+=1
    return n
R=node()
def tips(n): return [n['n']] if not n['k'] else [x for c in n['k'] for x in tips(c)]
rows=list(csv.DictReader(open('02_tabla/multigene_counts.tsv'),delimiter='\t'))
def solve(c):
    M=max(c.values()); V=range(M+1)
    def msg(f):  # min_u f(u)+|u-v|
        g=f[:]
        for v in range(1,M+1): g[v]=min(g[v],g[v-1]+1)
        for v in range(M-1,-1,-1): g[v]=min(g[v],g[v+1]+1)
        return g
    def down(n):
        n['f']=[0]*(M+1) if n['k'] else [0 if v==c[n['n']] else 10**9 for v in V]
        for k in n['k']:
            down(k); k['m']=msg(k['f']); n['f']=[a+b for a,b in zip(n['f'],k['m'])]
    def up(n,total):
        best=min(total); s=[v for v in V if total[v]==best]; n['r']=(min(s),max(s))
        for k in n['k']:
            if not k['k']: k['r']=(c[k['n']],)*2; continue
            rest=msg([total[v]-k['m'][v] for v in V]); up(k,[a+b for a,b in zip(k['f'],rest)])
    down(R); up(R,R['f'])
def find(n,names):
    for k in n['k']:
        if set(names)<=set(tips(k)): return find(k,names)
    return n
N={'raiz':['PbergheiANKA','PmalariaeUG01'],'no_roedores':['Poc221','PmalariaeUG01'],'gonderi+SEA':['Pgonderi','Pfragile'],
'SEA':['Pfragile','PvivaxP01'],'anc_fragile':['Pfragile','PcoatH'],'anc_inui':['Pinui','PvivaxP01'],'cyno+inui+vivax':['PcynM','Pinui']}
with open('02_tabla/parsimonia_ancestros.tsv','w') as o:
    o.write('family\t'+'\t'.join(N)+'\tfragile\tinui\n')
    for r in rows:
        c={k:int(v) for k,v in r.items() if k!='family'}; solve(c)
        v=[('%d'%a if a==b else '%d-%d'%(a,b)) for a,b in (find(R,x)['r'] for x in N.values())]
        o.write('\t'.join([r['family']]+v+[str(c['Pfragile']),str(c['Pinui'])])+'\n')
print(open('02_tabla/parsimonia_ancestros.tsv').read())
