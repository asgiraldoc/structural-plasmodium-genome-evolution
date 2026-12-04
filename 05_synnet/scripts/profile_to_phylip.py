#!/usr/bin/env python3
"""infomap clusters -> matriz cluster x especie -> alineamiento binario (presencia/ausencia) PHYLIP para IQ-TREE.
uso: profile_to_phylip.py clusters.tsv species_map.tsv prefijo_salida [min_especies]
Se conservan clusters presentes en >= min_especies y NO presentes en todas (columnas constantes no aportan; ademas
se usa correccion ASC en IQ-TREE)."""
import sys,collections
cl,smap,out=sys.argv[1:4]; minsp=int(sys.argv[4]) if len(sys.argv)>4 else 2
name={}; order=[]
for l in open(smap):
    c,uid,n,*_=l.rstrip('\n').split('\t'); name[c]=n; order.append(c)
cnt=collections.defaultdict(collections.Counter)
with open(cl) as f:
    next(f)
    for l in f:
        g,m=l.split(); cnt[m][g.split('_',1)[0]]+=1
tot=len(cnt); keep=[m for m,c in cnt.items() if minsp<=len(c)<len(order)]
print('clusters totales=%d | en >=%d especies y no en todas=%d | en todas=%d | en 1 sola especie=%d'%(
    tot,minsp,len(keep),sum(1 for c in cnt.values() if len(c)==len(order)),sum(1 for c in cnt.values() if len(c)==1)))
with open(out+'.cluster_species_counts.tsv','w') as o:
    o.write('cluster\t'+'\t'.join(order)+'\n')
    for m in sorted(cnt,key=int): o.write(m+'\t'+'\t'.join(str(cnt[m].get(c,0)) for c in order)+'\n')
with open(out+'.phy','w') as o:
    o.write('%d %d\n'%(len(order),len(keep)))
    for c in order: o.write('%-24s %s\n'%(name[c],''.join('1' if cnt[m].get(c,0)>0 else '0' for m in keep)))
print('escrito',out+'.phy')
