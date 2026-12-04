#!/usr/bin/env python3
"""Lee un newick con nodos internos etiquetados (N#) y escribe:
   pairs.txt (hijo<TAB>padre) y clades.env (nodo MRCA de Laverania, Rodent, Vivax/Knowlesi)."""
import re, sys
nwk = open(sys.argv[1]).read().strip().rstrip(';')
out = sys.argv[2]
pos = 0; parent = {}; children = {}
def parse():
    global pos
    kids = []
    if nwk[pos] == '(':
        pos += 1
        while True:
            kids.append(parse())
            if nwk[pos] == ',': pos += 1; continue
            if nwk[pos] == ')': pos += 1; break
    m = re.compile(r'[^:,();]*').match(nwk, pos); name = m.group(0); pos = m.end()
    if pos < len(nwk) and nwk[pos] == ':':
        m = re.compile(r':[0-9.eE+-]+').match(nwk, pos); pos = m.end()
    children[name] = kids
    for k in kids: parent[k] = name
    return name
root = parse()
with open(out + '/pairs.txt', 'w') as f:
    for c, p in parent.items(): f.write('%s\t%s\n' % (c, p))
def anc(x):
    l = [x]
    while l[-1] in parent: l.append(parent[l[-1]])
    return l
def mrca(a, b):
    sa = anc(a); 
    for x in anc(b):
        if x in sa: return x
with open(out + '/clades.env', 'w') as f:
    f.write('NODE_LAV=%s\n' % mrca('PgaboniSY75', 'Pfalciparum3D7'))
    f.write('NODE_ROD=%s\n' % mrca('PbergheiANKA', 'PvinckeivinckeiCY'))
    f.write('NODE_VIV=%s\n' % mrca('Pgonderi', 'PknowlesiH'))
    f.write('NODE_ROOT=%s\n' % root)
