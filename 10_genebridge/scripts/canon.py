import sys,re
src,dst=sys.argv[1:3]
seqs={};order=[]
name=None
for l in open(src):
    l=l.rstrip()
    if l.startswith('>'):
        name=l[1:].split()[0]; seqs[name]=[]; order.append(name)
    else: seqs[name].append(l)
best={}
for n in order:
    s=''.join(seqs[n]).rstrip('*').replace('*','X')
    g=re.sub(r'\.\d+$','',n)
    if g not in best or len(s)>len(best[g][1]): best[g]=(n,s)
with open(dst,'w') as o:
    for g,(n,s) in best.items():
        o.write('>%s\n'%n)
        for i in range(0,len(s),60): o.write(s[i:i+60]+'\n')
print(len(best),'canonical')
