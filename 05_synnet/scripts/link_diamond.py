#!/usr/bin/env python3
import os,sys
A,B,smap=sys.argv[1:4]; os.makedirs(B+'/diamondDB',exist_ok=True)
for f in os.listdir(A+'/diamondDB'):
    if not os.path.exists(B+'/diamondDB/'+f): os.link(A+'/diamondDB/'+f,B+'/diamondDB/'+f)
sp=[l.split('\t')[0] for l in open(smap)]
for i in sp:
    for j in sp:
        for e in ('','.done'):
            s='%s/%s_%s%s'%(A,i,j,e); d='%s/%s_%s%s'%(B,i,j,e)
            if os.path.exists(s) and not os.path.exists(d): os.link(s,d)
