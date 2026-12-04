#!/usr/bin/env python3
import sys,glob,os,re
d,outname=sys.argv[1],sys.argv[2]; n=0; nb=0
with open(os.path.join(d,outname),'w') as o:
    for f in sorted(glob.glob(os.path.join(d,'*.collinearity'))):
        pair=os.path.basename(f)[:-len('.collinearity')]; score=None; bid=None
        for l in open(f):
            if l.startswith('## Alignment'):
                m=re.match(r'## Alignment (\d+): score=([\d.]+)',l); bid='%sb%s'%(pair,m.group(1)); score=m.group(2); nb+=1
            elif l[0]!='#' and bid:
                p=l.rstrip('\n').split('\t')
                if len(p)>=3: o.write('%s\t%s\t%s\t%s\n'%(bid,score,p[1].strip(),p[2].strip())); n+=1
print('bloques=%d  pares de genes (aristas)=%d'%(nb,n))
