#!/usr/bin/env python3
import os
D='/path/to/home/PfragilePinui/chromsyn_project'; F=D+'/fofn_short'; os.makedirs(F+'/seq_clade',exist_ok=True)
CL={'Pv_P01':'P. vivax','Pv_PAM':'P. vivax','Pv_W1':'P. vivax','Pv_MHC087':'P. vivax','Pv_SY43':'P. vivax-like','Pv_SY56':'P. vivax-like',
 'Pinui':'P. inui','Pcyn_M':'P. cynomolgi','Pcyn_Berok':'P. cynomolgi','Pkn_A1H1':'P. knowlesi','Pkn_H':'P. knowlesi','Pkn_Pk1A':'P. knowlesi',
 'Pcoatneyi':'P. coatneyi','Pfragile':'P. fragile','Pgonderi':'P. gonderi'}
for fn in ['sequences_nuc.fofn','sequences_nuc_Pkm.fofn']:
    out=[]
    for l in open(F+'/'+fn):
        g,p=l.split(); p=p if p.startswith('/') else os.path.normpath(os.path.join(D+'/results',p))
        rows=[r.rstrip('\n').split('\t') for r in open(p)]; h=rows[0]
        if 'Clade' in h: ci=h.index('Clade')
        else: h.append('Clade'); ci=len(h)-1
        body=[]
        for r in rows[1:]:
            if not r or not r[0]: continue
            r=r+['']*(len(h)-len(r)); r[ci]=CL[g]; body.append(r)
        assert len(body)==14,(g,len(body))
        q=F+'/seq_clade/%s.tdt'%g
        open(q,'w').write('\n'.join('\t'.join(r) for r in [h]+body)+'\n'); out.append('%s %s'%(g,q))
    open(F+'/'+fn.replace('nuc','nuc_clade'),'w').write('\n'.join(out)+'\n'); print(fn,len(out),'genomas')
