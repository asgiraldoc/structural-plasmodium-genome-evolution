#!/usr/bin/env python3
import os, sys
D='/path/to/home/PfragilePinui/chromsyn_project'
F=D+'/fofn_short'; B=F+'/orig_backup'
ORDER=['Pv_P01','Pv_PAM','Pv_W1','Pv_MHC087','Pv_SY43','Pv_SY56','Pinui','Pcyn_Berok','Pcyn_M',
       'Pkn_A1H1','Pkn_H','Pkn_Pk1A','Pcoatneyi','Pfragile','Pgonderi']
EXTRA={ # entradas que faltaban en los fofn originales
 'sequences':{'Pcyn_Berok':'/path/to/home/PcyGenomes2025/genomes/telociraptor_results/PcyBerok.telomeres.tdt'},
 'gaps':{'Pcyn_Berok':'/path/to/home/PcyGenomes2025/genomes/telociraptor_results/PcyBerok.gaps.tdt'},
 'busco':{'Pcyn_Berok':'/path/to/home/PcyGenomes2025/genomes/busco_runs/PcyBerok.busco5.tsv'},
 'features':{'Pcyn_Berok':D+'/features/PcynomolgiBerok.tsv','Pgonderi':D+'/features/Pgonderi.tsv','Pfragile':D+'/features/Pfragile.tsv','Pinui':D+'/features/Pinui.tsv'},
 'tidk':{'Pcyn_Berok':'/path/to/home/PcyGenomes2025/genomes/tidk_results/PcyBerok.tidk.csv','Pgonderi':'../../chromsyn_project/tidk_results/Pgonderi_v2_Genome.tidk.csv','Pfragile':'../../chromsyn_project/tidk_results/Pfragile.tidk.csv'},
}
for fn in sorted(os.listdir(B)):
    if not fn.endswith('.fofn'): continue
    kind=fn.split('.')[0].split('_')[0]          # busco / features / gaps / sequences / tidk
    pkm=fn.endswith('_Pkm.fofn')
    m={}
    for l in open(B+'/'+fn):
        if l.strip(): k,v=l.split(None,1); m[k]=v.strip()
    m.update({k:v for k,v in EXTRA.get(kind,{}).items() if os.path.exists(v if v.startswith('/') else os.path.normpath(F+'/'+v)) or k in m and False})
    out=[(k,m[k]) for k in ORDER if k in m and (pkm or k!='Pkn_Pk1A')]
    open(F+'/'+fn,'w').write('\n'.join('%s %s'%x for x in out)+'\n')
    print(fn,len(out),[k for k in ORDER if k not in m and (pkm or k!='Pkn_Pk1A')])
