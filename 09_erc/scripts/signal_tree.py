"""signal_tree.py STOP|CONT : pausa/reanuda SOLO la pipeline v2 (lanzadores y todos sus descendientes)"""
import subprocess, re, os, signal, sys
sig=getattr(signal,'SIG'+sys.argv[1])
P=[l.split(None,2) for l in subprocess.check_output(['ps','-eo','pid=,ppid=,args=']).decode().splitlines()]
root=re.compile(r'^bash (\S*/)?v2/scripts/run_(full|union)\.sh ')
S={int(p) for p,_,a in (x for x in P if len(x)==3) if root.match(a)}
while True:
    new={int(x[0]) for x in P if int(x[1]) in S}-S
    if not new: break
    S|=new
for p in S:
    try: os.kill(p,sig)
    except ProcessLookupError: pass
print(sys.argv[1],'enviado a',len(S),'procesos')
