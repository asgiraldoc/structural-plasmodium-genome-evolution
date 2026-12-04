#!/usr/bin/env python3
"""Columna colour (hex) por especie en los nodes*.csv y GEXF con colores incrustados."""
import csv,glob
from xml.sax.saxutils import quoteattr as q
C={# roedores: verdes
'PbergheiANKA':'#006D2C','Pyoeliiyoelii17X':'#31A354','Pchabaudichabaudi':'#74C476','PvinckeivinckeiCY':'#BAE4B3',
'Pgonderi':'#8C510A','Poc221':'#6A3D9A','Pow222':'#B294C7','PmalariaeUG01':'#E7298A','PbrasilianumBolivianI':'#F4A6CD',
'Pfragile':'#FF0000','Pinui':'#FFD700',
'PcoatH':'#FF7F00','PknowlesiH':'#4D4D4D','PknowlesiMalayanPk1A':'#878787','PknowlesiA1H1':'#BABABA',
'PcynM':'#01665E','PcyBerok':'#5AB4AC',
'PvivaxP01':'#08306B','PvivaxPAM':'#2171B5','PvivaxPw1':'#6BAED6','PvMHC087':'#9ECAE1','PvSY56':'#00BFFF','PvSY43':'#7FFFD4'}
D='05_allvsall/'
for f in glob.glob(D+'nodes*.csv'):
    R=list(csv.DictReader(open(f))); assert {r['species'] for r in R}<=set(C)
    for r in R: r['colour']=C[r['species']]
    with open(f,'w') as o:
        w=csv.DictWriter(o,R[0].keys()); w.writeheader(); w.writerows(R)
with open(D+'species_colours.csv','w') as o:
    o.write('species,colour\n'+''.join(f'{s},{c}\n' for s,c in C.items()))
nodes=list(csv.DictReader(open(D+'nodes.csv')))
for n in ('id50_cov70','id70_cov70'):
    E=list(csv.DictReader(open(D+f'edges_{n}.csv')))
    num=['identity','divergence','bitscore_distance','cov_shorter','cov_longer','bitscore']
    att=['species','clade','orthogroup','evidence','colour']
    with open(D+f'network_{n}.gexf','w') as o:
        o.write('<?xml version="1.0" encoding="UTF-8"?>\n<gexf xmlns="http://gexf.net/1.3" xmlns:viz="http://gexf.net/1.3/viz" version="1.3">\n<graph defaultedgetype="undirected">\n<attributes class="node">'+''.join(f'<attribute id="{a}" title="{a}" type="string"/>' for a in att)+'</attributes>\n<attributes class="edge">'+''.join(f'<attribute id="{a}" title="{a}" type="double"/>' for a in num)+'</attributes>\n<nodes>\n')
        for r in nodes:
            h=r['colour'][1:]; rgb=[int(h[i:i+2],16) for i in (0,2,4)]
            o.write(f'<node id={q(r["Id"])} label={q(r["Id"])}><attvalues>'+''.join(f'<attvalue for="{a}" value={q(r[a])}/>' for a in att)+'</attvalues><viz:color r="%d" g="%d" b="%d"/></node>\n'%tuple(rgb))
        o.write('</nodes>\n<edges>\n')
        for i,e in enumerate(E):
            o.write(f'<edge id="{i}" source={q(e["Source"])} target={q(e["Target"])} weight="{e["Weight"]}"><attvalues>'+''.join(f'<attvalue for="{a}" value="{e[a]}"/>' for a in num)+'</attvalues></edge>\n')
        o.write('</edges>\n</graph>\n</gexf>\n')
