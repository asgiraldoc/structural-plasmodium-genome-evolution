#!/usr/bin/env python3
"""Figuras de la red de sintenia (nivel de especies y de clusters).
uso: figures_synnet.py <carpeta_build> <tag_arbol> <salida_prefijo>
  ej: figures_synnet.py SynNetBuild_nuc_k3s10m5 synnet_nuc_k3s10m5 figures/nuc_k3s10m5
Fig A: species x species matrix (% of genes in collinear blocks), ordered by the synteny tree.
Fig B: species network as a chord diagram (chord width = % collinear genes).
Fig C: Infomap synteny-cluster presence/absence profile per species.
"""
import sys, os, re, glob
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.colors import LinearSegmentedColormap
from scipy.cluster.hierarchy import linkage, leaves_list
from scipy.spatial.distance import pdist
from Bio import Phylo

B, TREE, OUT = sys.argv[1:4]
HERE = os.path.dirname(os.path.abspath(__file__))
os.makedirs(os.path.dirname(OUT) or '.', exist_ok=True)
smap = [l.rstrip('\n').split('\t') for l in open(f'{HERE}/input_nuc/species_map.tsv')]
code2name = {c: n for c, u, n, *_ in smap}; name2code = {n: c for c, n in code2name.items()}

GROUP = {}
for c, n in code2name.items():
    g = {'PvivaxP01':'P. vivax','PvivaxPAM':'P. vivax','PvivaxPw1':'P. vivax','PvMHC087':'P. vivax',
         'PvSY43':'P. vivax-like','PvSY56':'P. vivax-like','Pinui':'P. inui','PcynM':'P. cynomolgi','PcynBerok':'P. cynomolgi',
         'PknowlesiA1H1':'P. knowlesi','PknowlesiH':'P. knowlesi','PknowlesiMalayanPk1A':'P. knowlesi',
         'PcoatH':'P. coatneyi','Pfragile':'P. fragile','Pgonderi':'P. gonderi',
         'Poc221':'P. ovale','Pow222':'P. ovale','PmalariaeUG01':'P. malariae/brasilianum','PbrasilianumBolivianI':'P. malariae/brasilianum',
         'Hmajoris':'Outgroup','PrelictumSGS1like':'Outgroup'}.get(n)
    if g is None:
        g = 'Laverania' if re.match(r'Pf|Pgab|Pbill|Pblack|Padl|Ppra|Prei', n) else 'Rodent malaria'
    GROUP[c] = g
COL = {'P. vivax':'#3182BD','P. vivax-like':'#6BAED6','P. inui':'#9ECAE1','P. cynomolgi':'#C6DBEF',
       'P. knowlesi':'#F16913','P. coatneyi':'#D94801','P. fragile':'#FDAE6B','P. gonderi':'#A0A0A0',
       'P. ovale':'#B07AA1','P. malariae/brasilianum':'#9C755F','Laverania':'#59A14F','Rodent malaria':'#76B7B2','Outgroup':'#4E4E4E'}
INK, MUTE, GRID = '#222222', '#6B6B6B', '#E6E6E6'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.edgecolor':GRID,'text.color':INK,'axes.labelcolor':INK,
                     'xtick.color':MUTE,'ytick.color':MUTE})
def short(c): return code2name[c].replace('Plasmodium','P.')

tr = Phylo.read(f'{HERE}/{B}/iqtree/{TREE}.contree', 'newick')
order = [name2code[t.name] for t in tr.get_terminals()]
n = len(order); idx = {c: i for i, c in enumerate(order)}

M = np.full((n, n), np.nan)
for f in glob.glob(f'{HERE}/{B}/*_*.collinearity'):
    a, b = os.path.basename(f)[:-len('.collinearity')].split('_')
    m = re.search(r'Percentage: ([\d.]+)', open(f).read(3000))
    if m and a in idx and b in idx: M[idx[a], idx[b]] = M[idx[b], idx[a]] = float(m.group(1))

fig, ax = plt.subplots(figsize=(9.4, 9.6))
cmap = LinearSegmentedColormap.from_list('seq', ['#F7FBFF', '#C6DBEF', '#6BAED6', '#2171B5', '#08306B'])
im = ax.imshow(M, cmap=cmap, vmin=45, vmax=100, aspect='equal')
ax.set_xticks(range(n)); ax.set_yticks(range(n))
ax.set_xticklabels([short(c) for c in order], rotation=90, fontsize=7); ax.set_yticklabels([short(c) for c in order], fontsize=7)
for lab in ax.get_xticklabels() + ax.get_yticklabels(): pass
for i, c in enumerate(order):
    ax.add_patch(plt.Rectangle((-1.35, i - .5), .7, 1, color=COL[GROUP[c]], clip_on=False, lw=0))
    ax.add_patch(plt.Rectangle((i - .5, -1.35), 1, .7, color=COL[GROUP[c]], clip_on=False, lw=0))
ax.set_xticks(np.arange(-.5, n, 1), minor=True); ax.set_yticks(np.arange(-.5, n, 1), minor=True)
ax.grid(which='minor', color='white', lw=.6); ax.tick_params(which='both', length=0)
ax.tick_params(axis='y', pad=14); ax.tick_params(axis='x', pad=14)
for s in ax.spines.values(): s.set_visible(False)
cb = fig.colorbar(im, ax=ax, fraction=.035, pad=.02); cb.set_label('% of genes in collinear blocks (species pair)', fontsize=8)
cb.outline.set_visible(False)
ax.set_title('Pairwise synteny between species (14 nuclear chromosomes)', loc='left', fontsize=11, fontweight='bold', pad=26)
fig.legend(handles=[Patch(color=COL[g], label=g) for g in COL if g in set(GROUP.values())], loc='lower center', ncol=5, frameon=False, fontsize=7.5, bbox_to_anchor=(.5, .005))
fig.subplots_adjust(bottom=.25, left=.2, right=.9, top=.9)
fig.savefig(OUT + '_A_pairwise_synteny_matrix.png', dpi=300); fig.savefig(OUT + '_A_pairwise_synteny_matrix.svg'); plt.close(fig)

fig, ax = plt.subplots(figsize=(9.5, 9.2))
ang = np.pi / 2 - 2 * np.pi * (np.arange(n) + .5) / n; XY = np.c_[np.cos(ang), np.sin(ang)]
P = np.nan_to_num(M, nan=0.0); edges = set()
for i in range(n):
    for j in range(i + 1, n):
        if P[i, j] >= 90: edges.add((i, j))
    for j in np.argsort(-P[i])[:2]: edges.add((min(i, j), max(i, j)))
def arc(p, q, bend=.35, m=40):          # cuerda curvada hacia el centro
    t = np.linspace(0, 1, m)[:, None]; c = (p + q) / 2 * (1 - bend)
    return (1 - t) ** 2 * p + 2 * (1 - t) * t * c + t ** 2 * q
for i, j in sorted(edges, key=lambda e: P[e]):
    a = arc(XY[i], XY[j]); strong = P[i, j] >= 90
    ax.plot(a[:, 0], a[:, 1], color=COL[GROUP[order[i]]] if GROUP[order[i]] == GROUP[order[j]] else '#8A8A8A',
            alpha=.75 if strong else .35, lw=.6 + 3.4 * max(P[i, j] - 70, 0) / 30, solid_capstyle='round', zorder=1)
for i, c in enumerate(order):
    ax.scatter(*XY[i], s=120, color=COL[GROUP[c]], edgecolor='white', lw=1.3, zorder=3)
    deg = np.degrees(ang[i]); flip = abs(deg) > 90
    ax.text(*(XY[i] * 1.07), short(c), fontsize=7.5, color=INK, rotation=deg + (180 if flip else 0),
            ha='right' if flip else 'left', va='center', rotation_mode='anchor')
ax.set_aspect('equal'); ax.axis('off'); ax.set_xlim(-1.55, 1.55); ax.set_ylim(-1.45, 1.45)
ax.set_title('Species synteny network (chord = pairs with >=90 % collinear genes, or each species\' top 2 partners;\nwidth = % collinear genes; within-group chords in the group colour)', loc='left', fontsize=9.5, fontweight='bold')
fig.legend(handles=[Patch(color=COL[g], label=g) for g in COL if g in set(GROUP.values())], loc='lower center', ncol=5, frameon=False, fontsize=7.5)
fig.subplots_adjust(bottom=.08, top=.93, left=.02, right=.98)
fig.savefig(OUT + '_B_species_network.png', dpi=300); fig.savefig(OUT + '_B_species_network.svg'); plt.close(fig)

cs = f'{HERE}/{B}/' + [x for x in os.listdir(f'{HERE}/{B}') if x.endswith('_profile.cluster_species_counts.tsv')][0]
df = pd.read_csv(cs, sep='\t', index_col=0)[order]
keep = df[((df > 0).sum(axis=1) >= 2) & ((df > 0).sum(axis=1) < n)]
Z = (keep.values > 0).astype(float); lo = leaves_list(linkage((keep.values > 0).astype(float), 'ward'))
fig = plt.figure(figsize=(8.6, 9)); gs = fig.add_gridspec(2, 1, height_ratios=[.35, 30], hspace=.02)
ax0 = fig.add_subplot(gs[0]); ax1 = fig.add_subplot(gs[1])
for i, c in enumerate(order): ax0.add_patch(plt.Rectangle((i - .5, 0), 1, 1, color=COL[GROUP[c]], lw=0))
ax0.set_xlim(-.5, n - .5); ax0.set_ylim(0, 1); ax0.axis('off')
cm2 = LinearSegmentedColormap.from_list('pa', ['#F2F2F2', '#2171B5'])
ax1.imshow(Z[lo], aspect='auto', cmap=cm2, vmin=0, vmax=1, interpolation='nearest')
ax1.set_xticks(range(n)); ax1.set_xticklabels([short(c) for c in order], rotation=90, fontsize=7); ax1.set_yticks([])
ax1.tick_params(length=0)
for s_ in ax1.spines.values(): s_.set_visible(False)
ax1.set_ylabel(f'{len(keep):,} synteny clusters (Infomap), hierarchically ordered by presence pattern', fontsize=8)
fig.legend(handles=[Patch(color='#2171B5', label='cluster present in species'), Patch(color='#F2F2F2', label='absent')], loc='lower right', frameon=False, fontsize=8, bbox_to_anchor=(.95, .005))
ax0.set_title('Phylogenomic profile of the synteny network', loc='left', fontsize=11, fontweight='bold', pad=8)
fig.subplots_adjust(left=.05, right=.97, bottom=.17, top=.95)
fig.savefig(OUT + '_C_cluster_profile.png', dpi=250); fig.savefig(OUT + '_C_cluster_profile.svg'); plt.close(fig)
print('listo:', OUT)
