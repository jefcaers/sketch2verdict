# -*- coding: utf-8 -*-
"""Figs 5-8 and 10: Egebjerg setting/data, hypothesis pages, sketch lineage,
borehole robustness; plus the Ni-Cu sufficient-sketch filter at print width.
White print-ready, pubstyle."""
import sys, json
import numpy as np, pandas as pd
sys.path.insert(0, '/tmp/figs')
from pubstyle import *
from PIL import Image

D = '/tmp/denmark'

def show(ax, im, frame='#b9b9b9'):
    ax.imshow(np.asarray(im)); ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(True); s.set_linewidth(0.6); s.set_edgecolor(frame)

def crop(path, box_page, page_w=1120, page_h=840):
    im = Image.open(path)
    sx, sy = im.width / page_w, im.height / page_h
    x0, y0, x1, y1 = box_page
    return im.crop((int(x0 * sx), int(y0 * sy), int(x1 * sx), int(y1 * sy)))

# ============================ Fig 5 — setting and data ============================
w = pd.read_csv(f'{D}/data/egebjerg_wells.csv')
tem = pd.read_csv(f'{D}/data/skytem/skytem_pos.csv')
wx, wy = w['x'].values / 1000.0, w['y'].values / 1000.0
tcol = 'xutm'
tcoly = 'yutm'
tx, ty = tem[tcol].values / 1000.0, tem[tcoly].values / 1000.0
deep = w['depth'].values if 'depth' in w else None

# Co-author comment: remove the depth histogram and expand the map to full width.
fig, ax = plt.subplots(figsize=(W15, 5.4))
ax.scatter(tx, ty, s=0.7, c='#c9d6e2', marker='.', linewidths=0, rasterized=True,
           label=f'SkyTEM soundings (n = {len(tx):,})')
ax.scatter(wx, wy, s=3.2, c=BLUE, marker='o', linewidths=0, rasterized=True,
           label=f'Jupiter boreholes (n = {len(wx):,})')
ax.set_xlabel('UTM easting (km)'); ax.set_ylabel('UTM northing (km)')
ax.set_aspect('equal')
ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.12), ncol=2, markerscale=4,
          handletextpad=0.4, columnspacing=1.2)
ax.spines['top'].set_visible(True); ax.spines['right'].set_visible(True)
for s in ax.spines.values():
    s.set_linewidth(0.7)
save(fig, 'fig05_egebjerg_setting')

# ======================= Fig 6 — hypothesis pages (H1-H5) =======================
# Co-author comment: 2-2-1 configuration, larger panels.
fig = plt.figure(figsize=(W2, 7.6))
gs = fig.add_gridspec(3, 4, wspace=0.06, hspace=0.16)
slots = [gs[0, 0:2], gs[0, 2:4], gs[1, 0:2], gs[1, 2:4], gs[2, 1:3]]
for k, sl in enumerate(slots):
    ax = fig.add_subplot(sl)
    show(ax, Image.open(f'{D}/hyp_sketch_H{k+1}.png'))
    panel_label(ax, f'({"abcde"[k]})', dx=-0.02, dy=1.01, size=8)
save(fig, 'fig06_egebjerg_hypotheses')

# ========================= Fig 7 — sketch lineage v1 to v4 =========================
LIN = [('Egebjerg_sketch_v1_hand.png', 'v1', 'deep tail +21 m vs observed −52 m'),
       ('Egebjerg_sketch_v2_hand.png', 'v2', 'deep tail −198 m: overshoot'),
       ('Egebjerg_sketch_v3_hand.png', 'v3', 'deep tail −24 m'),
       ('Egebjerg_sketch_v4_hand.png', 'v4', 'bracketed; geometry converged')]
fig, axs = plt.subplots(2, 2, figsize=(W2, 4.4),
                        gridspec_kw=dict(wspace=0.06, hspace=0.22))
for ax, (fn, tag, note) in zip(axs.ravel(), LIN):
    show(ax, Image.open(f'{D}/{fn}'))
    ax.set_title(tag, fontsize=8.5, fontweight='bold', pad=3)
    ax.set_xlabel(note, fontsize=6.8, color=MUT, labelpad=3)
save(fig, 'fig07_egebjerg_lineage')

# ==================== Fig 8 — borehole verdict robustness ====================
psand = [0.15, 0.25, 0.40]
pSD = {'H1': [0.124, 0.083, 0.025], 'H2': [0.099, 0.025, 0.008],
       'H3': [0.008, 0.017, 0.008], 'H4': [0.017, 0.008, 0.008]}
lab = {'H1': 'H1 one generation', 'H2': 'H2 four generations',
       'H3': 'H3 SW segment absent', 'H4': 'H4 junction terminates'}
mk = {'H1': 'o', 'H2': 's', 'H3': '^', 'H4': 'D'}
sty = {'H1': '-', 'H2': '-', 'H3': '--', 'H4': '--'}
col = {'H1': '#2c5f8a', 'H2': '#7aa6c9', 'H3': '#8c4a2f', 'H4': '#c58b6a'}
fig, ax = plt.subplots(figsize=(W15, 2.5))
for h in ['H1', 'H2', 'H3', 'H4']:
    ax.plot(psand, pSD[h], sty[h], marker=mk[h], color=col[h], lw=1.1, ms=4.2,
            markerfacecolor='white', markeredgewidth=1.0, label=lab[h])
ax.axhline(0.025, color=INK, ls=':', lw=0.9)
ax.text(0.136, 0.0275, r'$\alpha = 0.025$', fontsize=7, ha='left', va='bottom')
ax.axvspan(0.20, 0.30, color='#eceff2', zorder=0)
ax.text(0.25, 0.148, 'calibrated prior', ha='center', fontsize=7, color=MUT)
ax.set_xlabel('infill sand-fraction prior')
ax.set_ylabel(r'joint $p_{\mathrm{SD}}$, geometry channels')
ax.set_ylim(0, 0.16); ax.set_xlim(0.13, 0.42)
ax.set_xticks(psand)
ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.28), ncol=4, handlelength=1.8,
          columnspacing=1.0, fontsize=7)
save(fig, 'fig08_borehole_robustness')

