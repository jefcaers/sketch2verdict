# -*- coding: utf-8 -*-
"""Figs 2-4: sketch-to-schema anatomy (simple + complex), crater verdicts,
diameter axis + undecidability certificate. Composites of the sketching-style pages
with typeset schema cards. White print-ready surrounds."""
import sys
import numpy as np
sys.path.insert(0, '/tmp/figs')
from pubstyle import *
from PIL import Image

D = '/tmp/denmark'

def crop(path, box_page, page_w=1120, page_h=840):
    """box_page = (x0, y0, x1, y1) in generator page coordinates."""
    im = Image.open(path)
    sx, sy = im.width / page_w, im.height / page_h
    x0, y0, x1, y1 = box_page
    return im.crop((int(x0 * sx), int(y0 * sy), int(x1 * sx), int(y1 * sy)))

def show(ax, im):
    ax.imshow(np.asarray(im)); ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(True); s.set_linewidth(0.6); s.set_edgecolor('#b9b9b9')

def card(ax, lines, title, fs=10.0, tfs=12.0, step=0.095, x=0.02):
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(True); s.set_linewidth(0.6); s.set_edgecolor('#b9b9b9')
    ax.set_facecolor('#f7f7f7')
    ax.text(x, 0.90, title, transform=ax.transAxes, fontsize=tfs,
            fontweight='bold', va='top', family='monospace')
    y = 0.90 - step*1.35
    for kind, txt in lines:
        col = {'k': INK, 'r': ACC, 'm': MUT}[kind]
        for w in txt.split('\n'):
            ax.text(x, y, w, transform=ax.transAxes, fontsize=fs, va='top',
                    family='monospace', color=col)
            y -= step

# =================== Fig 2 — sketch to schema, the crater worked example ===================
# Top sketch enlarged for readability (co-author comment): taller figure, bigger top ratio.
fig, axs = plt.subplots(2, 1, figsize=(W2, 7.4),
                        gridspec_kw=dict(height_ratios=[2.5, 1], hspace=0.13))

show(axs[0], crop(f'{D}/crater_sketch_1_scene.png', (22, 22, 1108, 838)))
card(axs[1], [
    ('k', 'objects:  cover, target rocks, basement,'),
    ('k', '          breccia ring, central zone'),
    ('k', 'relation: CONTAINED-IN(central zone, crater)'),
    ('r', 'open:     central zone = ELICITED ALTERNATIVE'),
    ('r', '          A uplift,  rho 2.67, w = 0.5'),
    ('r', '          B breccia, rho 2.32, w = 0.5'),
    ('m', 'provenance: ring, rim = annotated'),
    ('m', '            center     = open question'),
], 'schema')

axs[0].set_title('sketch', fontsize=8, pad=3)
axs[1].set_title('extracted schema', fontsize=8, pad=3)
save(fig, 'fig02_sketch_to_schema')

# ========================= Fig 3 — the example's verdicts =========================
fig, axs = plt.subplots(1, 2, figsize=(W2, 2.9), gridspec_kw=dict(wspace=0.08))
show(axs[0], crop(f'{D}/crater_sketch_2_readingA.png', (445, 130, 1100, 560)))
show(axs[1], crop(f'{D}/crater_sketch_3_readingB.png', (445, 130, 1100, 560)))
VERD = ['Tookoonooka: falsified, $p_{\\mathrm{OD}}$ = 0.016\n'
        'Woodleigh variant: survives, $p_{\\mathrm{OD}}$ = 0.066',
        'Tookoonooka: survives, $p_{\\mathrm{OD}}$ = 0.098\n ']
for ax, lab, name, vd in zip(axs, ['(a)', '(b)'],
                             ['interpretation A: dense central uplift',
                              'interpretation B: breccia column'], VERD):
    ax.set_title(name, fontsize=8, pad=3)
    panel_label(ax, lab, dx=-0.045, dy=1.02)
    ax.set_xlabel(vd, fontsize=6.8, color=MUT, labelpad=4)
save(fig, 'fig03_crater_verdicts')

# ============ Fig 4 — second axis and the undecidability certificate ============
fig, axs = plt.subplots(1, 2, figsize=(W2, 2.5),
                        gridspec_kw=dict(wspace=0.12, width_ratios=[0.60, 1.40]))
show(axs[0], crop(f'{D}/crater_sketch_4_diameter.png', (44, 122, 432, 548)))
show(axs[1], crop(f'{D}/crater_sketch_5_ambiguity.png', (62, 178, 1078, 632)))
axs[0].set_title('rim-diameter families', fontsize=8, pad=3)
axs[1].set_title('two models, one gravity anomaly', fontsize=8, pad=3)
panel_label(axs[0], '(a)', dx=-0.06, dy=1.03)
panel_label(axs[1], '(b)', dx=-0.03, dy=1.03)
axs[0].set_xlabel('D40 and D120 falsified, D70 survives\n(both regional-field treatments)',
                  fontsize=6.8, color=MUT, labelpad=4)
axs[1].set_xlabel('the two models predict the same gravity anomaly:\n'
                  'the axis receives a certificate, not a verdict',
                  fontsize=6.8, color=MUT, labelpad=4)
save(fig, 'fig04_diameter_certificate')
