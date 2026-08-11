# -*- coding: utf-8 -*-
"""Figure 11 (fig10_sufficient_sketch_filter): two columns per Ni-Cu class,
hand sketch (new style) + extracted schema. Barnes published panels removed."""
import sys, numpy as np
sys.path.insert(0, '/tmp/figs')
from pubstyle import *
from PIL import Image
D = '/tmp/denmark'

def crop(path, box, pw=1120, ph=840):
    im = Image.open(path); sx, sy = im.width/pw, im.height/ph
    x0,y0,x1,y1 = box
    return im.crop((int(x0*sx),int(y0*sy),int(x1*sx),int(y1*sy)))

def show(ax, im):
    ax.imshow(np.asarray(im)); ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_visible(True); s.set_linewidth(0.5); s.set_edgecolor('#b9b9b9')

def card(ax, title, lines, tfs=11.0):
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_visible(True); s.set_linewidth(0.5); s.set_edgecolor('#b9b9b9')
    ax.set_facecolor('#f7f7f7')
    n = len(lines)
    top = 0.78; bot = 0.07
    step = (top - bot) / max(n - 1, 1)
    fs_v = step / 0.0128                                   # vertical fit (line spacing)
    # horizontal fit: shrink so the longest line fits the panel width (monospace ~0.60*fs per char)
    ax_w_pt = ax.get_position().width * ax.figure.get_figwidth() * 72.0 * 0.90
    maxchars = max(len(t) for _, t in lines)
    fs = min(11.0, fs_v, ax_w_pt / (maxchars * 0.60))
    tfs = min(tfs, ax_w_pt / (len(title) * 0.62))          # keep the bold title inside too
    ax.text(0.035, 0.93, title, transform=ax.transAxes, fontsize=tfs, fontweight='bold',
            va='top', family='monospace')
    y = top
    for kind, txt in lines:
        col = {'k':INK,'r':ACC,'m':MUT}[kind]
        ax.text(0.035, y, txt, transform=ax.transAxes, fontsize=fs, va='center', family='monospace', color=col)
        y -= step

CLASSES = [
 ('nicu_sketch_H1', 'H1  elongate chonolith (SILL)', [
   ('k','geometry: ribbon sill, L U(1500,3000) m,'),
   ('k','          W U(400,900), t U(100,250);'),
   ('k','          gentle plunge U(0,8) deg'),
   ('r','relation: massive sheet CONFORMABLE at the'),
   ('r','          sill BASE; Cu-PGE breccia margins'),
   ('m','not carried: internal phase layering'),
   ('m','             (common-mode)')]),
 ('nicu_sketch_H2', 'H2  tubular chonolith (TUBE)', [
   ('k','geometry: subhorizontal tube, L U(1500,3000),'),
   ('k','          ellipse a U(150,400) x b U(100,250);'),
   ('k','          gentle plunge'),
   ('r','relation: mineralized shell at the TUBE FLOOR'),
   ('r','          (basal arc), continuous along tube'),
   ('m','not carried: internal phase layering'),
   ('m','             (common-mode)')]),
 ('nicu_sketch_H3', 'H3  blade-shaped dyke (BLADE)', [
   ('k','geometry: subvertical blade, strike U(800,2000),'),
   ('k','          height U(500,1200), t U(50,150);'),
   ('k','          peridotite cumulates at bottom edge'),
   ('r','relation: massive sulphide in the basal KEEL'),
   ('r','          at the bottom termination'),
   ('m','not carried: internal phase layering'),
   ('m','             (common-mode)')]),
 ('nicu_sketch_H4', 'H4  tube/funnel transition (FUNNEL)', [
   ('k','geometry: funnel from a narrow throat; top'),
   ('k','          radius U(300,700), throat U(60,150),'),
   ('k','          depth extent U(400,900)'),
   ('r','relation: nested shells in the THROAT (core in'),
   ('r','          matrix in disseminated halo)'),
   ('m','not carried: internal phase layering'),
   ('m','             (common-mode)')]),
 ('nicu_sketch_H5', 'H5  staircase dyke (STAIRCASE)', [
   ('k','geometry: dyke refracted through fractures;'),
   ('k','          steep segments joined by JOGS,'),
   ('k','          jogs widened U(2,4)x'),
   ('r','relation: massive sulphide in the WIDENED JOG,'),
   ('r','          offset from the deepest point'),
   ('m','not carried: internal phase layering'),
   ('m','             (common-mode)')]),
]
CROP = (24, 26, 1104, 792)          # full sketch page (title + section + annotations)
SLOTS = lambda gs: [gs[0,0:2], gs[0,2:4], gs[1,0:2], gs[1,2:4], gs[2,1:3]]  # 2-2-1

# ---------------- Figure 10a: the five sketches, 2-2-1 ----------------
figA = plt.figure(figsize=(W2, 8.6))
gsA = figA.add_gridspec(3, 4, hspace=0.10, wspace=0.06)
for i, sl in enumerate(SLOTS(gsA)):
    ax = figA.add_subplot(sl)
    show(ax, crop(f"{D}/{CLASSES[i][0]}.png", CROP))
    panel_label(ax, f'({"abcde"[i]})', dx=-0.02, dy=1.01, size=9)
save(figA, 'fig10a_nicu_sketches')

# ---------------- Figure 10b: the five schemas, 2-2-1 ----------------
figB = plt.figure(figsize=(W2, 7.4))
gsB = figB.add_gridspec(3, 4, hspace=0.14, wspace=0.08)
for i, sl in enumerate(SLOTS(gsB)):
    ax = figB.add_subplot(sl)
    card(ax, CLASSES[i][1], CLASSES[i][2], tfs=11.0)
    panel_label(ax, f'({"abcde"[i]})', dx=-0.02, dy=1.02, size=9)
save(figB, 'fig10b_nicu_schemas')
print("two figures written: sketches (2-2-1) and schemas (2-2-1)")
