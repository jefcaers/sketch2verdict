# -*- coding: utf-8 -*-
"""Publication figure style for the C&G manuscript.

White print-ready output. Elsevier column widths, 7-9 pt type, colorblind-safe
sequential ramps (no red-green), panel labels, vector PDF + 400 dpi PNG.
Rule enforced here: figures carry NO claims in titles. Claims live in captions.
"""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np

# ---- Elsevier column widths (mm -> inch) ----
MM = 1 / 25.4
W1 = 90 * MM      # single column
W15 = 140 * MM    # 1.5 column
W2 = 190 * MM     # double column

INK = '#1a1a1a'; MUT = '#5a5a5a'; GRID = '#c8c8c8'
ACC = '#8c4a2f'      # accent (warm, print-safe)
BLUE = '#2c5f8a'

plt.rcParams.update({
    'figure.facecolor': 'white', 'axes.facecolor': 'white', 'savefig.facecolor': 'white',
    'font.family': 'sans-serif',
    'font.sans-serif': ['Helvetica', 'Arial', 'DejaVu Sans'],
    'font.size': 8, 'axes.titlesize': 8.5, 'axes.labelsize': 8,
    'xtick.labelsize': 7.5, 'ytick.labelsize': 7.5, 'legend.fontsize': 7.5,
    'axes.edgecolor': INK, 'axes.linewidth': 0.7, 'axes.labelcolor': INK,
    'text.color': INK, 'xtick.color': INK, 'ytick.color': INK,
    'xtick.major.width': 0.7, 'ytick.major.width': 0.7,
    'xtick.major.size': 2.6, 'ytick.major.size': 2.6,
    'axes.grid': False, 'grid.color': GRID, 'grid.linewidth': 0.5,
    'axes.spines.top': False, 'axes.spines.right': False,
    'legend.frameon': False, 'figure.dpi': 120,
    'pdf.fonttype': 42, 'ps.fonttype': 42,   # editable text in vector output
})

# ---- colorblind-safe sequential ramps (single hue, light -> dark) ----
SEQ = LinearSegmentedColormap.from_list(       # magnitude / AUC / fractions
    'seqblue', ['#f4f7fa', '#cfe0ec', '#9dc0d8', '#6699bd', '#3b6f9b', '#1d4666'])
SEQ_R = SEQ.reversed()
SEQ_W = LinearSegmentedColormap.from_list(     # secondary (p-values: small = dark)
    'seqwarm', ['#fbf3ee', '#f0d9c9', '#e0b294', '#c98a63', '#a8603c', '#7c3f22'])

def panel_label(ax, s, dx=-0.13, dy=1.04, size=9):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=size,
            fontweight='bold', va='bottom', ha='left', color=INK)

def cbar(fig, im, ax, label, shrink=0.85, pad=0.03, **kw):
    cb = fig.colorbar(im, ax=ax, shrink=shrink, pad=pad, **kw)
    cb.set_label(label, fontsize=7.5)
    cb.ax.tick_params(labelsize=7, width=0.6, length=2.2)
    cb.outline.set_linewidth(0.6)
    cb.outline.set_edgecolor(INK)
    return cb

def matrix_axes(ax, labels, xlab='', ylab='', ylabels=True, rot=38):
    n = len(labels)
    ax.set_xticks(range(n)); ax.set_yticks(range(n))
    ax.set_xticklabels(labels, rotation=rot, ha='right')
    ax.set_yticklabels(labels if ylabels else [''] * n)
    ax.set_xlabel(xlab); ax.set_ylabel(ylab)
    for s in ax.spines.values():
        s.set_visible(True); s.set_linewidth(0.7)
    ax.tick_params(length=0)

def save(fig, stem, outdir='/tmp/figs/out'):
    import os
    os.makedirs(outdir, exist_ok=True)
    fig.savefig(f'{outdir}/{stem}.pdf', bbox_inches='tight', pad_inches=0.02)
    fig.savefig(f'{outdir}/{stem}.png', dpi=400, bbox_inches='tight', pad_inches=0.02)
    plt.close(fig)
    print('saved', stem)
