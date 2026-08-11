# -*- coding: utf-8 -*-
"""Render nicu_stage0_matrix.png — 4 AUC heatmaps (GRAV/MAG/EM/JOINT)."""
import json, numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

d = json.load(open('/tmp/nicu/nicu_stage0_auc.json'))
CL = d['meta']['classes']
LBL = ['H1 sill', 'H2 tube', 'H3 blade', 'H4 funnel', 'H5 staircase']
fig, axs = plt.subplots(1, 4, figsize=(17, 4.6))
for ax, sname in zip(axs, ['GRAV', 'MAG', 'EM', 'JOINT']):
    M = np.array([[np.nan if v is None else v for v in row] for row in d['auc'][sname]['matrix']])
    im = ax.imshow(M, vmin=0.5, vmax=1.0, cmap='RdYlGn')
    for i in range(5):
        for j in range(5):
            if i == j: continue
            v = M[i, j]
            ax.text(j, i, f'{v:.2f}', ha='center', va='center', fontsize=9,
                    fontweight='bold' if v >= 0.70 else 'normal',
                    color='black' if v >= 0.60 else '#8b0000')
    ax.set_xticks(range(5)); ax.set_yticks(range(5))
    ax.set_xticklabels(LBL, rotation=40, ha='right', fontsize=8)
    ax.set_yticklabels(LBL if sname == 'GRAV' else [''] * 5, fontsize=8)
    ax.set_title(sname, fontsize=12, fontweight='bold')
fig.colorbar(im, ax=axs, shrink=0.75, label='5-fold CV Fisher-LDA AUC')
fig.suptitle('Ni-Cu Stage 0 — identifiability screen (N=100/class, prior-predictive; '
             'AUC ≥ 0.70 testable, ≤ 0.60 undecidable)', fontsize=11, y=1.02)
fig.savefig('/tmp/nicu/nicu_stage0_matrix.png', dpi=160, bbox_inches='tight')
print('saved')
