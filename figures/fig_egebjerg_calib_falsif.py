# -*- coding: utf-8 -*-
"""Split the borehole result into two figures (NOT yet in the paper):
  A. calibration/robustness of the auxiliary infill (sand-fraction) prior;
  B. the hypothesis falsification read at the calibrated infill prior.
Numbers are the paper's Table 2 (joint p_SD on the geometry channels across the infill sweep)."""
import sys
import numpy as np
sys.path.insert(0, '/tmp/figs')
from pubstyle import *

# Table 2 of the paper: joint p_SD on the geometry channels vs sand-fraction infill prior
psand = np.array([0.15, 0.25, 0.40])
pSD = {'H1': [0.124, 0.083, 0.025], 'H2': [0.099, 0.025, 0.008],
       'H3': [0.008, 0.017, 0.008], 'H4': [0.017, 0.008, 0.008]}
lab = {'H1': 'H1 one generation', 'H2': 'H2 four generations',
       'H3': 'H3 SW segment absent', 'H4': 'H4 junction terminates'}
mk = {'H1': 'o', 'H2': 's', 'H3': '^', 'H4': 'D'}
sty = {'H1': '-', 'H2': '-', 'H3': '--', 'H4': '--'}
col = {'H1': '#2c5f8a', 'H2': '#7aa6c9', 'H3': '#8c4a2f', 'H4': '#c58b6a'}
ALPHA = 0.025
CAL = 0.25                                   # calibrated infill prior (band 0.20-0.30)

# =========================== Figure A — calibration ===========================
# The infill sand fraction is a nuisance parameter, not a hypothesis. It is pinned to the value
# that reproduces the boreholes; this panel shows where that calibrated value sits and how each
# verdict responds to it (the robustness sweep).
figA, ax = plt.subplots(figsize=(W15, 3.0))
ax.axvspan(0.20, 0.30, color='#eceff2', zorder=0)
ax.text(CAL, 0.150, 'calibrated\ninfill prior', ha='center', va='top', fontsize=7, color=MUT)
for h in ['H1', 'H2', 'H3', 'H4']:
    ax.plot(psand, pSD[h], sty[h], marker=mk[h], color=col[h], lw=1.1, ms=4.4,
            markerfacecolor='white', markeredgewidth=1.0, label=lab[h])
ax.axhline(ALPHA, color=INK, ls=':', lw=0.9)
ax.text(0.405, ALPHA + 0.002, r'$\alpha = 0.025$', fontsize=7, ha='right', va='bottom')
ax.set_xlabel('infill sand-fraction prior (auxiliary parameter)')
ax.set_ylabel(r'joint $p_{\mathrm{SD}}$, geometry channels')
ax.set_ylim(0, 0.16); ax.set_xlim(0.13, 0.42); ax.set_xticks(psand)
ax.set_title('Calibration of the infill prior and sensitivity of the verdicts to it',
             fontsize=8.5, loc='left')
ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.26), ncol=4, handlelength=1.8,
          columnspacing=1.0, fontsize=7)
save(figA, 'figX_egebjerg_calibration')

# ======================= Figure B — falsification at the calibrated prior =======================
order = ['H1', 'H2', 'H3', 'H4']
pcal = [pSD[h][1] for h in order]                          # p_SD at 0.25
# robustness across the whole sweep: below alpha at every prior -> robustly falsified
robust_fals = {h: all(np.array(pSD[h]) < ALPHA) for h in order}
flips = {h: (min(pSD[h]) < ALPHA) and (max(pSD[h]) >= ALPHA) for h in order}

figB, ax = plt.subplots(figsize=(W15, 3.2))
x = np.arange(len(order))
for i, h in enumerate(order):
    p = pcal[i]
    if robust_fals[h]:
        fc, ec, hatch = '#c0563a', '#8c3a22', '////'      # robustly falsified
    elif flips[h]:
        fc, ec, hatch = '#d9d2c4', '#9a917f', None         # not decided (flips with the prior)
    else:
        fc, ec, hatch = '#2c5f8a', '#1d3a5f', None         # survives
    ax.bar(i, p, width=0.62, color=fc, edgecolor=ec, hatch=hatch, linewidth=0.8)
    ax.text(i, p + 0.003, f'{p:.3f}', ha='center', va='bottom', fontsize=7, color=INK)
ax.axhline(ALPHA, color=INK, ls=':', lw=1.0)
ax.text(len(order) - 0.5, ALPHA + 0.002, r'$\alpha = 0.025$', fontsize=7, ha='right', va='bottom')
lab2 = {'H1': 'H1\none generation', 'H2': 'H2\nfour generations',
        'H3': 'H3\nSW segment absent', 'H4': 'H4\njunction terminates'}
ax.set_xticks(x); ax.set_xticklabels([lab2[h] for h in order], fontsize=7.0)
ax.set_ylabel(r'joint $p$, geometry channels'); ax.set_ylim(0, 0.105)
ax.set_title('Borehole falsification at the calibrated infill prior', fontsize=8.5, loc='left')
# legend proxies
from matplotlib.patches import Patch
leg = [Patch(fc='#c0563a', ec='#8c3a22', hatch='////', label='falsified (robust across infill range)'),
       Patch(fc='#d9d2c4', ec='#9a917f', label='not decided (flips with the infill prior)'),
       Patch(fc='#2c5f8a', ec='#1d3a5f', label='survives')]
ax.legend(handles=leg, loc='upper right', fontsize=6.6, frameon=True, facecolor='white',
          edgecolor='#cccccc', framealpha=0.95, handlelength=1.4)
save(figB, 'figX_egebjerg_falsification')
print('saved calibration + falsification figures')
