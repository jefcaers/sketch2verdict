# -*- coding: utf-8 -*-
"""Example Egebjerg drillhole: what a Jupiter borehole measures. Facies log of well
107.5939 (GEUS id 708540, Skovvej 35, 120 m) grouped to the four model classes, beside
the per-facies resistivity model it implies (the input to the 1-D TEM forward). Real data
from denmark/data/egebjerg_lith.csv; resistivity ranges from build/resistivity_prior.json."""
import sys, numpy as np
sys.path.insert(0, '/tmp/figs')
from pubstyle import *
from matplotlib.patches import Rectangle

# facies: label, color, resistivity range (ohm-m, log-uniform), geomean
FAC = {
 'till':  ('clayey till (moraine)',      '#a9865b', 25, 60),
 'sand':  ('meltwater sand / gravel',    '#ecd67e', 60, 200),
 'mica':  ('Miocene mica clay',          '#5f8f86', 8, 30),
 'preq':  ('Palaeogene plastic clay',    '#5b6f93', 6, 16),
}
def gm(f): return (FAC[f][2]*FAC[f][3])**0.5

# real log of well 107.5939 (top, bottom, facies)
LOG = [(0,3,'till'),(3,6,'sand'),(6,9,'till'),(9,15,'sand'),(15,18,'till'),
       (18,24,'sand'),(24,27,'till'),(27,33,'mica'),(33,120,'preq')]
ZMAX = 120

fig, (axL, axR) = plt.subplots(1, 2, figsize=(W15, 5.2), sharey=True,
                               gridspec_kw=dict(wspace=0.06, width_ratios=[1.0, 1.25]))

# ---- left: lithology facies column ----
for t, b, f in LOG:
    axL.add_patch(Rectangle((0, t), 1, b-t, facecolor=FAC[f][1], edgecolor='white', lw=0.4))
axL.set_xlim(0, 1); axL.set_ylim(ZMAX, 0); axL.set_xticks([])
axL.set_ylabel('depth below surface (m)')
axL.set_title('logged lithology', fontsize=8.5)
# markers
axL.axhline(27, color=INK, lw=1.1, ls=(0, (4, 2)))
axL.text(0.5, 9, 'Quaternary cover\n(till + meltwater sand)', ha='center', va='center',
         fontsize=6.3, color=INK)
axL.text(0.5, 30.4, 'base of Quaternary ≈ 27 m', ha='center', va='center', fontsize=6.1, color=INK)
axL.text(0.5, 78, 'Palaeogene plastic clay\n(regional conductor)', rotation=90,
         ha='center', va='center', fontsize=7.4, color='white', fontweight='bold')

# ---- right: implied resistivity model rho(depth) ----
zc, rc = [], []
for t, b, f in LOG:
    zc += [t, b]; rc += [gm(f), gm(f)]
axR.step(rc, zc, where='post', color=INK, lw=1.4)
for t, b, f in LOG:
    axR.fill_betweenx([t, b], FAC[f][2], FAC[f][3], color=FAC[f][1], alpha=0.55, lw=0)
axR.set_xscale('log'); axR.set_xlim(5, 300); axR.set_ylim(ZMAX, 0)
axR.set_xlabel('resistivity (ohm·m)')
axR.set_title('implied resistivity model (facies → $\\rho$)', fontsize=8.5)
axR.grid(True, which='both', axis='x', color=GRID, lw=0.4)
axR.axvline(30, color=ACC, lw=0.8, ls=':')
axR.text(31, 112, 'fill / conductor\nthreshold 30', fontsize=6.0, color=ACC, va='bottom')

# legend
from matplotlib.patches import Patch
leg = [Patch(facecolor=FAC[f][1], edgecolor='white', label=f'{FAC[f][0]}  ({FAC[f][2]}–{FAC[f][3]} Ω·m)')
       for f in ['till','sand','mica','preq']]
axL.legend(handles=leg, loc='lower left', bbox_to_anchor=(0.0, -0.24), ncol=2,
           fontsize=6.2, frameon=False, handlelength=1.0, columnspacing=1.0)
save(fig, 'fig_egebjerg_drillhole')
print('saved drillhole figure')
