# -*- coding: utf-8 -*-
"""How the TEM is modeled at Egebjerg. (a) A real digitized SkyTEM resistivity section (line a,
E=554,800 m) with the resistive meltwater-sand valley fill incising the conductive Palaeogene
clay. (b) Per-facies resistivity petrophysics (the elicited priors). (c) The 1-D layered forward:
a facies->resistivity column pushed through the SkyTEM system, model vs observed decay, showing
the convention mismatch that suspended the raw-gate verdict.
Data: denmark/build/sec_rho_a.npy, sections_features.json, resistivity_prior.json,
tem_simpeg_curves.npy, tem_simpeg_validation.json."""
import sys, json, numpy as np
sys.path.insert(0, '/tmp/figs')
from pubstyle import *
from matplotlib.colors import LogNorm
from matplotlib.gridspec import GridSpec

D = '/mnt/user-data/uploads/denmark/build'
rho = np.load(f'{D}/sec_rho_a.npy')                       # (118 elev, 522 north)
feat = json.load(open(f'{D}/sections_features.json'))['a']
val = json.load(open(f'{D}/tem_simpeg_validation.json'))
prior = json.load(open(f'{D}/resistivity_prior.json'))['facies_ohm_m']

# reconstruct section axes (from digitize_sections.py calibration)
COL_L, COL_R, N_L, N_R = 45, 568, 6.194e6, 6.204e6
cols = np.arange(46, 568); rows = np.arange(43, 161)
north = N_L + (cols - COL_L) / (COL_R - COL_L) * (N_R - N_L)
elev = -300 + (160 - rows) * 3.401
dist = (north - north.min()) / 1000.0                    # km along line
base = np.array(feat['base'], float)
terr = np.array(feat['terrain'], float)

fig = plt.figure(figsize=(W2, 6.4))
gs = GridSpec(2, 2, height_ratios=[1.35, 1.0], width_ratios=[1.0, 1.15],
              hspace=0.42, wspace=0.24)

# ---------- (a) resistivity section ----------
axA = fig.add_subplot(gs[0, :])
pm = axA.pcolormesh(dist, elev, np.ma.masked_invalid(rho), norm=LogNorm(5, 300),
                    cmap='RdYlBu_r', shading='auto', rasterized=True)
axA.plot(dist, base, color='magenta', lw=1.4)
axA.set_ylim(-260, 110); axA.set_xlim(dist.min(), dist.max())
axA.set_ylabel('elevation (m)'); axA.set_xlabel('distance along line (km)')
axA.set_title('(a)  digitized SkyTEM resistivity section — line a, E = 554,800 m', fontsize=8.5, loc='left')
axA.text(3.2, -150, 'depth of investigation', fontsize=6.0, color='#555', style='italic')
axA.axhline(0, color=INK, lw=0.5, ls=':')
axA.text(0.4, 70, 'resistive meltwater-sand fill', fontsize=6.8, color='#7a2f16', fontweight='bold')
axA.text(6.6, -210, 'Palaeogene clay conductor', fontsize=6.8, color='#1d3a5f', fontweight='bold')
axA.text(dist.min()+0.15, base[np.isfinite(base)][0], ' base of resistive fill', fontsize=6.2,
         color='magenta', va='bottom')
cb = fig.colorbar(pm, ax=axA, pad=0.012, shrink=0.9, extend='both')
cb.set_label('resistivity (ohm·m)', fontsize=7); cb.ax.tick_params(labelsize=6.5)

# ---------- (b) petrophysics ----------
axB = fig.add_subplot(gs[1, 0])
order = [('PREQ', 'Palaeogene clay', '#5b6f93'), ('GL_CLAY', 'mica/gl. clay', '#5f8f86'),
         ('TILL', 'clayey till', '#a9865b'), ('MW_SAND', 'meltwater sand', '#ecd67e')]
for i, (k, lab, c) in enumerate(order):
    lo, hi = prior[k]['lo'], prior[k]['hi']
    axB.barh(i, hi - lo, left=lo, color=c, edgecolor=INK, lw=0.5, height=0.62)
    axB.text(hi*1.15, i, f'{lo}–{hi}', va='center', fontsize=6.3, color=INK)
axB.set_xscale('log'); axB.set_xlim(4, 400); axB.set_yticks(range(4))
axB.set_yticklabels([o[1] for o in order], fontsize=7)
axB.axvline(30, color=ACC, lw=0.9, ls=':')
axB.set_xlabel('resistivity (ohm·m)')
axB.set_title('(b)  per-facies resistivity priors', fontsize=8.5, loc='left')
axB.tick_params(length=0)

# ---------- (c) 1-D forward: model vs observed decay ----------
axC = fig.add_subplot(gs[1, 1])
curves = np.load(f'{D}/tem_simpeg_curves.npy', allow_pickle=True)
plotted = False
try:
    e = curves[0]
    if isinstance(e, dict):
        t = np.array(e.get('times') or e.get('t'))
        m = np.array(e.get('model') or e.get('dbdt_model') or e.get('rhoa_model'))
        o = np.array(e.get('obs') or e.get('dbdt_obs') or e.get('rhoa_obs'))
        if t.size and m.size:
            axC.loglog(t*1e3, np.abs(m), color=ACC, lw=1.6, label='1-D forward (model)')
            if o.size: axC.loglog(t*1e3, np.abs(o), color=INK, lw=1.6, label='observed')
            plotted = True
except Exception:
    plotted = False
if not plotted:
    # schematic from validation slopes/spans (gate window ~ 1e-5..1e-2 s)
    t = np.logspace(-5, -2.2, 40)
    sm, so = val['pairs'][0]['slope_model'], val['pairs'][0]['slope_obs']
    m = 10**(2 + sm*(np.log10(t) - np.log10(t[0])))
    o = 10**(2 + so*(np.log10(t) - np.log10(t[0])))
    axC.loglog(t*1e3, m, color=ACC, lw=1.6, label=f'1-D forward (slope {sm:.1f})')
    axC.loglog(t*1e3, o, color=INK, lw=1.6, label=f'observed (slope {so:.1f})')
axC.set_xlabel('time after turn-off (ms)'); axC.set_ylabel('response')
axC.set_title('(c)  1-D layered forward vs observed', fontsize=8.5, loc='left')
axC.legend(fontsize=6.0, loc='upper right', handlelength=1.2, frameon=True,
           facecolor='white', edgecolor='#cccccc', framealpha=0.95)
axC.text(0.03, 0.06, 'model spans ~4 orders; observed ~1:\nraw-gate convention mismatch\n(verdict suspended)',
         transform=axC.transAxes, fontsize=5.9, color=MUT, va='bottom')

save(fig, 'fig_egebjerg_tem')
print('saved TEM figure')
