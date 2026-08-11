# -*- coding: utf-8 -*-
"""Fig 11 — priors in the flesh: one realization per class (3-D) with its forward maps,
observed data overlaid as contours. White print-ready.
Rows: H2 tube, H4 funnel, H5 staircase (the classes the text discusses)."""
import sys, numpy as np
sys.path.insert(0, '/tmp/figs'); sys.path.insert(0, '/tmp/nicu')
from pubstyle import *
from mpl_toolkits.mplot3d import Axes3D  # noqa
import nicu_samplers as S, nicu_forwards as F

ROWS = [('H2', 1, 'H2 tube'), ('H4', 3, 'H4 funnel'), ('H5', 4, 'H5 staircase')]
obs = np.load('/tmp/nicu/dash_obs.npz')
g_o, m_o, e_o = obs['g'], obs['m'], obs['e']
EXT = [0, 4, 0, 4]
HOST = '#9fb4c6'; ORE = '#8c4a2f'

fig = plt.figure(figsize=(W2, 5.3))
gs = fig.add_gridspec(3, 5, width_ratios=[1.45, 0.18, 1, 1, 1], wspace=0.48, hspace=0.26)

def maps(ax, M, cmap, obsM, label, unit, vsym=False):
    v = np.abs(M).max()
    kw = dict(vmin=-v, vmax=v) if vsym else {}
    im = ax.imshow(M.T, origin='lower', extent=EXT, cmap=cmap, **kw)
    lv = np.linspace(obsM.min(), obsM.max(), 7)[1:-1]
    ax.contour(np.linspace(0, 4, obsM.shape[0]), np.linspace(0, 4, obsM.shape[1]), obsM.T,
               levels=lv, colors='#1a1a1a', linewidths=0.55, linestyles='--', alpha=0.85)
    ax.set_xticks([0, 2, 4]); ax.set_yticks([0, 2, 4])
    for s in ax.spines.values():
        s.set_visible(True); s.set_linewidth(0.6)
    from matplotlib.ticker import MaxNLocator
    cb = fig.colorbar(im, ax=ax, shrink=0.86, pad=0.03)
    cb.locator = MaxNLocator(4); cb.update_ticks()
    cb.ax.tick_params(labelsize=6, width=0.5, length=1.8); cb.outline.set_linewidth(0.5)
    cb.ax.set_title(unit, fontsize=6.2, pad=2.5)
    return im

for r, (cls, ci, name) in enumerate(ROWS):
    s = S.sample(cls, 70000 + 1000 * ci, 71000 + 1000 * ci, h=50.0)
    rng = np.random.default_rng(72000 + 1000 * ci)
    g, mm, e = F.add_noise(F.grav(s), F.tmi(s), F.em(s), rng)

    ax3 = fig.add_subplot(gs[r, 0], projection='3d')
    ore = s['sig'] > 1.0; host = ~ore
    idx = np.flatnonzero(host)
    kp = np.random.default_rng(7).choice(idx, size=min(900, len(idx)), replace=False)
    ax3.scatter(s['x'][kp], s['y'][kp], -s['z'][kp], s=1.9, c=HOST, alpha=0.38,
                edgecolors='none', rasterized=True)
    oi = np.flatnonzero(ore)
    ok = np.random.default_rng(8).choice(oi, size=min(700, len(oi)), replace=False)
    ax3.scatter(s['x'][ok], s['y'][ok], -s['z'][ok], s=5.0, c=ORE, alpha=1.0,
                edgecolors='none', rasterized=True)
    ax3.set_xlim(0, 4000); ax3.set_ylim(0, 4000); ax3.set_zlim(-1500, 0)
    ax3.set_box_aspect((1, 1, 0.55))
    ax3.set_xticks([0, 2000, 4000]); ax3.set_yticks([0, 2000, 4000]); ax3.set_zticks([0, -750, -1500])
    ax3.set_xticklabels(['0', '2', '4'], fontsize=6); ax3.set_yticklabels(['0', '2', '4'], fontsize=6)
    ax3.set_zticklabels(['0', '0.75', '1.5'], fontsize=6)
    ax3.set_xlabel('E (km)', fontsize=6.5, labelpad=-6)
    ax3.set_ylabel('N (km)', fontsize=6.5, labelpad=-6)
    ax3.set_zlabel('depth (km)', fontsize=6.5, labelpad=-4)
    ax3.tick_params(pad=-2)
    ax3.view_init(elev=22, azim=-58)
    ax3.grid(False)
    for pane in (ax3.xaxis, ax3.yaxis, ax3.zaxis):
        pane.pane.set_facecolor('white'); pane.pane.set_edgecolor('#d0d0d0')
        pane.pane.set_alpha(1.0)
    ax3.text2D(-0.10, 0.99, f'({"abc"[r]}) {name}', transform=ax3.transAxes,
               fontsize=8.5, fontweight='bold')

    a1 = fig.add_subplot(gs[r, 2]); a2 = fig.add_subplot(gs[r, 3]); a3 = fig.add_subplot(gs[r, 4])
    maps(a1, g, SEQ, g_o, 'gravity', 'mGal')
    maps(a2, mm, 'RdBu_r', m_o, 'TMI', 'nT', vsym=True)
    maps(a3, e, 'PuOr_r', e_o, 'EM', 'arb.', vsym=True)
    if r == 0:
        a1.set_title('gravity $g_z$', fontsize=8, pad=4)
        a2.set_title('magnetics $\\Delta T$', fontsize=8, pad=4)
        a3.set_title('EM late-time', fontsize=8, pad=4)
    if r == 2:
        for a in (a1, a2, a3):
            a.set_xlabel('E (km)', fontsize=7)
    a1.set_ylabel('N (km)', fontsize=7, labelpad=1)

save(fig, 'fig11_priors_in_the_flesh')
