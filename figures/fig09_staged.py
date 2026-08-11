# -*- coding: utf-8 -*-
"""Fig 9 — Egebjerg staged workflow: Stage-0 identifiability by instrument,
Stage-1 verdicts along powered axes, Stage-2 certificate and boldness sweep.
Rebuilt from the staged-run JSON in pubstyle (white, colourblind-safe)."""
import sys, json
import numpy as np
sys.path.insert(0, '/tmp/figs')
from pubstyle import *

B = '/mnt/user-data/uploads/denmark/build'
s0 = json.load(open(f'{B}/stage0_auc_main.json'))
s1b = json.load(open(f'{B}/stage1_borehole.json'))
s1t = json.load(open(f'{B}/stage1_tem.json'))
cert = json.load(open(f'{B}/stage2_certificate.json'))
bold = json.load(open(f'{B}/stage2_boldness.json'))

H = ['H1s', 'H1w', 'H2', 'H3', 'H4', 'H5']
HL = ['H1 strict', 'H1 weak', 'H2', 'H3', 'H4', 'H5']
PAIRS = [f'{a}|{b}' for i, a in enumerate(H) for b in H[i + 1:]]

fig = plt.figure(figsize=(W2, 4.9))
gs = fig.add_gridspec(2, 3, height_ratios=[1.0, 0.92], wspace=0.34, hspace=0.62)

# ---- (a,b) Stage-0 AUC matrices, boreholes and TEM ----
for k, (key, name) in enumerate([('B', 'boreholes'), ('T', 'TEM sections')]):
    ax = fig.add_subplot(gs[0, k])
    M = np.full((6, 6), np.nan)
    for p, v in s0['auc'][key].items():
        a, b = p.split('|')
        i, j = H.index(a), H.index(b)
        M[i, j] = M[j, i] = v
    im = ax.imshow(M, vmin=0.5, vmax=1.0, cmap=SEQ)
    for i in range(6):
        for j in range(6):
            if i == j:
                ax.add_patch(plt.Rectangle((j - .5, i - .5), 1, 1, fc='#ececec', ec='none'))
                continue
            ax.text(j, i, f'{M[i,j]:.2f}', ha='center', va='center', fontsize=5.6,
                    color='white' if M[i, j] > 0.80 else INK)
            if M[i, j] < 0.70:
                ax.add_patch(plt.Rectangle((j - .5, i - .5), 1, 1, fill=False, ec=ACC, lw=0.9))
    matrix_axes(ax, HL, ylabels=(k == 0), rot=40)
    ax.set_title(name, pad=4)
    panel_label(ax, '(' + 'ab'[k] + ')', dx=-0.32 if k == 0 else -0.10, dy=1.08)
cbar(fig, im, fig.axes[:2], 'cross-validated AUC', shrink=0.85)

# ---- (c) Stage-1 verdicts: borehole (calibrated prior) vs TEM ----
ax = fig.add_subplot(gs[0, 2])
bh = s1b['results']['0.25']
pb = [bh[h]['p_sd'] if h in bh else np.nan for h in H]
pt = [s1t['results'][h]['p_sd'] if h in s1t['results'] else np.nan for h in H]
x = np.arange(6); w = 0.36
ax.bar(x - w/2, pb, w, color=BLUE, edgecolor=INK, lw=0.5, label='boreholes')
ax.bar(x + w/2, pt, w, color='#b9cfe0', edgecolor=INK, lw=0.5, label='TEM sections')
ax.axhline(0.025, color=ACC, ls='--', lw=0.9)
ax.text(5.6, 0.030, r'$\alpha$', fontsize=7, color=ACC, ha='right')
ax.set_yscale('log'); ax.set_ylim(0.006, 3.0)
ax.set_xticks(x); ax.set_xticklabels(HL, rotation=40, ha='right')
ax.set_ylabel(r'$p_{\mathrm{SD}}$')
ax.legend(loc='upper left', bbox_to_anchor=(0.0, 1.02), ncol=2, handlelength=1.1,
          columnspacing=0.9, fontsize=6.8)
panel_label(ax, '(c)', dx=-0.26, dy=1.08)

# ---- (d) Stage-2 certificate: blind vs reference pairs ----
ax = fig.add_subplot(gs[1, 0:2])
names, grp = list(cert.keys()), [cert[k]['group'] for k in cert]
order = [i for i in range(len(names)) if grp[i] == 'blind'] + \
        [i for i in range(len(names)) if grp[i] != 'blind']
y = np.arange(len(order))
for row, idx in enumerate(order):
    k = names[idx]
    for src, off, c, mk in (('boreholes', -0.17, BLUE, 'o'), ('tem', 0.17, '#8aa9c4', 's')):
        v, lo, hi = cert[k][src]
        ax.plot([lo, hi], [row + off] * 2, color=c, lw=1.0, solid_capstyle='round')
        ax.plot(v, row + off, mk, color=c, ms=3.4, markerfacecolor='white', markeredgewidth=0.9)
ax.axvline(0.70, color=ACC, ls='--', lw=0.9)
ax.text(0.706, len(order) - 0.35, 'testability threshold', fontsize=6.6, color=ACC)
ax.axvline(0.5, color=MUT, ls=':', lw=0.8)
ax.set_yticks(y); ax.set_yticklabels([names[i].replace('|', ' vs ') for i in order], fontsize=7)
ax.set_xlabel('cross-validated AUC with 95% interval')
ax.set_xlim(0.45, 0.95)
nblind = sum(1 for g in grp if g == 'blind')
ax.axhspan(-0.5, nblind - 0.5, color='#f2f4f6', zorder=0)
ax.text(0.455, nblind - 0.58, 'certified undecidable', fontsize=6.6, color=MUT, va='bottom')
ax.plot([], [], 'o-', color=BLUE, ms=3.4, markerfacecolor='white', label='boreholes')
ax.plot([], [], 's-', color='#8aa9c4', ms=3.4, markerfacecolor='white', label='TEM sections')
ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.22), ncol=2, handlelength=1.4,
          fontsize=6.8)
panel_label(ax, '(d)', dx=-0.16, dy=1.04)

# ---- (e) boldness sweep ----
ax = fig.add_subplot(gs[1, 2])
ks = sorted(bold['sweep'], key=float)
xs = [float(k) for k in ks]
au = [bold['sweep'][k]['auc'] for k in ks]
lo = [bold['sweep'][k]['lo'] for k in ks]
hi = [bold['sweep'][k]['hi'] for k in ks]
ax.fill_between(xs, lo, hi, color='#dce5ec', zorder=1)
ax.plot(xs, au, 'o-', color=BLUE, lw=1.1, ms=3.6, markerfacecolor='white',
        markeredgewidth=0.9, zorder=2)
ax.axhline(0.70, color=ACC, ls='--', lw=0.9)
ax.text(1, 0.712, 'testability threshold', fontsize=6.6, color=ACC)
ax.set_xlabel(r'resistivity contrast $\Delta\rho$ ($\Omega$ m)')
ax.set_ylabel('AUC, generation count')
ax.set_ylim(0.45, 0.80)
panel_label(ax, '(e)', dx=-0.30, dy=1.04)

save(fig, 'fig09_egebjerg_staged')
