# -*- coding: utf-8 -*-
"""Figs 12-14: Ni-Cu Stage-0 matrix, Stage-1 verdicts + rotation, negative control.
Post-A1 numbers. White print-ready; no claims in titles."""
import json, sys
import numpy as np
sys.path.insert(0, '/tmp/figs')
from pubstyle import *

CL = ['H1', 'H2', 'H3', 'H4', 'H5']
LBL = ['H1 sill', 'H2 tube', 'H3 blade', 'H4 funnel', 'H5 staircase']
N = '/tmp/nicu'

# ============================ Fig 12 — Stage-0 matrix ============================
d = json.load(open(f'{N}/nicu_stage0_auc.json'))
sets = ['GRAV', 'MAG', 'EM', 'JOINT']
fig, axg = plt.subplots(2, 2, figsize=(W15, W15 * 0.95))
axs = axg.ravel()
for k, (ax, sname) in enumerate(zip(axs, sets)):
    M = np.array([[np.nan if v is None else v for v in row] for row in d['auc'][sname]['matrix']])
    im = ax.imshow(M, vmin=0.5, vmax=1.0, cmap=SEQ)
    for i in range(5):
        for j in range(5):
            if i == j:
                ax.add_patch(plt.Rectangle((j - .5, i - .5), 1, 1, fc='#ececec', ec='none'))
                continue
            v = M[i, j]
            ax.text(j, i, f'{v:.2f}', ha='center', va='center', fontsize=7.2,
                    color='white' if v > 0.80 else INK)
            if v < 0.70:   # below the pre-registered testability threshold
                ax.add_patch(plt.Rectangle((j - .5, i - .5), 1, 1, fill=False,
                                           ec=ACC, lw=1.3))
    matrix_axes(ax, LBL, ylabels=(k % 2 == 0), rot=32)
    ax.set_title(sname, pad=5)
    panel_label(ax, '(' + 'abcd'[k] + ')', dx=-0.30 if k % 2 == 0 else -0.05, dy=1.06)
fig.subplots_adjust(wspace=0.10, hspace=0.42)
cbar(fig, im, list(axs), 'cross-validated AUC', shrink=0.55)
save(fig, 'fig12_stage0_matrix')

# ==================== Fig 13 — Stage-1 verdicts + truth rotation ====================
v = json.load(open(f'{N}/nicu_stage1_verdicts.json'))
rot = json.load(open(f'{N}/nicu_rotation.json'))
A = v['alpha']
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(W2, 2.9), gridspec_kw=dict(width_ratios=[1.15, 1]))
fig.subplots_adjust(wspace=0.50)

x = np.arange(5); w = 0.34
psd = np.array([v['verdicts'][c]['p_sd'] for c in CL])
pod = np.array([v['verdicts'][c]['p_od'] for c in CL])
fal = [v['verdicts'][c]['falsified'] for c in CL]
b1 = ax1.bar(x - w/2, psd, w, color=BLUE, edgecolor=INK, linewidth=0.5, label='$p$ (SD)')
b2 = ax1.bar(x + w/2, pod, w, color='#b9cfe0', edgecolor=INK, linewidth=0.5, label='$p$ (OD)')
for i, f in enumerate(fal):          # hatch = falsified (redundant with the text label)
    if f:
        b1[i].set_hatch('////'); b2[i].set_hatch('////')
ax1.axhline(A, color=ACC, ls='--', lw=0.9)
ax1.text(-0.42, A * 1.45, r'$\alpha = 0.025$', fontsize=7, color=ACC, ha='left')
ax1.set_yscale('log'); ax1.set_ylim(0.005, 3.4)
ax1.set_xticks(x); ax1.set_xticklabels(LBL, rotation=25, ha='right')
ax1.set_ylabel(r'empirical $p$  ($N = 120$)')
for i, f in enumerate(fal):
    ax1.text(i, 1.25, 'falsified' if f else 'survives', ha='center', fontsize=6.8,
             color=ACC if f else INK)
ax1.legend(loc='lower left', bbox_to_anchor=(0.0, 1.02), ncol=2, handlelength=1.2,
           columnspacing=1.2, borderaxespad=0.0)
ax1.spines['top'].set_visible(False); ax1.spines['right'].set_visible(False)
panel_label(ax1, '(a)', dx=-0.16)

M = np.zeros((5, 5))
for r in rot['runs']:
    ti = CL.index(r['truth'])
    for ci, c in enumerate(CL):
        M[ti, ci] += 0 if r['falsified'][c] else 1
M /= 5.0
im = ax2.imshow(M, cmap=SEQ, vmin=0, vmax=1)
for i in range(5):
    for j in range(5):
        ax2.text(j, i, f'{M[i,j]:.1f}', ha='center', va='center', fontsize=6.8,
                 color='white' if M[i, j] > 0.55 else INK)
    ax2.add_patch(plt.Rectangle((i - .5, i - .5), 1, 1, fill=False, ec=ACC, lw=1.4))
matrix_axes(ax2, LBL, xlab='hypothesis tested', ylab='truth class', rot=32)
ax2.yaxis.labelpad = 6
cbar(fig, im, ax2, 'fraction surviving', shrink=0.9)
panel_label(ax2, '(b)', dx=-0.30)
save(fig, 'fig13_stage1_rotation')

# ======================== Fig 14 — negative control ========================
d = json.load(open(f'{N}/nicu_negative_control.json'))
P = np.array([[min(r['p'][c]) for c in CL] for r in d['runs']])
surv = np.array([[not r['falsified'][c] for c in CL] for r in d['runs']])
fig, ax = plt.subplots(figsize=(W15, 2.2))
im = ax.imshow(P, cmap=SEQ_W.reversed(), vmin=0, vmax=0.10)
for i in range(5):
    for j in range(5):
        ax.text(j, i, f'{P[i,j]:.3f}', ha='center', va='center', fontsize=6.8,
                color=INK if P[i, j] > 0.03 else 'white')
        if surv[i, j]:
            ax.add_patch(plt.Rectangle((j - .5, i - .5), 1, 1, fill=False, ec=ACC, lw=1.4))
ax.set_xticks(range(5)); ax.set_xticklabels(LBL, rotation=25, ha='right')
ax.set_yticks(range(5)); ax.set_yticklabels([f"seed {r['scene_seed']}" for r in d['runs']])
ax.set_xlabel('hypothesis tested')
for s in ax.spines.values():
    s.set_visible(True); s.set_linewidth(0.7)
ax.tick_params(length=0)
cbar(fig, im, ax, r'min($p_{\mathrm{SD}}$, $p_{\mathrm{OD}}$)', shrink=0.9)
save(fig, 'fig14_negative_control')
