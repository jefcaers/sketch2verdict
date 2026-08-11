# -*- coding: utf-8 -*-
"""nicu_stage1_verdicts.png — (a) primary sealed-truth p-values; (b) rotation survival matrix."""
import json, numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

CL = ['H1', 'H2', 'H3', 'H4', 'H5']
LBL = ['H1 sill', 'H2 tube', 'H3 blade', 'H4 funnel', 'H5 staircase']
v = json.load(open('/tmp/nicu/nicu_stage1_verdicts.json'))
rot = json.load(open('/tmp/nicu/nicu_rotation.json'))
A = v['alpha']

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 4.8), width_ratios=[1.1, 1])

# (a) primary run
x = np.arange(5); w = 0.36
psd = [v['verdicts'][c]['p_sd'] for c in CL]; pod = [v['verdicts'][c]['p_od'] for c in CL]
fal = [v['verdicts'][c]['falsified'] for c in CL]
ax1.bar(x - w/2, psd, w, label='p (SD)', color=['#a34434' if f else '#4a7c59' for f in fal])
ax1.bar(x + w/2, pod, w, label='p (OD)', color=['#d98a6a' if f else '#8fbf9f' for f in fal])
ax1.axhline(A, color='k', ls='--', lw=1); ax1.text(4.45, A * 1.15, f'α = {A}', fontsize=9)
ax1.set_yscale('log'); ax1.set_ylim(0.005, 1.2)
ax1.set_xticks(x); ax1.set_xticklabels(LBL, fontsize=9)
for i, f in enumerate(fal):
    ax1.text(i, 1.0, 'FALSIFIED' if f else 'survives', ha='center', fontsize=8,
             fontweight='bold', color='#a34434' if f else '#4a7c59')
ax1.set_ylabel('empirical p  (N = 120)')
ax1.set_title('(a) Stage 1 — primary run, truth card SEALED at test time', fontsize=10)
ax1.legend(fontsize=8, loc='lower right')

# (b) rotation survival matrix
M = np.zeros((5, 5))
for r in rot['runs']:
    ti = CL.index(r['truth'])
    for ci, c in enumerate(CL):
        M[ti, ci] += 0 if r['falsified'][c] else 1
M /= 5.0
im = ax2.imshow(M, cmap='RdYlGn', vmin=0, vmax=1)
for i in range(5):
    for j in range(5):
        ax2.text(j, i, f'{M[i,j]:.1f}', ha='center', va='center', fontsize=9,
                 fontweight='bold' if i == j else 'normal')
    ax2.add_patch(plt.Rectangle((i - .5, i - .5), 1, 1, fill=False, ec='k', lw=2))
ax2.set_xticks(range(5)); ax2.set_yticks(range(5))
ax2.set_xticklabels(LBL, rotation=35, ha='right', fontsize=8)
ax2.set_yticklabels(LBL, fontsize=8)
ax2.set_xlabel('hypothesis tested'); ax2.set_ylabel('TRUTH class')
ax2.set_title(f'(b) Truth rotation (5×5 seeds): survival fraction\n'
              f'type-I = {rot["type_I"]:.2f}   type-II = {rot["type_II"]:.2f}   (α = {A})',
              fontsize=10)
fig.colorbar(im, ax=ax2, shrink=0.8, label='fraction surviving')
fig.suptitle('Ni-Cu synthetic — Stage 1 falsification + measured error rates', fontsize=11)
fig.tight_layout()
fig.savefig('/tmp/nicu/nicu_stage1_verdicts.png', dpi=160, bbox_inches='tight')
print('saved')
