# -*- coding: utf-8 -*-
"""Stage-0 distinguishability matrices: 5-fold cross-validated Fisher-LDA AUC for all 15 hypothesis
pairs x 2 instruments (pre-registered method). Pure numpy — deterministic. Saves stage0_auc.json +
stage0_matrix.png. Usage: python stage0_auc.py [tag] (default main)"""
import numpy as np, json, os, sys, itertools
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from staged_sampler import HYPS

HERE = os.path.dirname(os.path.abspath(__file__))
TAG = sys.argv[1] if len(sys.argv) > 1 else 'main'
Z = np.load(os.path.join(HERE, f'stage0_features_{TAG}.npz'))


def auc_rank(scores, y):
    """AUC via Mann-Whitney rank statistic."""
    r = np.argsort(np.argsort(scores)) + 1.0
    n1 = y.sum(); n0 = len(y) - n1
    if n1 == 0 or n0 == 0:
        return 0.5
    return float((r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n0 * n1))


def lda_auc_cv(X0, X1, folds=5, seed=0):
    """5-fold CV Fisher-LDA AUC. Train-fold median imputation + standardization; shrinkage-regularized
    pooled covariance. Returns AUC folded to [0.5, 1] (direction-free separability)."""
    X = np.vstack([X0, X1]); y = np.r_[np.zeros(len(X0)), np.ones(len(X1))]
    rng = np.random.default_rng(seed)
    idx = rng.permutation(len(X))
    X, y = X[idx], y[idx]
    scores = np.empty(len(X)); fold = np.arange(len(X)) % folds
    for f in range(folds):
        tr, te = fold != f, fold == f
        Xtr = X[tr].copy(); Xte = X[te].copy()
        med = np.nanmedian(Xtr, axis=0); med = np.where(np.isfinite(med), med, 0.0)
        for A in (Xtr, Xte):
            ii = ~np.isfinite(A)
            A[ii] = np.broadcast_to(med, A.shape)[ii]
        mu = Xtr.mean(0); sd = Xtr.std(0) + 1e-9
        Xtr = (Xtr - mu) / sd; Xte = (Xte - mu) / sd
        m0 = Xtr[y[tr] == 0].mean(0); m1 = Xtr[y[tr] == 1].mean(0)
        C = np.cov(Xtr.T) + 0.1 * np.eye(Xtr.shape[1])
        w = np.linalg.solve(C, m1 - m0)
        scores[te] = Xte @ w
    a = auc_rank(scores, y)
    return max(a, 1 - a)


pairs = list(itertools.combinations(HYPS, 2))
res = {'B': {}, 'T': {}}
for inst in ('B', 'T'):
    for h1, h2 in pairs:
        res[inst][f'{h1}|{h2}'] = lda_auc_cv(Z[f'{h1}_{inst}'], Z[f'{h2}_{inst}'])

# ---- report ----
print(f"Stage-0 distinguishability (5-fold CV Fisher-LDA AUC), tag={TAG}, N={len(Z[HYPS[0]+'_B'])}/hyp")
print(f"{'pair':14s} {'boreholes':>10s} {'TEM':>8s}")
for h1, h2 in pairs:
    k = f'{h1}|{h2}'
    print(f"{h1:>4s} vs {h2:<5s} {res['B'][k]:10.2f} {res['T'][k]:8.2f}")

# ---- matrix figure ----
fig, axes = plt.subplots(1, 2, figsize=(12.5, 5.4))
for ax, inst, ttl in zip(axes, ('B', 'T'), ('Instrument A — boreholes (1,263 wells, censored)',
                                            'Instrument B — TEM sections (3 lines, deep-reaching)')):
    M = np.full((6, 6), np.nan)
    for (h1, h2) in pairs:
        i, j = HYPS.index(h1), HYPS.index(h2)
        M[i, j] = M[j, i] = res[inst][f'{h1}|{h2}']
    im = ax.imshow(M, vmin=0.5, vmax=1.0, cmap='YlOrRd')
    ax.set_xticks(range(6)); ax.set_xticklabels(HYPS); ax.set_yticks(range(6)); ax.set_yticklabels(HYPS)
    for i in range(6):
        for j in range(6):
            if i != j and np.isfinite(M[i, j]):
                strong = M[i, j] >= 0.70
                ax.text(j, i, f"{M[i,j]:.2f}", ha='center', va='center', fontsize=9,
                        fontweight='bold' if strong else 'normal',
                        color='white' if M[i, j] > 0.85 else 'black')
    ax.set_title(ttl, fontsize=9.5)
fig.colorbar(im, ax=axes, fraction=0.025, pad=0.02, label='cross-validated AUC (0.5 = indistinguishable)')
fig.suptitle('STAGE 0 — distinguishability screen (prior-predictive only; no real data consumed)\n'
             'AUC ≥ 0.70 = testable pair for that instrument; ≈ 0.50 = zero excess empirical content', fontsize=10)
fig.savefig(os.path.join(HERE, f'stage0_matrix_{TAG}.png'), dpi=130, bbox_inches='tight')
json.dump({'tag': TAG, 'N': int(len(Z[HYPS[0] + '_B'])), 'auc': res},
          open(os.path.join(HERE, f'stage0_auc_{TAG}.json'), 'w'), indent=2)
print(f"\nsaved stage0_auc_{TAG}.json + stage0_matrix_{TAG}.png")
