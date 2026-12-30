# -*- coding: utf-8 -*-
"""R6a — Stage 2 undecidability certificate: repeat-CV Fisher-LDA AUC with CIs (20 random fold splits)
for the screened-blind pairs, both instruments, from the Stage-0 main ensembles. Reference contrasts
(powered pairs) included for scale."""
import numpy as np, json, os

HERE = os.path.dirname(os.path.abspath(__file__))
Z = np.load(os.path.join(HERE, 'stage0_features_main.npz'))


def auc_rank(scores, y):
    r = np.argsort(np.argsort(scores)) + 1.0
    n1 = y.sum(); n0 = len(y) - n1
    return float((r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n0 * n1)) if n0 and n1 else 0.5


def lda_auc_cv(X0, X1, folds=5, seed=0):
    X = np.vstack([X0, X1]); y = np.r_[np.zeros(len(X0)), np.ones(len(X1))]
    idx = np.random.default_rng(seed).permutation(len(X)); X, y = X[idx], y[idx]
    scores = np.empty(len(X)); fold = np.arange(len(X)) % folds
    for f in range(folds):
        tr, te = fold != f, fold == f
        Xtr = X[tr].copy(); Xte = X[te].copy()
        med = np.nanmedian(Xtr, axis=0); med = np.where(np.isfinite(med), med, 0.0)
        for A in (Xtr, Xte):
            ii = ~np.isfinite(A); A[ii] = np.broadcast_to(med, A.shape)[ii]
        mu = Xtr.mean(0); sd = Xtr.std(0) + 1e-9
        Xtr = (Xtr - mu) / sd; Xte = (Xte - mu) / sd
        m0 = Xtr[y[tr] == 0].mean(0); m1 = Xtr[y[tr] == 1].mean(0)
        w = np.linalg.solve(np.cov(Xtr.T) + 0.1 * np.eye(Xtr.shape[1]), m1 - m0)
        scores[te] = Xte @ w
    a = auc_rank(scores, y)
    return max(a, 1 - a)


def auc_ci(h1, h2, inst, reps=20):
    vals = [lda_auc_cv(Z[f'{h1}_{inst}'], Z[f'{h2}_{inst}'], seed=s) for s in range(reps)]
    return float(np.mean(vals)), float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))


PAIRS = {'blind': [('H1w', 'H2'), ('H2', 'H3'), ('H3', 'H4')],
         'reference': [('H2', 'H5'), ('H1s', 'H2')]}
out = {}
print("Stage-2 undecidability certificate (repeat-CV AUC, mean [95% CI]):")
for grp, pl in PAIRS.items():
    for h1, h2 in pl:
        b = auc_ci(h1, h2, 'B'); t = auc_ci(h1, h2, 'T')
        out[f'{h1}|{h2}'] = dict(group=grp, boreholes=b, tem=t)
        print(f"  [{grp:9s}] {h1} vs {h2}:  boreholes {b[0]:.2f} [{b[1]:.2f},{b[2]:.2f}]   "
              f"TEM {t[0]:.2f} [{t[1]:.2f},{t[2]:.2f}]")
json.dump(out, open(os.path.join(HERE, 'stage2_certificate.json'), 'w'), indent=2)
print("saved stage2_certificate.json")
