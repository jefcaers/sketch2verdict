# -*- coding: utf-8 -*-
"""Stage 0 — identifiability screen (NICU_PREREGISTRATION.md, frozen).
N=100/class. Seeds per prereg: scene 60000+j, petro 61000+j, offset +1000*class_index.
CLARIFICATION (recorded here, prereg silent on noise seed): noise rng = 62000+j+1000*ci.
10 class pairs x 4 instrument sets: 5-fold CV Fisher-LDA AUC, per-fold standardization,
ridge 1e-6, pure numpy. Outputs: nicu_stage0_features.npz, nicu_stage0_auc.json,
nicu_stage0_matrix.png, RESULTS_nicu_stage0.md (report written separately)."""
import numpy as np, json, itertools
import nicu_samplers as S, nicu_forwards as F

N = 100
CL = S.CLASSES

def build_features():
    X = np.zeros((5, N, 12))
    for ci, c in enumerate(CL):
        for j in range(N):
            s = S.sample(c, 60000 + j + 1000 * ci, 61000 + j + 1000 * ci, h=50.0)
            rng = np.random.default_rng(62000 + j + 1000 * ci)
            g, mm, e = F.add_noise(F.grav(s), F.tmi(s), F.em(s), rng)
            X[ci, j] = F.features(g, mm, e)
        print(c, 'done')
    return X

def lda_auc_cv(XA, XB, idx, k=5, ridge=1e-6, seed=12345):
    """5-fold CV Fisher-LDA AUC on feature subset idx."""
    XA, XB = XA[:, idx], XB[:, idx]
    nA, nB = len(XA), len(XB)
    rng = np.random.default_rng(seed)
    pA, pB = rng.permutation(nA), rng.permutation(nB)
    foldA = np.array_split(pA, k); foldB = np.array_split(pB, k)
    scoresA, scoresB = [], []
    for f in range(k):
        teA, teB = foldA[f], foldB[f]
        trA = np.concatenate([foldA[g] for g in range(k) if g != f])
        trB = np.concatenate([foldB[g] for g in range(k) if g != f])
        Xtr = np.vstack([XA[trA], XB[trB]])
        mu, sd = Xtr.mean(0), Xtr.std(0); sd[sd < 1e-12] = 1.0
        A_tr, B_tr = (XA[trA] - mu) / sd, (XB[trB] - mu) / sd
        A_te, B_te = (XA[teA] - mu) / sd, (XB[teB] - mu) / sd
        Sw = np.cov(A_tr, rowvar=False) * (len(A_tr) - 1) + \
             np.cov(B_tr, rowvar=False) * (len(B_tr) - 1)
        Sw = np.atleast_2d(Sw) / (len(A_tr) + len(B_tr) - 2)
        d = XA.shape[1]
        w = np.linalg.solve(Sw + ridge * np.eye(d), A_tr.mean(0) - B_tr.mean(0))
        scoresA.append(A_te @ w); scoresB.append(B_te @ w)
    sA, sB = np.concatenate(scoresA), np.concatenate(scoresB)
    # AUC = P(score_A > score_B) via rank statistic
    auc = (sA[:, None] > sB[None, :]).mean() + 0.5 * (sA[:, None] == sB[None, :]).mean()
    return float(max(auc, 1 - auc))  # orientation-free

if __name__ == '__main__':
    X = build_features()
    np.savez_compressed('/tmp/nicu/nicu_stage0_features.npz', X=X,
                        classes=CL, fnames=F.FNAMES)
    pairs = list(itertools.combinations(range(5), 2))
    out = {}
    for sname, idx in F.SETS.items():
        M = np.full((5, 5), np.nan)
        for a, b in pairs:
            auc = lda_auc_cv(X[a], X[b], idx)
            M[a, b] = M[b, a] = auc
        out[sname] = {'matrix': [[None if np.isnan(v) else round(v, 3) for v in row] for row in M],
                      'pairs': {f'{CL[a]}-{CL[b]}': round(M[a, b], 3) for a, b in pairs}}
        print(sname, {f'{CL[a]}v{CL[b]}': round(M[a, b], 2) for a, b in pairs})
    meta = dict(N=N, classes=CL, sets={k: list(v) for k, v in F.SETS.items()},
                fnames=F.FNAMES, cv='5-fold, per-fold standardization, ridge 1e-6',
                seeds='scene 60000+j+1000ci, petro 61000+j+1000ci, noise 62000+j+1000ci (clarification)',
                thresholds='AUC>=0.70 testable; <=0.60 weak/undecidable')
    json.dump(dict(meta=meta, auc=out), open('/tmp/nicu/nicu_stage0_auc.json', 'w'), indent=1)
    print('saved nicu_stage0_auc.json')
