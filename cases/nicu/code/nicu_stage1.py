# -*- coding: utf-8 -*-
"""Stage 1 (primary sealed-truth run) + Stage 2 truth rotation — per NICU_PREREGISTRATION.md.

Stage 1: kernel SD/OD (identical machinery to Egebjerg build_main.sd_od_from_D), Euclidean
distance on standardized 12-feature vectors, alpha = 0.025, N = 120/class (floor 1/121 = 0.008).
Truth data from truth_card_SEALED.json at h = 25 m (two-fidelity rule), same forwards + noise.

CLARIFICATIONS recorded (prereg silent; no operator/channel/threshold change):
  Stage-1 prior seeds: scene 70000+j+1000*ci, petro 71000+j+1000*ci, noise 72000+j+1000*ci.
  Truth noise seeds: 90000 + scene_seed (primary: 90777).
  Standardization for D: mean/std of the PRIOR ensemble only (obs not used in scaling).

Stage 2 rotation: 25 truths (5 classes x scene seeds 777,1777,2777,3777,4777; petro = scene+1),
each tested against all 5 prior ensembles (reused) -> 25x5 p-table -> type-I/II at alpha."""
import numpy as np, json
import nicu_samplers as S, nicu_forwards as F

ALPHA = 0.025
N = 120
CL = S.CLASSES

# ---- kernel SD/OD (verbatim from Egebjerg build_main.py) ----
def mds_coords(D):
    n = D.shape[0]; J = np.eye(n) - np.ones((n, n)) / n
    B = -0.5 * J @ (D**2) @ J
    w, V = np.linalg.eigh(B)
    order = np.argsort(w)[::-1]; w = w[order]; V = V[:, order]
    w = np.clip(w, 0, None)
    return V * np.sqrt(w + 1e-12), w

def sd_od_from_D(D, obs_idx, var_keep=0.9):
    Y, w = mds_coords(D)
    pos = w > 1e-9; Yp = Y[:, pos]; wv = w[pos]
    cum = np.cumsum(wv) / np.sum(wv)
    k = max(int(np.argmax(cum >= var_keep) + 1), 2); k = min(k, Yp.shape[1])
    pri = np.ones(D.shape[0], bool); pri[obs_idx] = False
    T = Yp[:, :k]; mu = T[pri].mean(0)
    C = np.cov(T[pri].T) + 1e-6 * np.eye(k); Ci = np.linalg.inv(C)
    d = T - mu; SD = np.sqrt(np.einsum('ij,jk,ik->i', d, Ci, d))
    OD = np.sqrt(np.sum(Yp[:, k:]**2, axis=1)) if Yp.shape[1] > k else np.zeros(D.shape[0])
    n_pri = pri.sum()
    return dict(k=int(k),
                p_sd=float((np.sum(SD[pri] >= SD[obs_idx]) + 1) / (n_pri + 1)),
                p_od=float((np.sum(OD[pri] >= OD[obs_idx]) + 1) / (n_pri + 1)))

# ---- data generation ----
def realize(cls, ss, ps, ns, h):
    s = S.sample(cls, ss, ps, h=h)
    rng = np.random.default_rng(ns)
    g, mm, e = F.add_noise(F.grav(s), F.tmi(s), F.em(s), rng)
    return F.features(g, mm, e)

def prior_ensembles():
    X = np.zeros((5, N, 12))
    for ci, c in enumerate(CL):
        for j in range(N):
            X[ci, j] = realize(c, 70000 + j + 1000 * ci, 71000 + j + 1000 * ci,
                               72000 + j + 1000 * ci, 50.0)
        print('prior', c, 'done')
    return X

def test_truth(fobs, X):
    """p_sd/p_od of one observed feature vector against each class ensemble."""
    out = {}
    for ci, c in enumerate(CL):
        E = X[ci]
        mu, sd = E.mean(0), E.std(0); sd[sd < 1e-12] = 1.0
        Z = np.vstack([(E - mu) / sd, (fobs - mu) / sd])
        D = np.sqrt(((Z[:, None, :] - Z[None, :, :])**2).sum(-1))
        r = sd_od_from_D(D, N)
        r['falsified'] = bool(r['p_sd'] < ALPHA or r['p_od'] < ALPHA)
        out[c] = r
    return out

if __name__ == '__main__':
    X = prior_ensembles()
    np.savez_compressed('/tmp/nicu/nicu_stage1_features.npz', X=X, classes=CL, fnames=F.FNAMES)

    # ---- Stage 1: primary sealed truth (verdicts recorded before card is "opened") ----
    card = json.load(open('/tmp/nicu/truth_card_SEALED.json'))
    tcls = card['truth_class'].split('_')[0]   # card stores 'H5_staircase_dyke'
    fobs = realize(tcls, card['scene_seed'], card['petro_seed'],
                   90000 + card['scene_seed'], 25.0)
    primary = test_truth(fobs, X)
    json.dump(dict(alpha=ALPHA, N=N, verdicts={c: {k: v for k, v in r.items()}
              for c, r in primary.items()}),
              open('/tmp/nicu/nicu_stage1_verdicts.json', 'w'), indent=1)
    print('\n=== STAGE 1 (primary truth, card sealed) ===')
    for c, r in primary.items():
        print(f"  {c}: p_sd={r['p_sd']:.3f} p_od={r['p_od']:.3f} k={r['k']} -> "
              + ('FALSIFIED' if r['falsified'] else 'survives'))

    # ---- Stage 2: truth rotation ----
    rot = []
    for tci, tc in enumerate(CL):
        for ss in [777, 1777, 2777, 3777, 4777]:
            fo = realize(tc, ss, ss + 1, 90000 + ss + 100000 * tci, 25.0)
            res = test_truth(fo, X)
            rot.append(dict(truth=tc, scene_seed=ss,
                            p={c: [res[c]['p_sd'], res[c]['p_od']] for c in CL},
                            falsified={c: res[c]['falsified'] for c in CL}))
        print('rotation', tc, 'done')
    # error rates
    t1 = np.mean([r['falsified'][r['truth']] for r in rot])                      # true class rejected
    t2 = np.mean([[r['falsified'][c] for c in CL if c != r['truth']] for r in rot])
    t2 = 1.0 - float(np.mean(np.concatenate([[r['falsified'][c] for c in CL if c != r['truth']] for r in rot])))
    json.dump(dict(alpha=ALPHA, N=N, runs=rot,
                   type_I=float(t1), type_II=float(t2),
                   note='type_I = P(true class falsified); type_II = P(wrong class survives)'),
              open('/tmp/nicu/nicu_rotation.json', 'w'), indent=1)
    print(f'\n=== ROTATION === type-I {t1:.3f}  type-II {t2:.3f}')
