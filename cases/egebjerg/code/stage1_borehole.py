# -*- coding: utf-8 -*-
"""R4 — Stage 1, Instrument A (boreholes). Kernel SD/OD vs the real wells for all six pre-registered
hypotheses, at psand {0.15, 0.25, 0.40} (verdicts on borderline axes count only if they hold across
all three). Geometry+motif joint channels (hit, dtb, motif) as in the calibrated borehole rung.
Scene seeds shared across psand (paired: geometry fixed, fill varies). N=120."""
import numpy as np, os, sys, json, time

N = int(sys.argv[1]) if len(sys.argv) > 1 else 120
os.environ['INFILL_PSAND'] = '0.25'
import build_main as BM
from staged_sampler import build_scene_staged, HYPS

HERE = os.path.dirname(os.path.abspath(__file__))
wells, logs = BM.load_observed()
obs_sum = [BM.summarize(BM.observed_column(w, logs), w['dd']) for w in wells]
deepmask = np.array([s['deep'] for s in obs_sum])
obs_ch = BM.channels(obs_sum, deepmask)
print(f"R4 borehole falsification: {len(wells)} wells ({deepmask.sum()} deep), N={N}, alpha=0.025")

NAMES = ['hit', 'dtb', 'sand', 'ntrans', 'motif']; JOINT = {'hit', 'dtb', 'motif'}
t0 = time.time(); out = {}
for ps in ['0.15', '0.25', '0.40']:
    os.environ['INFILL_PSAND'] = ps
    out[ps] = {}
    for h in HYPS:
        chs = [BM.channels(BM.forward_realization(build_scene_staged(h, 40000 + j), wells, 90000 + j),
                           deepmask) for j in range(N)]
        allc = chs + [obs_ch]; n = N + 1; oi = N
        Dch = np.zeros((5, n, n))
        for a in range(n):
            for b in range(a + 1, n):
                dv = BM.dist(allc[a], allc[b]); Dch[:, a, b] = dv; Dch[:, b, a] = dv
        Dj = np.zeros((n, n)); chan_p = {}
        for ci, nm in enumerate(NAMES):
            Dc = Dch[ci]
            med = np.median(Dc[:N, :N][np.triu_indices(N, 1)]) + 1e-9
            if nm in JOINT:
                Dj += Dc / med
            r = BM.sd_od_from_D(Dc, oi); chan_p[nm] = dict(p_sd=r['p_sd'], p_od=r['p_od'])
        rj = BM.sd_od_from_D(Dj, oi)
        v = "FALSIFIED" if (rj['p_sd'] < 0.025 or rj['p_od'] < 0.025) else "survives"
        out[ps][h] = dict(p_sd=float(rj['p_sd']), p_od=float(rj['p_od']), verdict=v,
                          channels={k: {kk: float(vv) for kk, vv in d.items()} for k, d in chan_p.items()})
        print(f"  psand {ps}  {h:4s}: p_SD={rj['p_sd']:.3f} p_OD={rj['p_od']:.3f} -> {v}   "
              f"[{time.time()-t0:.0f}s]", flush=True)

json.dump({'N': N, 'results': out}, open(os.path.join(HERE, 'stage1_borehole.json'), 'w'), indent=2)
print("\n== verdict-across-psand summary ==")
for h in HYPS:
    vs = [out[ps][h]['verdict'] for ps in ['0.15', '0.25', '0.40']]
    robust = 'ROBUST' if len(set(vs)) == 1 else 'FLIPS'
    print(f"  {h:4s}: {vs}  -> {robust}")
print("saved stage1_borehole.json")
