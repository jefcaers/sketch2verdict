# -*- coding: utf-8 -*-
"""R5 — Stage 1, Instrument B (TEM sections). Kernel SD/OD vs the digitized sections for all six
hypotheses, with the pre-registered three-channel distance: EMD(base-of-fill), EMD(window counts),
L1(per-line valley counts). N=100, psand=0.25, blur 25 m."""
import numpy as np, os, sys, json, time

N = int(sys.argv[1]) if len(sys.argv) > 1 else 100
os.environ['INFILL_PSAND'] = '0.25'
import tem_section_verdict as SV
import build_main as BM
from staged_sampler import build_scene_staged, HYPS
from valley_sampler import _polyline_dist

HERE = os.path.dirname(os.path.abspath(__file__))
FEAT = SV.FEAT


def line_counts_model(scene):
    out = []
    for ln in ['a', 'b', 'c']:
        f = FEAT[ln]; E = float(f['east']); north = np.array(f['north']); terr = np.array(f['terrain'], float)
        good = np.isfinite(terr)
        zpq = np.where(good, terr, np.nan) - scene.pqd(np.full(len(north), E), north)
        base = zpq.copy()
        for v in scene.valleys:
            d = _polyline_dist(np.full(len(north), E), north, v['pts'])
            base = np.where(d <= v['hw'], np.minimum(base, zpq - v['depth']), base)
        out.append(_count_runs(good & (base < -20), north))
    return np.array(out, float)


def _count_runs(inc, north):
    sp = north[1] - north[0]; minlen = max(int(300 / sp), 1)
    cnt = 0; run = 0
    for b in inc:
        if b:
            run += 1
        else:
            if run >= minlen: cnt += 1
            run = 0
    if run >= minlen: cnt += 1
    return cnt


def line_counts_observed():
    out = []
    for ln in ['a', 'b', 'c']:
        f = FEAT[ln]; north = np.array(f['north']); base = np.array(f['base'], float)
        inc = np.isfinite(base) & (base < -20)
        out.append(_count_runs(inc, north))
    return np.array(out, float)


def dist3(A, B):
    return np.array([BM.emd(A[0], B[0]), BM.emd(A[1].astype(float), B[1].astype(float)),
                     float(np.mean(np.abs(A[2] - B[2])))])


obs_bw = SV.observed_channels()
obs = (obs_bw[0], obs_bw[1], line_counts_observed())
print(f"R5 TEM falsification: N={N}; observed per-line valley counts {obs[2].astype(int).tolist()}")

t0 = time.time(); res = {}
for h in HYPS:
    ch = []
    for j in range(N):
        sc = build_scene_staged(h, 40000 + j)
        rf = SV.draw_res(np.random.default_rng(9000 + j))
        mc = SV.model_channels(sc, rf)
        ch.append((np.asarray(mc[0]), np.asarray(mc[1]), line_counts_model(sc)))
    allc = ch + [obs]; n = N + 1; oi = N
    D3 = np.zeros((3, n, n))
    for a in range(n):
        for b in range(a + 1, n):
            dv = dist3(allc[a], allc[b]); D3[:, a, b] = dv; D3[:, b, a] = dv
    Dj = np.zeros((n, n)); chan_p = {}
    for ci, nm in enumerate(['base', 'window', 'counts']):
        Dc = D3[ci]; med = np.median(Dc[:N, :N][np.triu_indices(N, 1)]) + 1e-9
        Dj += Dc / med
        r = BM.sd_od_from_D(Dc, oi); chan_p[nm] = dict(p_sd=float(r['p_sd']), p_od=float(r['p_od']))
    rj = BM.sd_od_from_D(Dj, oi)
    v = "FALSIFIED" if (rj['p_sd'] < 0.025 or rj['p_od'] < 0.025) else "survives"
    mcnt = np.mean([c[2] for c in ch], axis=0)
    res[h] = dict(p_sd=float(rj['p_sd']), p_od=float(rj['p_od']), verdict=v, channels=chan_p,
                  mean_counts=[float(x) for x in mcnt])
    print(f"  {h:4s}: p_SD={rj['p_sd']:.3f} p_OD={rj['p_od']:.3f} -> {v:9s}  "
          f"mean counts/line {np.round(mcnt,1).tolist()} (obs {obs[2].astype(int).tolist()})  "
          f"per-ch p_SD {{{','.join(f'{k}:{d['p_sd']:.3f}' for k,d in chan_p.items())}}}  [{time.time()-t0:.0f}s]", flush=True)

json.dump({'N': N, 'obs_counts': obs[2].tolist(), 'results': res},
          open(os.path.join(HERE, 'stage1_tem.json'), 'w'), indent=2)
print("saved stage1_tem.json")
