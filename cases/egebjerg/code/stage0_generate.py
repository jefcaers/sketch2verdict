# -*- coding: utf-8 -*-
"""R1+R2 — Stage 0 ensemble generation. For each of the 6 pre-registered hypotheses x N realizations,
compute BOTH instrument feature vectors (boreholes at real well locations; TEM-section channels at the
3 transects + per-line valley counts). Prior-predictive only. Saves stage0_features.npz.
Usage: python stage0_generate.py [N] [psand] [blur] [tag]   (defaults 100, 0.25, 5.0, main)"""
import numpy as np, os, sys, time

N = int(sys.argv[1]) if len(sys.argv) > 1 else 100
PSAND = sys.argv[2] if len(sys.argv) > 2 else '0.25'
BLUR = float(sys.argv[3]) if len(sys.argv) > 3 else 5.0
TAG = sys.argv[4] if len(sys.argv) > 4 else 'main'
os.environ['INFILL_PSAND'] = PSAND

from staged_sampler import build_scene_staged, HYPS
import build_main as BM
import tem_section_verdict as SV
from valley_sampler import _polyline_dist

SV.BLUR_SIG = BLUR
HERE = os.path.dirname(os.path.abspath(__file__))

print(f"Stage-0 generation: N={N} psand={PSAND} blur={BLUR*5:.0f}m tag={TAG}")
wells, logs = BM.load_observed()
obs_sum = [BM.summarize(BM.observed_column(w, logs), w['dd']) for w in wells]
deepmask = np.array([s['deep'] for s in obs_sum])
print(f"  {len(wells)} wells, {deepmask.sum()} deep")
FEAT = SV.FEAT

# Amendment A1: quadrant assignment of the deep wells (split E 555000 / N 6199000)
_dx = np.array([w['x'] for w in wells])[deepmask]; _dy = np.array([w['y'] for w in wells])[deepmask]
QUAD = [(_dx < 555000) & (_dy >= 6199000), (_dx >= 555000) & (_dy >= 6199000),
        (_dx < 555000) & (_dy < 6199000), (_dx >= 555000) & (_dy < 6199000)]   # NW, NE, SW, SE
print(f"  quadrant deep-well counts NW/NE/SW/SE: {[int(q.sum()) for q in QUAD]}")


def line_counts(scene):
    """per-line valley counts, same rule as the observed extraction: base < -20 m elev, run >= 300 m."""
    out = []
    for ln in ['a', 'b', 'c']:
        f = FEAT[ln]; E = float(f['east']); north = np.array(f['north']); terr = np.array(f['terrain'], float)
        good = np.isfinite(terr)
        zpq = np.where(good, terr, np.nan) - scene.pqd(np.full(len(north), E), north)
        base = zpq.copy()
        for v in scene.valleys:
            d = _polyline_dist(np.full(len(north), E), north, v['pts'])
            base = np.where(d <= v['hw'], np.minimum(base, zpq - v['depth']), base)
        inc = good & (base < -20)
        sp = north[1] - north[0]; minlen = max(int(300 / sp), 1)
        cnt = 0; run = 0
        for b in inc:
            if b:
                run += 1
            else:
                if run >= minlen: cnt += 1
                run = 0
        if run >= minlen: cnt += 1
        out.append(cnt)
    return out


def bore_feats(ch):
    dtb = ch['dtb']; mot = ch['motif']; hit = ch['hit']
    q = lambda a, p: float(np.percentile(a, p)) if len(a) else np.nan
    base = [float(hit.mean()), q(dtb, 50), q(dtb, 25), q(dtb, 75),
            float((mot > 0).mean()) if len(mot) else np.nan,
            float(mot.mean()) if len(mot) else np.nan]
    # A1: quadrant-wise deep-well hit rates (spatial pattern)
    base += [float(hit[qm].mean()) if qm.sum() else np.nan for qm in QUAD]
    return base


def tem_feats(mc, counts):
    base, win = np.asarray(mc[0]), np.asarray(mc[1])
    return [float(np.median(base)), float(np.percentile(base, 10)), float(np.percentile(base, 25)),
            float(np.mean(win > 0)), float(np.mean(win))] + [float(c) for c in counts]


t0 = time.time()
out = {}
for h in HYPS:
    B, T = [], []
    for j in range(N):
        sc = build_scene_staged(h, 40000 + j)
        sm = BM.forward_realization(sc, wells, 90000 + j)
        B.append(bore_feats(BM.channels(sm, deepmask)))
        rf = SV.draw_res(np.random.default_rng(9000 + j))
        T.append(tem_feats(SV.model_channels(sc, rf), line_counts(sc)))
        if (j + 1) % 20 == 0:
            print(f"  {h} {j+1}/{N}  [{time.time()-t0:.0f}s]", flush=True)
    out[f'{h}_B'] = np.array(B, float); out[f'{h}_T'] = np.array(T, float)
    print(f"{h} done [{time.time()-t0:.0f}s]", flush=True)

np.savez(os.path.join(HERE, f'stage0_features_{TAG}.npz'), **out)
print(f"saved stage0_features_{TAG}.npz  ({time.time()-t0:.0f}s total)")
