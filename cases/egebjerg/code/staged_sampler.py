# -*- coding: utf-8 -*-
"""Staged-workflow sampler: the six pre-registered hypotheses (PREREGISTRATION.md) on the v1-vintage
grammar with calibrated auxiliaries. H1s/H2/H3/H4 follow valley_sampler.build_scene logic exactly;
H1w = H2 layout with all generations relabelled 1; H5 = H2 with deep incision U(180,320).
Motif template span 0-340 m for ALL hypotheses (accommodates H5)."""
import numpy as np
from valley_sampler import Scene, _bed_stack, _valley_motif, _centreline, GEN_AZ

HYPS = ['H1s', 'H1w', 'H2', 'H3', 'H4', 'H5']


def build_scene_staged(hypo, seed):
    rng = np.random.default_rng(seed)
    # calibrated pre-Q depth prior (terrain-relative), as v1
    pqd_mu = rng.uniform(28, 48)
    pqd_amp = (rng.uniform(4, 12), rng.uniform(4, 12))
    pqd_ph = (rng.uniform(0, 6.28), rng.uniform(0, 6.28))
    cover = _bed_stack(rng, 120.0, -20.0)

    deep = hypo == 'H5'
    dlo, dhi = (180.0, 320.0) if deep else (50.0, 180.0)

    if hypo == 'H1s':
        gens = [1]; az = {1: rng.uniform(0, 180)}
    else:
        gens = [1, 2, 3, 4]; az = dict(GEN_AZ)

    valleys = []
    for g in gens:
        nv = rng.integers(2, 4) if hypo == 'H1s' else rng.integers(1, 3)
        for _ in range(nv):
            pts = _centreline(rng, az[g])
            hw = rng.uniform(250, 1250)
            depth = rng.uniform(dlo, dhi)
            gl = 1 if hypo in ('H1s', 'H1w') else g       # H1w: H2 layout, single-generation label
            valleys.append(dict(g=gl, pts=pts, hw=hw, depth=depth))
    if hypo == 'H3' and valleys:
        key = lambda v: np.mean([p[0] for p in v['pts']]) + np.mean([p[1] for p in v['pts']])
        sw = min(valleys, key=key); valleys = [v for v in valleys if v is not sw]
    if hypo == 'H4' and valleys:
        v = valleys[rng.integers(len(valleys))]
        if rng.random() < 0.5:
            v['pts'] = v['pts'][:3]
    motifs = {g: _valley_motif(rng, 0.0, 340.0) for g in set(v['g'] for v in valleys)}
    for g in set(v['g'] for v in valleys) | {1}:
        motifs.setdefault(g, _valley_motif(rng, 0.0, 340.0))
    return Scene(rng, valleys, pqd_mu, pqd_amp, pqd_ph, cover, motifs)


if __name__ == "__main__":
    for h in HYPS:
        sc = build_scene_staged(h, 1)
        gsets = sorted(set(v['g'] for v in sc.valleys))
        dmax = max(v['depth'] for v in sc.valleys)
        print(f"{h}: {len(sc.valleys)} valleys, generations {gsets}, max incision {dmax:.0f} m")
