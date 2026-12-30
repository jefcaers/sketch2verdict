# -*- coding: utf-8 -*-
"""EM rung, resistivity-geometry verdict against the digitized TEM sections (Fig.5, 3 lines).

Both sides live in resistivity space, so NO EM forward is needed. For each hypothesis:
  grammar -> facies -> resistivity column at the 3 exact transects (E=554800/555600/557200, full
  Northing span, observed terrain) -> BLUR to LCI vertical resolution (~25 m) -> extract the SAME
  DOI-capped features as the observation: base-of-resistive-fill elevation, and resistive-window count
  below 0 m. Kernel SD/OD on distributional (EMD) channel distances; joint with the borehole rung.

This is the first EM observable with both the DEPTH reach (uncensored, to ~-260 m) and the resolution
to test valley existence/geometry and — via stacked windows — generation count.
Run: python tem_section_verdict.py [N]
"""
import numpy as np, json, os, sys
os.environ.setdefault('INFILL_PSAND', '0.25')
from scipy.ndimage import gaussian_filter1d
from valley_sampler import build_scene
from build_main import emd, sd_od_from_D

HERE = os.path.dirname(os.path.abspath(__file__))
RP = json.load(open(os.path.join(HERE, 'resistivity_prior.json')))['facies_ohm_m']
ORDER = ['TILL', 'MW_SAND', 'GL_CLAY', 'PREQ']
FEAT = json.load(open(os.path.join(HERE, 'sections_features.json')))
LINES = ['a', 'b', 'c']
DZ = 5.0; BLUR_SIG = 5.0          # 25 m LCI vertical smoothing
FILL_THR = 30.0; WIN_THR = 50.0
SUB = 4                           # subsample Northing columns (every 4th ~ 80 m)


def draw_res(rng):
    return np.array([np.exp(rng.uniform(np.log(RP[k]['lo']), np.log(RP[k]['hi']))) for k in ORDER])


def features(rho, elev, doi):
    """rho,elev top-down; doi = DOI elevation (censor below). -> (base_of_fill elev, window count)."""
    good = np.isfinite(rho)
    if good.sum() < 8:
        return np.nan, 0
    top_i = int(np.argmax(good)); base = elev[top_i]
    for i in range(top_i, len(rho)):
        if np.isfinite(doi) and elev[i] < doi:
            break
        if not good[i]:
            continue
        if rho[i] >= FILL_THR:
            base = elev[i]
        elif elev[i] < base - 25:
            break
    below0 = good & (rho >= WIN_THR) & (elev < 0)
    if np.isfinite(doi):
        below0 &= (elev >= doi)
    runs = 0; prev = False
    for b in below0:
        if b and not prev:
            runs += 1
        prev = b
    return base, runs


def observed_channels():
    base, win = [], []
    for ln in LINES:
        rho = np.load(os.path.join(HERE, f'sec_rho_{ln}.npy'))       # (nrow top-down, ncol)
        f = FEAT[ln]; north = np.array(f['north']); doi = np.array(f['doi'], float)
        # elevation of each row from panel calibration in features file (reconstruct via terrain? use grid)
        # rho rows map to elevations: top row = shallowest. Rebuild elev axis from terrain+DZ grid used in digitize
        # digitize stored per-col terrain; elevation axis is common per panel -> derive from row count & DZ_px.
        # Simpler & consistent: recompute elev axis to match digitize (row_to_elev). Stored here:
        elev = np.array(f['_elev']) if '_elev' in f else None
        if elev is None:
            # reconstruct: top elev = max terrain; step = (terrain span)/rows -- instead use linear from features
            terr = np.array(f['terrain'], float)
            top = np.nanmax(terr) + 5
            elev = top - np.arange(rho.shape[0]) * (3.401)         # 3.401 m/px vertical (matches digitize)
        for jj in range(0, rho.shape[1], SUB):
            b, w = features(rho[:, jj], elev, doi[jj])
            if np.isfinite(b):
                base.append(b); win.append(w)
    return np.array(base), np.array(win)


def model_channels(scene, rf):
    base, win = [], []
    for ln in LINES:
        f = FEAT[ln]; E = f['east']; north = np.array(f['north']); doi = np.array(f['doi'], float)
        terr = np.array(f['terrain'], float)
        for jj in range(0, len(north), SUB):
            zt = terr[jj]
            if not np.isfinite(zt):
                continue
            dd = zt + 300.0
            codes = scene.facies_column(E, north[jj], zt, dd, dz=DZ)
            rho = rf[codes]
            rho = 10 ** gaussian_filter1d(np.log10(rho), BLUR_SIG)      # LCI-resolution blur
            elev = zt - (np.arange(len(rho)) + 0.5) * DZ
            b, w = features(rho, elev, doi[jj])
            if np.isfinite(b):
                base.append(b); win.append(w)
    return np.array(base), np.array(win)


def dist(cA, cB):
    return np.array([emd(cA[0], cB[0]), emd(cA[1].astype(float), cB[1].astype(float))])


def main(N):
    HYPS = ['H1', 'H2', 'H3', 'H4']
    obs = observed_channels()
    print(f"observed: {len(obs[0])} columns | base-of-fill median {np.median(obs[0]):.0f} m "
          f"[{np.percentile(obs[0],10):.0f},{np.percentile(obs[0],90):.0f}] | "
          f"window-fraction {np.mean(obs[1]>0):.2f}, mean windows/col {obs[1].mean():.2f}")
    ens = {}
    for h in HYPS:
        ch = []
        for j in range(N):
            sc = build_scene(h, 5000 + j + {'H1': 0, 'H2': 1000, 'H3': 2000, 'H4': 3000}[h])
            rf = draw_res(np.random.default_rng(9000 + j))
            ch.append(model_channels(sc, rf))
        ens[h] = ch
        mb = np.median([np.median(c[0]) for c in ch]); wf = np.mean([np.mean(c[1] > 0) for c in ch])
        print(f"  {h}: ens base-of-fill median {mb:.0f} m,  window-fraction {wf:.2f}")

    bore = json.load(open(os.path.join(HERE, 'verdicts.json')))['results']
    from scipy.stats import combine_pvalues
    res, joint = {}, {}
    print("\nEM resistivity-geometry verdict (base-of-fill + window channels, kernel SD/OD):")
    names = ['base', 'window']
    for h in HYPS:
        ch = ens[h]; allc = ch + [obs]; n = len(allc); oi = n - 1
        Dch = np.zeros((2, n, n))
        for a in range(n):
            for b in range(a + 1, n):
                dv = dist(allc[a], allc[b]); Dch[:, a, b] = dv; Dch[:, b, a] = dv
        Dj = np.zeros((n, n)); chan_p = {}
        for ci, nm in enumerate(names):
            Dc = Dch[ci]; med = np.median(Dc[:N, :N][np.triu_indices(N, 1)]) + 1e-9
            Dj += Dc / med
            r = sd_od_from_D(Dc, oi); chan_p[nm] = dict(p_sd=r['p_sd'], p_od=r['p_od'])
        rj = sd_od_from_D(Dj, oi)
        v = "FALSIFIED" if (rj['p_od'] < 0.025 or rj['p_sd'] < 0.025) else "survives"
        res[h] = dict(joint=dict(p_sd=rj['p_sd'], p_od=rj['p_od'], k=rj['k']), channels=chan_p, verdict=v)
        print(f"  {h}: p_SD={rj['p_sd']:.3f} p_OD={rj['p_od']:.3f} k={rj['k']} -> {v}   "
              f"per-channel p_SD {{'base':{chan_p['base']['p_sd']:.3f},'window':{chan_p['window']['p_sd']:.3f}}}")
    print("\nJOINT borehole + EM-section (Fisher):")
    for h in HYPS:
        pb = max(bore[h]['joint']['p_sd'], bore[h]['joint']['p_od'])
        pe = max(res[h]['joint']['p_sd'], res[h]['joint']['p_od'])
        _, pj = combine_pvalues([pb, pe], method='fisher')
        v = "FALSIFIED" if pj < 0.025 else "survives"
        joint[h] = dict(p_borehole=pb, p_em=pe, p_joint=float(pj), verdict=v)
        print(f"  {h}: p_borehole={pb:.3f}  p_EM={pe:.3f}  ->  joint {pj:.4f}  {v}")
    json.dump({"observable": "digitized TEM section resistivity geometry (base-of-fill + windows), "
                             "DOI-capped, LCI-blurred model", "N": N,
               "obs": {"n_cols": len(obs[0]), "base_median": float(np.median(obs[0])),
                       "window_fraction": float(np.mean(obs[1] > 0))},
               "em": res, "joint": joint},
              open(os.path.join(HERE, 'tem_section_verdicts.json'), 'w'), indent=2)
    print("\nsaved tem_section_verdicts.json")


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 60)
