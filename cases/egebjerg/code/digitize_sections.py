# -*- coding: utf-8 -*-
"""Digitize Fig.5 (Egebjerg TEM-only laterally-correlated resistivity sections, 3 lines) from
res-inversions.png: invert the jet colorbar (log 5-500 ohm-m) to recover rho(Northing, elevation) per
line, extract terrain, DOI, and the base-of-resistive-fill (valley-floor proxy). Saves grids + a
reconstruction for visual validation against the original.

Calibration (from pixel analysis): y = -300 + (bottom_spine - row)*3.401 m/px; x: col45->N6.194e6,
col568->N6.204e6; colorbar cols 46..566 -> 10^(0.699 + (c-46)/520*2.0) ohm-m. Eastings per Fig.5
caption: line a=554800, b=555600, c=557200. Lower white/black line = DOI (mask below)."""
import numpy as np, json, os
from PIL import Image
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

HERE = os.path.dirname(os.path.abspath(__file__))
IM = np.asarray(Image.open(os.path.join(HERE, '..', 'res-inversions.png')).convert('RGB')).astype(int)

PANELS = {'a': dict(east=554800, rows=(43, 160), spine_bot=160),
          'b': dict(east=555600, rows=(255, 372), spine_bot=372),
          'c': dict(east=557200, rows=(467, 584), spine_bot=584)}
COL_L, COL_R = 45, 568
N_L, N_R = 6.194e6, 6.204e6
MPPX = 3.401

# --- colorbar LUT ---
_cb_row = 624
_cbc = np.arange(46, 567)
_LUT_RGB = np.array([IM[_cb_row, c] for c in _cbc])
_LUT_RHO = 10 ** (np.log10(5) + (_cbc - 46) / 520.0 * 2.0)


def col_to_north(c): return N_L + (c - COL_L) / (COL_R - COL_L) * (N_R - N_L)
def row_to_elev(r, spine_bot): return -300 + (spine_bot - r) * MPPX


def rgb_to_rho(px):
    d = np.sqrt(((_LUT_RGB - px) ** 2).sum(1))
    i = int(np.argmin(d))
    return (_LUT_RHO[i], d[i])


def digitize_panel(p):
    r0, r1 = p['rows']; sb = p['spine_bot']
    cols = np.arange(COL_L + 1, COL_R)
    rows = np.arange(r0, r1 + 1)
    rho = np.full((len(rows), len(cols)), np.nan)
    for ii, r in enumerate(rows):
        for jj, c in enumerate(cols):
            px = IM[r, c]
            # skip near-white background / gaps and near-black lines(axis,DOI edges)
            if px.min() > 232 or px.max() < 55:
                continue
            val, dist = rgb_to_rho(px)
            if dist < 75:
                rho[ii, jj] = val
    north = col_to_north(cols); elev = row_to_elev(rows, sb)
    # DOI per column: lowest (deepest) row that is near-white within the data band
    doi = np.full(len(cols), np.nan)
    for jj, c in enumerate(cols):
        whit = [r for r in rows if IM[r, c].min() > 232 and r > r0 + 8]
        # DOI = shallowest white-line row that has colored data above it (not the right-side blank)
        colored_above = np.isfinite(rho[:, jj]).sum()
        if whit and colored_above > 5:
            doi[jj] = row_to_elev(min(whit), sb)
    return dict(north=north, elev=elev, rho=rho, doi=doi, sb=sb, rows=rows, cols=cols)


def extract_features(d, fill_thr=30.0, win_thr=50.0):
    """per Northing column: terrain elev, base-of-resistive-fill elev, resistive-window count."""
    north, elev, rho = d['north'], d['elev'], d['rho']
    terr, base, nwin = [], [], []
    for jj in range(rho.shape[1]):
        col = rho[:, jj]                          # index 0 = top (high elev)
        good = np.isfinite(col)
        if good.sum() < 8:
            terr.append(np.nan); base.append(np.nan); nwin.append(0); continue
        top_i = np.argmax(good)                   # first colored (terrain)
        terr.append(elev[top_i])
        # base of resistive fill: scan down from terrain; last elev (before DOI) where rho>=fill_thr
        # contiguous from a near-surface resistive body
        resist = good & (col >= fill_thr)
        # deepest resistive sample connected to surface within the fill
        depth_base = elev[top_i]
        for i in range(top_i, len(col)):
            if not good[i]:
                continue
            if col[i] >= fill_thr:
                depth_base = elev[i]
            elif elev[i] < depth_base - 25:       # left the fill (>25 m of conductor) -> stop
                break
        base.append(depth_base)
        # resistive windows: count distinct runs of rho>=win_thr that dip below 0 m elevation
        below0 = good & (col >= win_thr) & (elev < 0)
        runs = 0; prev = False
        for i in range(len(col)):
            if below0[i] and not prev: runs += 1
            prev = below0[i]
        nwin.append(runs)
    return dict(north=north, terrain=np.array(terr), base=np.array(base), nwin=np.array(nwin))


def main():
    out = {}
    fig, axes = plt.subplots(3, 1, figsize=(9, 10))
    for ax, (name, p) in zip(axes, PANELS.items()):
        d = digitize_panel(p); f = extract_features(d)
        cov = np.isfinite(d['rho']).mean()
        out[name] = dict(east=p['east'], north=d['north'].tolist(), _elev=d['elev'].tolist(),
                         terrain=f['terrain'].tolist(), base=f['base'].tolist(),
                         nwin=f['nwin'].tolist(), doi=d['doi'].tolist())
        np.save(os.path.join(HERE, f'sec_rho_{name}.npy'), d['rho'])
        pm = ax.pcolormesh(d['north'], d['elev'], np.ma.masked_invalid(d['rho']),
                           norm=LogNorm(5, 500), cmap='jet', shading='auto')
        ax.plot(f['north'], f['terrain'], 'k-', lw=0.8)
        ax.plot(f['north'], f['base'], color='magenta', lw=1.2, label='base of resistive fill')
        ax.plot(d['north'], d['doi'], 'w--', lw=0.8, label='DOI')
        ax.set_title(f"Line {name}  E={p['east']}  (coverage {cov*100:.0f}%,  "
                     f"med base {np.nanmedian(f['base']):.0f} m,  windows/line {int(np.nansum(f['nwin']>0))})", fontsize=9)
        ax.set_ylabel('elev [m]'); ax.set_ylim(-300, 130)
        if name == 'a': ax.legend(fontsize=7, loc='lower right')
    axes[-1].set_xlabel('Northing [m]')
    fig.suptitle('Digitized Egebjerg TEM resistivity sections (reconstruction — compare to res-inversions.png)', fontsize=10)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    fig.savefig(os.path.join(HERE, 'sections_digitized.png'), dpi=130)
    json.dump(out, open(os.path.join(HERE, 'sections_features.json'), 'w'), indent=2)
    print("saved sections_digitized.png, sections_features.json, sec_rho_*.npy")
    for name in PANELS:
        f = out[name]
        b = np.array(f['base'], float); nb = b[np.isfinite(b)]
        print(f"  line {name}: base-of-fill median {np.nanmedian(nb):.0f} m, "
              f"min {np.nanmin(nb):.0f} m (deepest incision), "
              f"cols with resistive window {int(np.sum(np.array(f['nwin'])>0))}/{len(f['nwin'])}")


if __name__ == "__main__":
    main()
