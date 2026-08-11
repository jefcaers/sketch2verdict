# -*- coding: utf-8 -*-
"""Experimental Figure 7 variant (NOT in the paper): compare the real digitized SkyTEM
resistivity section (line a) against two simulated realizations. Each simulated section is a
valley-fill geometry drawn from the calibrated multi-generation prior and mapped to resistivity
through the per-facies petrophysics, on the same grid and colour scale as the observed data.
Data: denmark/build/sec_rho_a.npy, sections_features.json, resistivity_prior.json."""
import sys, json
import numpy as np
sys.path.insert(0, '/tmp/figs')
from pubstyle import *
from matplotlib.colors import LogNorm
from matplotlib.gridspec import GridSpec
try:
    from scipy.ndimage import gaussian_filter
except Exception:
    def gaussian_filter(a, sigma):   # crude fallback
        return a

D = '/mnt/user-data/uploads/denmark/build'
rho_obs = np.load(f'{D}/sec_rho_a.npy')                     # (118 elev, 522 north)
feat = json.load(open(f'{D}/sections_features.json'))['a']
prior = json.load(open(f'{D}/resistivity_prior.json'))['facies_ohm_m']

# ---- axes, reconstructed as in digitize_sections.py (line a) ----
COL_L, COL_R, N_L, N_R = 45, 568, 6.194e6, 6.204e6
cols = np.arange(46, 568); rows = np.arange(43, 161)
north = N_L + (cols - COL_L) / (COL_R - COL_L) * (N_R - N_L)
elev = -300 + (160 - rows) * 3.401                          # (118,) top->bottom high->low
dist = (north - north.min()) / 1000.0                       # (522,) km along line
terrain = np.array(feat['terrain'], float)
base_obs = np.array(feat['base'], float)
NZ, NX = rho_obs.shape

# observed coverage: deepest finite elevation per column (a depth-of-investigation proxy)
obs_floor = np.full(NX, np.nan)
for j in range(NX):
    fin = np.where(np.isfinite(rho_obs[:, j]))[0]
    if fin.size:
        obs_floor[j] = elev[fin.max()]

# fill terrain gaps by interpolation so the simulated surface is continuous
def fill_nan(a):
    a = a.copy(); idx = np.arange(a.size); good = np.isfinite(a)
    a[~good] = np.interp(idx[~good], idx[good], a[good]); return a
terr = fill_nan(terrain)
floor = fill_nan(obs_floor)

# ---- petrophysics: log-uniform resistivity per facies ----
def lu(key, rng, shape):
    lo, hi = prior[key]['lo'], prior[key]['hi']
    return np.exp(rng.uniform(np.log(lo), np.log(hi), size=shape))

def smooth_field(base_val, rng, shape, rel=0.10):
    """a facies resistivity map: base value times a smooth log-normal texture."""
    tex = rng.normal(0, 1, size=shape)
    tex = gaussian_filter(tex, sigma=(4, 9))
    return base_val * np.exp(rel * tex / (tex.std() + 1e-9))

def channel_base(dist, center, halfwidth, depth, surf):
    """parabolic valley floor: reaches `depth` (elev) at center, rises to surface at edges."""
    u = (dist - center) / halfwidth
    inside = np.abs(u) <= 1.0
    b = np.where(inside, surf + (depth - surf) * (1 - u**2), np.nan)
    return b, inside

# ---- build one simulated resistivity section from the prior ----
def simulate(seed, channels, till_thick):
    rng = np.random.default_rng(seed)
    R = np.full((NZ, NX), np.nan)
    # background facies resistivity maps (drawn once, textured)
    preq = smooth_field(np.sqrt(prior['PREQ']['lo'] * prior['PREQ']['hi']), rng, (NZ, NX), 0.12)
    till = smooth_field(np.sqrt(prior['TILL']['lo'] * prior['TILL']['hi']), rng, (NZ, NX), 0.10)
    sand = smooth_field(np.sqrt(prior['MW_SAND']['lo'] * prior['MW_SAND']['hi']), rng, (NZ, NX), 0.16)
    # per-column valley floor = deepest channel covering that column
    vbase = np.full(NX, np.nan); vin = np.zeros(NX, bool)
    for (c, hw, dp) in channels:
        b, inside = channel_base(dist, c, hw, dp, terr)
        take = inside & (np.isnan(vbase) | (b < vbase))
        vbase[take] = b[take]; vin |= inside
    valid = np.zeros((NZ, NX), bool)
    for j in range(NX):
        top = terr[j]
        bot = floor[j] if np.isfinite(floor[j]) else elev.min()
        for i in range(NZ):
            z = elev[i]
            if z > top or z < bot:
                continue                                   # air above ground / below DOI
            valid[i, j] = True
            if z > top - till_thick:
                R[i, j] = till[i, j]                        # near-surface till cover
            elif vin[j] and np.isfinite(vbase[j]) and z >= vbase[j]:
                R[i, j] = sand[i, j]                        # resistive meltwater-sand valley fill
            else:
                R[i, j] = preq[i, j]                        # Palaeogene clay conductor
    # smooth in log space to emulate the inversion, then re-apply the coverage mask
    logR = np.log10(np.where(valid, R, np.nanmedian(R[valid])))
    logR = gaussian_filter(logR, sigma=(1.1, 2.2))
    R = np.where(valid, 10 ** logR, np.nan)
    vbase = np.where(vin, vbase, np.nan)
    return R, vbase

# two realizations: a deep trunk plus shallower secondaries, placed differently
SIM = [
    dict(seed=11, till=14,
         channels=[(2.4, 0.8, -60), (5.6, 1.0, -40), (8.1, 0.7, -30)]),
    dict(seed=27, till=18,
         channels=[(1.7, 0.7, -55), (4.3, 1.0, -105), (7.0, 1.3, -72)]),
]
sims = [simulate(s['seed'], s['channels'], s['till']) for s in SIM]

# ---- the two staged-run features, extracted with the frozen thresholds ----
FILL_THR, WIN_THR = 30.0, 50.0        # ohm-m: base-of-fill pick, resistive-window pick

def features(R):
    """(i) deep-tail base-of-resistive-fill elevation (10th percentile of the base curve, i.e. the
    deepest incisions) and (ii) number of along-line resistive windows that cut below sea level."""
    base = np.full(NX, np.nan)
    below = np.zeros(NX, bool)              # column has a resistive body below present sea level
    for j in range(NX):
        col = R[:, j]; good = np.isfinite(col)
        if good.sum() < 6:
            continue
        top_i = int(np.argmax(good))
        db = elev[top_i]
        for i in range(top_i, NZ):
            if not good[i]:
                continue
            if col[i] >= FILL_THR:
                db = elev[i]
            elif elev[i] < db - 25:        # left the fill (>25 m of conductor) -> stop
                break
        base[j] = db
        below[j] = np.any(good & (col >= WIN_THR) & (elev < 0))
    deep_tail = np.nanpercentile(base, 10)  # deep-tail (deepest-incision) statistic, as in the paper
    # count contiguous along-line runs of sub-sea-level windows
    runs, prev, spans = 0, False, []
    for j in range(NX):
        if below[j] and not prev:
            runs += 1; start = j
        if prev and not below[j]:
            spans.append((start, j - 1))
        prev = below[j]
    if prev:
        spans.append((start, NX - 1))
    return dict(base=base, deep_tail=deep_tail, nwin=runs, spans=spans)

f_obs = features(rho_obs)
f_sim = [features(s[0]) for s in sims]

# ============================== plot ==============================
fig = plt.figure(figsize=(W2, 7.6))
gs = GridSpec(4, 1, height_ratios=[1.0, 1.0, 1.0, 0.62], hspace=0.55)
norm = LogNorm(5, 300); cmap = 'RdYlBu_r'
YL = (-260, 110)

def draw_section(ax, R, bline, title, feat, show_base=True):
    pm = ax.pcolormesh(dist, elev, np.ma.masked_invalid(R), norm=norm, cmap=cmap,
                       shading='auto', rasterized=True)
    if show_base:
        ax.plot(dist, bline, color='magenta', lw=1.2)
    ax.set_ylim(*YL); ax.set_xlim(dist.min(), dist.max())
    ax.set_ylabel('elevation (m)')
    ax.axhline(0, color=INK, lw=0.5, ls=':')
    ax.set_title(title, fontsize=8.5, loc='left')
    # (i) deep-tail base-of-fill elevation: horizontal marker line + value
    dt = feat['deep_tail']
    ax.axhline(dt, color='#0a7d3c', lw=1.1, ls=(0, (5, 2)))
    # (ii) sub-sea-level resistive windows: bracket each along-line span at sea level
    for (j0, j1) in feat['spans']:
        ax.plot([dist[j0], dist[j1]], [4, 4], color='#c026d3', lw=2.6, solid_capstyle='butt')
    # feature box
    ax.text(0.013, 0.06,
            f"(i) deep-tail base $p_{{10}}$ (deepest incision): {dt:+.0f} m\n"
            f"(ii) sub-sea-level resistive windows: {feat['nwin']}",
            transform=ax.transAxes, fontsize=6.4, va='bottom', ha='left',
            bbox=dict(boxstyle='round,pad=0.3', fc='white', ec='#bbbbbb', alpha=0.92))
    return pm

axA = fig.add_subplot(gs[0])
pm = draw_section(axA, rho_obs, base_obs, '(a)  observed — digitized SkyTEM section, line a (E = 554,800 m)', f_obs)
axA.text(0.4, 78, 'resistive meltwater-sand fill', fontsize=6.6, color='#7a2f16', fontweight='bold')
axA.text(6.7, -232, 'Palaeogene clay conductor', fontsize=6.6, color='#1d3a5f', fontweight='bold')

axB = fig.add_subplot(gs[1], sharex=axA)
draw_section(axB, sims[0][0], sims[0][1], '(b)  simulated realization 1 (prior geometry $\\rightarrow$ petrophysics)', f_sim[0])
axC = fig.add_subplot(gs[2], sharex=axA)
draw_section(axC, sims[1][0], sims[1][1], '(c)  simulated realization 2 (prior geometry $\\rightarrow$ petrophysics)', f_sim[1])
axC.set_xlabel('distance along line (km)')

# shared colourbar spanning the three sections
cb = fig.colorbar(pm, ax=[axA, axB, axC], pad=0.015, shrink=0.85, extend='both')
cb.set_label('resistivity (ohm·m)', fontsize=7); cb.ax.tick_params(labelsize=6.5)

# marker legend on panel (a)
axA.plot([], [], color='magenta', lw=1.2, label='base of resistive fill')
axA.plot([], [], color='#0a7d3c', lw=1.1, ls=(0, (5, 2)), label='(i) deep-tail base ($p_{10}$)')
axA.plot([], [], color='#c026d3', lw=2.6, label='(ii) sub-sea-level window')
axA.legend(loc='lower right', fontsize=5.8, frameon=True, facecolor='white',
           edgecolor='#cccccc', framealpha=0.95, handlelength=1.6, ncol=1)

# ---------- (d) petrophysics ----------
axD = fig.add_subplot(gs[3])
order = [('PREQ', 'Palaeogene clay', '#5b6f93'), ('GL_CLAY', 'mica/gl. clay', '#5f8f86'),
         ('TILL', 'clayey till', '#a9865b'), ('MW_SAND', 'meltwater sand', '#ecd67e')]
for i, (k, lab, c) in enumerate(order):
    lo, hi = prior[k]['lo'], prior[k]['hi']
    axD.barh(i, hi - lo, left=lo, color=c, edgecolor=INK, lw=0.5, height=0.62)
    axD.text(hi * 1.12, i, f'{lo}–{hi}', va='center', fontsize=6.3, color=INK)
axD.set_xscale('log'); axD.set_xlim(4, 400); axD.set_yticks(range(4))
axD.set_yticklabels([o[1] for o in order], fontsize=7)
axD.axvline(30, color=ACC, lw=0.9, ls=':')
axD.set_xlabel('resistivity (ohm·m)')
axD.set_title('(d)  per-facies resistivity priors used to colour the simulations', fontsize=8.5, loc='left')
axD.tick_params(length=0)

save(fig, 'fig_egebjerg_tem_compare')
print('saved comparison figure')
