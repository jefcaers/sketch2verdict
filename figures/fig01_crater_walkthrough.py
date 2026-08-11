# -*- coding: utf-8 -*-
"""Figure 1 — the crater worked example walked through EVERY step of the method,
as real panels (not a generic schematic). Sketch -> schema -> object prior + sampler
-> gravity forward + noise -> prior-predictive ensemble -> Stage 0/1/2 -> verdicts.
Pre-registration freeze band, revise loop, and the falsified/survives/undecidable
outcomes row are kept. Crater only; no Egebjerg / Ni-Cu content.
Numbers shown are the paper's crater values; gravity curves are illustrative (a.u.).
Flow snakes: row 1 left->right (1-4), wraps down, row 2 right->left (5-8)."""
import sys, numpy as np
sys.path.insert(0, '/tmp/figs')
from pubstyle import *
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle
from PIL import Image

D = '/tmp/denmark'
GRN = '#3f6b4d'; ORA = '#a9762a'; RED = ACC
rng = np.random.default_rng(7)

def crop(path, box, pw=1120, ph=840):
    im = Image.open(path); sx, sy = im.width/pw, im.height/ph
    x0, y0, x1, y1 = box
    return im.crop((int(x0*sx), int(y0*sy), int(x1*sx), int(y1*sy)))

def frame(ax, col='#b9b9b9', lw=0.7):
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(True); s.set_linewidth(lw); s.set_edgecolor(col)

def ptitle(ax, s):
    ax.set_title(s, fontsize=7.4, fontweight='bold', pad=3)

# ---- illustrative crater gravity forward (a.u.) ----
xg = np.linspace(-1, 1, 241)
def gravity(a_low=1.0, c_cen=0.55, w_low=0.42, w_cen=0.14, sign=+1):
    low = -a_low*np.exp(-(xg**2)/(2*w_low**2))          # crater fill = broad low
    cen = sign*c_cen*np.exp(-(xg**2)/(2*w_cen**2))      # A: central high; B: central low
    return low + cen
gA = gravity(sign=+1); gB = gravity(sign=-1)
def feat(g): return g[120] - 0.5*(g[40] + g[200])

fig = plt.figure(figsize=(W2, 8.9)); fig.patch.set_facecolor('white')
R1H = 0.205; R2H = 0.205; y1 = 0.640; y2 = 0.250
xs1 = [0.035, 0.280, 0.525, 0.760]; wP = 0.205
xs2 = [0.760, 0.525, 0.280, 0.035]        # snake: right -> left
def add(l, b): return fig.add_axes([l, b, wP, R1H])

# ---------- P1 sketch ----------
axP1 = add(xs1[0], y1)
axP1.imshow(np.asarray(crop(f'{D}/crater_sketch_1_scene.png', (30, 40, 1100, 820)))); frame(axP1)
ptitle(axP1, '1 · Sketch  (§2.2)')

# ---------- P2 schema ----------
axP2 = add(xs1[1], y1); frame(axP2); axP2.set_facecolor('#f7f7f7')
ptitle(axP2, '2 · Schema  (§2.2)')
schema = [('k','objects: cover, target,'),
          ('k','   basement, ring, zone'),
          ('k','relation: CONTAINED-IN'),
          ('k','ranges: rim D, depth, rho'),
          ('r','open: central zone ='),
          ('r','  ELICITED ALTERNATIVE'),
          ('r','  A uplift  rho 2.67 P=0.5'),
          ('r','  B breccia rho 2.32 P=0.5'),
          ('m','geologist signs off')]
yt = 0.90
for kind, t in schema:
    axP2.text(0.05, yt, t, transform=axP2.transAxes, fontsize=6.3, va='top',
              family='monospace', color={'k':INK,'r':RED,'m':MUT}[kind]); yt -= 0.104

# ---------- P3 object prior + sampler ----------
axP3 = add(xs1[2], y1); frame(axP3); axP3.set_xlim(0, 1); axP3.set_ylim(0, 1)
axP3.axhspan(0.80, 1.0, color='#ececec'); axP3.text(0.5, 0.905, 'cover', ha='center', fontsize=6, color=MUT)
xb = np.linspace(0.06, 0.94, 120)
for k in range(4):
    dep = 0.30 + 0.055*k + rng.normal(0, 0.01); wdt = 0.20 + 0.02*k
    axP3.plot(xb, 0.80 - dep*np.exp(-((xb-0.5)**2)/(2*wdt**2)), color=BLUE, lw=1.0, alpha=0.55)
axP3.add_patch(Rectangle((0.44, 0.30), 0.12, 0.16, fill=False, ec=RED, lw=1.3))
axP3.text(0.5, 0.38, 'A / B', ha='center', va='center', fontsize=6.6, color=RED, fontweight='bold')
ptitle(axP3, '3 · Prior + sampler  (§2.3)')

# ---------- P4 forward + noise ----------
axP4 = add(xs1[3], y1)
axP4.plot(xg, gA, color=RED, lw=1.6, label='A (uplift)'); axP4.plot(xg, gB, color=BLUE, lw=1.6, label='B (breccia)')
axP4.axhline(0, color=GRID, lw=0.6); axP4.fill_between(xg, gB-0.09, gB+0.09, color=BLUE, alpha=0.12, lw=0)
axP4.set_xticks([]); axP4.set_yticks([0]); axP4.set_yticklabels([]); axP4.set_ylabel('gravity (a.u.)', fontsize=6.6)
axP4.legend(fontsize=5.8, loc='lower right', handlelength=1.0, borderpad=0.2)
ptitle(axP4, '4 · Gravity forward  (§2.4)')

# ---------- P5 prior-predictive ensemble ----------
axP5 = fig.add_axes([xs2[0], y2, wP, R2H])
fA, fB = [], []
for _ in range(120):
    ga = gravity(a_low=rng.normal(1,0.10), c_cen=rng.normal(0.55,0.07), sign=+1)
    gb = gravity(a_low=rng.normal(1,0.10), c_cen=rng.normal(0.55,0.07), sign=-1)
    axP5.plot(xg, ga, color=RED, lw=0.35, alpha=0.10); axP5.plot(xg, gb, color=BLUE, lw=0.35, alpha=0.10)
    fA.append(feat(ga)); fB.append(feat(gb))
axP5.plot(xg, gA, color=RED, lw=1.3); axP5.plot(xg, gB, color=BLUE, lw=1.3)
axP5.set_xticks([]); axP5.set_yticks([0]); axP5.set_yticklabels([]); axP5.set_ylabel('gravity (a.u.)', fontsize=6.6)
ptitle(axP5, '5 · Predictive ensemble  (§2.5)')
axP5.set_xlabel('N ≥ 100 per interpretation', fontsize=6.2, color=MUT, labelpad=3)
fA, fB = np.array(fA), np.array(fB)

# ---------- P6 Stage 0 ----------
axP6 = fig.add_axes([xs2[1], y2, wP, R2H])
bins = np.linspace(min(fB.min(), fA.min()), max(fA.max(), fB.max()), 22)
axP6.hist(fB, bins=bins, color=BLUE, alpha=0.75, label='B'); axP6.hist(fA, bins=bins, color=RED, alpha=0.75, label='A')
axP6.axvline(0, color=INK, lw=0.8, ls='--'); axP6.set_yticks([]); axP6.set_xlabel('central-amplitude feature', fontsize=6.4)
axP6.legend(fontsize=6, loc='upper center', ncol=2, handlelength=1.0, borderpad=0.2)
ptitle(axP6, '6 · Stage 0: screen  (§2.5)')
axP6.annotate('separable →\ntestable (AUC ≥ 0.70)',
              xy=(0.5, -0.18), xycoords='axes fraction', ha='center', va='top', fontsize=6.2, color=GRN)

# ---------- P7 Stage 1 ----------
axP7 = fig.add_axes([xs2[2], y2, wP, R2H])
axP7.scatter(rng.normal(3.1,0.6,120), rng.normal(3.0,0.6,120), s=5, color=RED, alpha=0.5, label='A')
axP7.scatter(rng.normal(1.0,0.5,120), rng.normal(1.0,0.5,120), s=5, color=BLUE, alpha=0.5, label='B')
axP7.scatter([1.0], [1.05], marker='*', s=90, color=INK, zorder=5, label='observed')
axP7.set_xlabel('score distance (SD)', fontsize=6.4); axP7.set_ylabel('orthogonal distance (OD)', fontsize=6.4)
axP7.set_xticks([]); axP7.set_yticks([])
axP7.legend(fontsize=5.6, loc='upper left', handlelength=0.8, borderpad=0.2, labelspacing=0.2)
ptitle(axP7, '7 · Stage 1: falsify  (§2.5)')
axP7.annotate('reject A  p=0.016 ($\\alpha$=0.025)\nretain B  p=0.098',
              xy=(0.5, -0.18), xycoords='axes fraction', ha='center', va='top', fontsize=6.2, color=INK)

# ---------- P8 Stage 2 ----------
axP8 = fig.add_axes([xs2[3], y2, wP, R2H])
axP8.imshow(np.asarray(crop(f'{D}/crater_sketch_5_ambiguity.png', (62, 178, 1078, 632)))); frame(axP8)
ptitle(axP8, '8 · Stage 2: certificate  (§2.5)')
axP8.set_xlabel('breccia column vs low-density lens:\nsame gravity → certificate',
                fontsize=6.2, color=MUT, labelpad=3)

# =========================== overlay ===========================
ov = fig.add_axes([0, 0, 1, 1]); ov.set_axis_off(); ov.set_xlim(0, 1); ov.set_ylim(0, 1)
ov.text(0.5, 0.975, 'The crater worked example, step by step', ha='center', fontsize=13.5, fontweight='bold')
ov.text(0.5, 0.951, 'one survey (gravity), two competing interpretations of the centre, run through every stage of the method',
        ha='center', fontsize=8.2, color=MUT)

def rmid(l, b, side):
    return {'r': (l+wP, b+R1H/2), 'l': (l, b+R1H/2), 't': (l+wP/2, b+R1H), 'b': (l+wP/2, b)}[side]
def arr(p0, p1, color=INK, style='-', rad=0.0, lw=1.8, z=4):
    ov.add_patch(FancyArrowPatch(p0, p1, arrowstyle='-|>', mutation_scale=12, lw=lw, color=color,
                 linestyle=style, connectionstyle=f'arc3,rad={rad}', shrinkA=2, shrinkB=2, zorder=z))

# row 1 arrows, wrap, row 2 arrows (snake)
for i in range(3):
    arr(rmid(xs1[i], y1, 'r'), rmid(xs1[i+1], y1, 'l'))
arr(rmid(xs1[3], y1, 'b'), rmid(xs2[0], y2, 't'))          # short vertical wrap through the gate
for i in range(3):
    arr(rmid(xs2[i], y2, 'l'), rmid(xs2[i+1], y2, 'r'))

# ---- verdict rule + outcomes row (clean vertical connectors) ----
ov.plot([0.055, 0.945], [0.160, 0.160], color=MUT, lw=1.0, zorder=2)
ov.text(0.5, 0.176, 'the staged test returns one verdict', ha='center', fontsize=7.0,
        style='italic', color=MUT, zorder=3)
oy = 0.030; oh = 0.090; bw = 0.27
outs = [(0.190, 'FALSIFIED',   '#f4e3dc', RED, ['interpretation A @ Tookoonooka', 'p = 0.016']),
        (0.505, 'SURVIVES',    '#e3eee6', GRN, ['interpretation B (p=0.098);', 'uplift @ Woodleigh p=0.066; D70']),
        (0.820, 'UNDECIDABLE', '#f6ecd8', ORA, ['breccia column vs lens', '→ certificate'])]
for cx, name, fc, ec, lines in outs:
    ov.add_patch(FancyBboxPatch((cx-bw/2, oy), bw, oh, boxstyle='round,pad=0.004', fc=fc, ec=ec, lw=1.4, zorder=2))
    ov.text(cx, oy+oh-0.022, name, ha='center', fontsize=8.6, fontweight='bold', color=ec, zorder=3)
    ov.text(cx, oy+0.024, '\n'.join(lines), ha='center', va='center', fontsize=6.3, color=INK, zorder=3)
    arr((cx, 0.160), (cx, oy+oh), color=ec)

# ---- revise loop: falsified -> sketch, routed along the far-left margin ----
ov.plot([0.190, 0.190, 0.014, 0.014], [oy, 0.014, 0.014, y1+R1H/2],
        ls='--', color=INK, lw=1.3, zorder=3)
ov.annotate('', xy=(xs1[0], y1+R1H/2), xytext=(0.014, y1+R1H/2),
            arrowprops=dict(arrowstyle='-|>', color=INK, lw=1.3, ls='--'), zorder=3)
ov.text(0.024, 0.33, 'revise sketch → new pre-registered round',
        fontsize=6.2, style='italic', color=INK, va='center', ha='center', rotation=90)

fig.savefig('/tmp/figs/out/fig01_workflow.pdf', bbox_inches='tight', pad_inches=0.03)
fig.savefig('/tmp/figs/out/fig01_workflow.png', dpi=300, bbox_inches='tight', pad_inches=0.03)
plt.close(fig)
print('saved')
