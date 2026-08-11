# -*- coding: utf-8 -*-
# Tookoonooka: three rival readings (impact ~55 km / larger complex / non-impact arch)
# as radial diameter sections, each with its predicted gravity profile. DO-27 idiom.
import html, math
FONT="Segoe UI, Calibri, Arial, sans-serif"
def esc(s): return html.escape(str(s),quote=True)
C_COVER="#cdb892"; C_TARGET="#cdd7df"; C_BASE="#9aa3ab"; C_UP="#7f8a94"; C_MAG="#cf4433"
C_ANOM="#d1362f"; C_ARROW="#1f6f8b"; INK="#1a1a1a"; LINE="#111"

W=1250
bx0=95; BOXW=1010; BOXH=196            # 140 km wide x 6 km deep
KMW=140.0; KMD=6.0
sx=BOXW/KMW; sz=BOXH/KMD
STRIP=84; HEADER=112; PANEL=440
COVER_BASE=1.4

HYP={
 "H1":dict(title="H1 · Impact, ~55–66 km complex crater",
    status=("favoured (drilled + shocked quartz)","#127a3e"),
    relief=[(0,7,-2.6),(28,6,+0.6)], rim=31,
    grav=[(0,26,-5),(0,6,+13),(28,7,-9),(31,4,+4)],
    labels=[(0,"central uplift"),(29,"annular low + rim")],
    callout=["central uplift + annular low + rim, all within ~33 km radius",
             "Gravity: central high + annular low + rim"]),
 "H2":dict(title="H2 · Larger 'Tookoonooka Complex', ~100–130 km",
    status=("the size-up reading","#8a6d1f"),
    relief=[(0,8,-2.6),(14,5,-0.8),(58,7,+0.55)], rim=60,
    grav=[(0,45,-6),(0,6,+13),(14,5,+5),(58,8,-8),(60,5,+3)],
    labels=[(0,"central peak"),(14,"inner ring"),(60,"outer rim")],
    callout=["central uplift + inner ring + broad annular low out to ~60 km radius",
             "Gravity: central high + inner ring + broad low"]),
 "H3":dict(title="H3 · Non-impact basement arch (the null foil)",
    status=("refuted by petrology; kept as null","#8a2f22"),
    relief=[(0,30,-1.7)], rim=None,
    grav=[(0,32,+9)],
    labels=[(0,"broad basement arch")],
    callout=["a SINGLE broad up-warp — NO annular low, NO rim",
             "Gravity: one broad anomaly, no rings"]),
}
GMIN,GMAX=-24,18

def relief_depth(x,terms,base=4.5):
    d=base
    for (c,w,a) in terms: d+=a*math.exp(-((abs(x)-c)**2)/(2*w*w))
    return max(1.5,min(5.6,d))
def gval(x,feats): return sum(a*math.exp(-((abs(x)-c)**2)/(2*w*w)) for (c,w,a) in feats)

def panel(i,key):
    H=HYP[key]; s=[]; y0=HEADER+i*PANEL; box_y=y0+34+STRIP
    def X(xk): return bx0+(xk+70)*sx
    def Z(zk): return box_y+zk*sz
    s.append(f'<text x="{bx0}" y="{y0+20}" font-family="{FONT}" font-size="18.5" font-weight="800" fill="{INK}">{esc(H["title"])}</text>')
    st,stc=H["status"]
    s.append(f'<text x="{X(70):.1f}" y="{y0+20}" text-anchor="end" font-family="{FONT}" font-size="12.5" font-weight="700" fill="{stc}">{esc(st)}</text>')
    # gravity strip
    gy0=y0+30; gyh=STRIP-14
    s.append(f'<rect x="{X(-70):.1f}" y="{gy0:.1f}" width="{BOXW}" height="{gyh}" fill="#fbf7f2" stroke="#e4d9c9" stroke-width="1"/>')
    def GY(v): return gy0+gyh-(v-GMIN)/(GMAX-GMIN)*gyh
    s.append(f'<line x1="{X(-70):.1f}" y1="{GY(0):.1f}" x2="{X(70):.1f}" y2="{GY(0):.1f}" stroke="#c9bda9" stroke-width="1" stroke-dasharray="4,3"/>')
    pts=[f"{X(-70+0.5*k):.1f},{GY(gval(-70+0.5*k,H['grav'])):.1f}" for k in range(0,281)]
    s.append(f'<polyline points="{" ".join(pts)}" fill="none" stroke="{C_ANOM}" stroke-width="2.5"/>')
    s.append(f'<text x="{X(-70)+4:.1f}" y="{gy0+13:.1f}" font-family="{FONT}" font-size="11" fill="{C_ANOM}">residual gravity (schematic, mGal)</text>')
    # section: basement (grey), target (blue) above basement surface up to cover base, cover (tan) on top
    xs=[-70+0.5*k for k in range(0,281)]
    top=[(x,relief_depth(x,H["relief"])) for x in xs]
    bpoly=" ".join(f"{X(x):.1f},{Z(z):.1f}" for x,z in top)+f" {X(70):.1f},{Z(KMD):.1f} {X(-70):.1f},{Z(KMD):.1f}"
    s.append(f'<polygon points="{bpoly}" fill="{C_BASE}" stroke="none"/>')
    tpoly=f"{X(-70):.1f},{Z(COVER_BASE):.1f} {X(70):.1f},{Z(COVER_BASE):.1f} "+" ".join(f"{X(x):.1f},{Z(max(z,COVER_BASE)):.1f}" for x,z in reversed(top))
    s.append(f'<polygon points="{tpoly}" fill="{C_TARGET}" stroke="none"/>')
    s.append(f'<polyline points="{" ".join(f"{X(x):.1f},{Z(z):.1f}" for x,z in top)}" fill="none" stroke="#5b636b" stroke-width="1.5"/>')
    s.append(f'<rect x="{X(-70):.1f}" y="{Z(0):.1f}" width="{BOXW}" height="{COVER_BASE*sz:.1f}" fill="{C_COVER}" stroke="none"/>')
    s.append(f'<line x1="{X(-70):.1f}" y1="{Z(COVER_BASE):.1f}" x2="{X(70):.1f}" y2="{Z(COVER_BASE):.1f}" stroke="#7a5a33" stroke-width="1" stroke-dasharray="5,4"/>')
    # subtle central magnetic/basement marker for impact cases
    if key in ("H1","H2"):
        apex=relief_depth(0,H["relief"])
        s.append(f'<ellipse cx="{X(0):.1f}" cy="{Z(apex+0.5):.1f}" rx="{4*sx:.1f}" ry="{0.5*sz:.1f}" fill="{C_MAG}" stroke="{LINE}" stroke-width="1"/>')
    # frame + axes
    s.append(f'<rect x="{X(-70):.1f}" y="{box_y:.1f}" width="{BOXW}" height="{BOXH}" fill="none" stroke="{LINE}" stroke-width="2.3"/>')
    for xk in [-70,-40,-20,0,20,40,70]:
        s.append(f'<line x1="{X(xk):.1f}" y1="{box_y+BOXH:.1f}" x2="{X(xk):.1f}" y2="{box_y+BOXH+5:.1f}" stroke="#444" stroke-width="1.1"/>')
        s.append(f'<text x="{X(xk):.1f}" y="{box_y+BOXH+17:.1f}" text-anchor="middle" font-family="{FONT}" font-size="10.5" fill="#333">{abs(xk)}</text>')
    s.append(f'<text x="{X(70)+20:.1f}" y="{box_y+BOXH+17:.1f}" font-family="{FONT}" font-size="10.5" fill="#333">km radius</text>')
    for zk in [0,3,6]:
        s.append(f'<text x="{X(-70)-6:.1f}" y="{Z(zk)+4:.1f}" text-anchor="end" font-family="{FONT}" font-size="10.5" fill="#333">{zk}</text>')
    s.append(f'<text x="{X(-70)-24:.1f}" y="{box_y+BOXH/2:.1f}" text-anchor="middle" font-family="{FONT}" font-size="11" font-weight="700" fill="{INK}" transform="rotate(-90 {X(-70)-24:.1f} {box_y+BOXH/2:.1f})">depth km</text>')
    # feature labels above section
    for xk,txt in H["labels"]:
        s.append(f'<line x1="{X(xk):.1f}" y1="{GY(0):.1f}" x2="{X(xk):.1f}" y2="{box_y:.1f}" stroke="#d9b" stroke-width="0.7" stroke-dasharray="2,3" opacity="0.5"/>')
        s.append(f'<text x="{X(xk):.1f}" y="{box_y-3:.1f}" text-anchor="middle" font-family="{FONT}" font-size="9.5" fill="#7a2018">{esc(txt)}</text>')
    # in-section labels
    s.append(f'<text x="{X(-52):.1f}" y="{Z(0.9):.1f}" font-family="{FONT}" font-size="9.5" font-weight="600" fill="#5a4a2a">post-impact cover</text>')
    s.append(f'<text x="{X(-52):.1f}" y="{Z(5.4):.1f}" font-family="{FONT}" font-size="9.5" font-weight="600" fill="#eef">basement</text>')
    # callout
    cy=box_y+BOXH+26
    s.append(f'<rect x="{bx0}" y="{cy}" width="{BOXW}" height="44" rx="4" fill="#fff" stroke="#3a3a3a" stroke-width="1.1"/>')
    s.append(f'<text x="{bx0+10}" y="{cy+18}" font-family="{FONT}" font-size="12.5" font-weight="700" fill="{INK}">{esc(H["callout"][0])}</text>')
    s.append(f'<text x="{bx0+10}" y="{cy+34}" font-family="{FONT}" font-size="12.5" fill="{INK}">{esc(H["callout"][1])}</text>')
    return s

HT=HEADER+3*PANEL+10
out=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{HT}" viewBox="0 0 {W} {HT}" font-family="{FONT}">',
     f'<rect width="{W}" height="{HT}" fill="#fff"/>']
out.append(f'<text x="{bx0}" y="40" font-family="{FONT}" font-size="24" font-weight="800" fill="{INK}">Tookoonooka — three rival readings of a buried structure (crater? how big?)</text>')
out.append(f'<text x="{bx0}" y="63" font-family="{FONT}" font-size="14" fill="#555">Radial diameter sections; the gravity pattern (top strip) is the discriminator. Buried ~1–2 km, Eromanga Basin. Schematic, VE ≈ 4×.</text>')
items=[("post-impact cover",C_COVER),("basin target (sediments)",C_TARGET),("basement",C_BASE),("central uplift / magnetic",C_MAG)]
lx=bx0; ly=88
for nm,col in items:
    out.append(f'<rect x="{lx}" y="{ly-11}" width="15" height="15" fill="{col}" stroke="#111" stroke-width="1"/>')
    out.append(f'<text x="{lx+20}" y="{ly+1}" font-family="{FONT}" font-size="12.5" fill="{INK}">{esc(nm)}</text>')
    lx+=20+len(nm)*7.2+18
for i,k in enumerate(["H1","H2","H3"]): out+=panel(i,k)
out.append('</svg>')
open("/tmp/took/Tookoonooka_hypothesis_sketches.svg","w",encoding="utf-8").write("\n".join(out))
print("wrote", len("\n".join(out)))
