# -*- coding: utf-8 -*-
# Woodleigh impact structure: three rival crater geometries (diameter disputed)
# as radial diameter cross-sections, each with its predicted gravity profile.
# DO-27 annotated-sketch idiom.
import html, math

FONT="Segoe UI, Calibri, Arial, sans-serif"
def esc(s): return html.escape(str(s),quote=True)

C_COVER="#cdb892"
C_SED="#cdd7df"; C_BASE="#9aa3ab"; C_CORE="#cf4433"; C_RING="#c98a2e"
C_ANOM="#d1362f"; C_ARROW="#1f6f8b"; INK="#1a1a1a"; C_LINE="#111"

W=1250
bx0=95; BOXW=1010; BOXH=208           # 120 km wide x 8 km deep
KMW=120.0; KMD=8.0
sx=BOXW/KMW; sz=BOXH/KMD
STRIP=86
HEADER=112
PANEL=452

def basement_depth(x, terms):
    """flat basement at 4 km; add uplift(-) and trough(+) gaussian terms."""
    d=4.0
    for (c,w,a) in terms:
        d+=a*math.exp(-((abs(x)-c)**2)/(2*w*w))
    return max(0.15, min(5.2, d))

# per-hypothesis: basement relief terms, gravity features, ring labels
HYP={
 "H1":dict(
    title="H1 · Small complex crater  (~40 km)",
    status=("conservative reading","#8a6d1f"),
    relief=[(0,8,-3.4),(15,5,+0.7)],
    grav=[(0,30,-6),(0,6,+16),(15,6,-10)],
    labels=[(0,"central uplift"),(15,"annular low"),(-15,"annular low")],
    rim=20,
    callout=["central uplift + ONE annular low; nothing beyond ~20 km radius",
             "Gravity: central high + single surrounding low"]),
 "H2":dict(
    title="H2 · Peak-ring crater  (~60–70 km)",
    status=("Reimold-style intermediate","#8a6d1f"),
    relief=[(0,8,-3.4),(18,4,-1.2),(32,6,+0.7)],
    grav=[(0,35,-8),(0,6,+15),(18,5,+6),(32,8,-12)],
    labels=[(0,"central uplift"),(18,"peak ring"),(-18,"peak ring"),(32,"annular low"),(-32,"annular low")],
    rim=35,
    callout=["central uplift + PEAK RING + annular low to ~35 km radius",
             "Gravity: central high + secondary ring high + low"]),
 "H3":dict(
    title="H3 · Multiring basin  (~120 km)  — Mory et al. 2000",
    status=("the disputed large-diameter claim","#8a2f22"),
    relief=[(0,7,-3.4),(10,4,+0.6),(13,3,-0.9),(32,6,-1.1),(52,8,+0.7)],
    grav=[(0,45,-9),(0,5,+16),(10,4,-8),(13,3,+5),(32,6,+9),(52,8,-10)],
    labels=[(0,"central peak"),(13,"inner ridge"),(32,"OUTER ridge"),(-32,"OUTER ridge"),(52,"outer low"),(-52,"outer low")],
    rim=60,
    callout=["central peak + inner trough + inner ridge + OUTER ridge (30–35 km)","+ outer low to ~60 km  →  rim ~120 km diameter"]),
}
GMIN,GMAX=-30,20   # common gravity scale (mGal, schematic)

def gval(x,feats):
    return sum(a*math.exp(-((abs(x)-c)**2)/(2*w*w)) for (c,w,a) in feats)

def panel(i,key):
    H=HYP[key]; s=[]
    y0=HEADER+i*PANEL
    box_y=y0+34+STRIP
    def X(xk): return bx0+(xk+60)*sx
    def Z(zk): return box_y+zk*sz
    # title + status
    s.append(f'<text x="{bx0}" y="{y0+20}" font-family="{FONT}" font-size="19" font-weight="800" fill="{INK}">{esc(H["title"])}</text>')
    st,stc=H["status"]
    s.append(f'<text x="{bx0}" y="{y0+20}" font-family="{FONT}" font-size="19" font-weight="800" fill="{INK}"></text>')
    # ---- gravity strip ----
    gy0=y0+30; gyh=STRIP-14
    s.append(f'<rect x="{X(-60):.1f}" y="{gy0:.1f}" width="{BOXW}" height="{gyh}" fill="#fbf7f2" stroke="#e4d9c9" stroke-width="1"/>')
    def GY(v): return gy0+gyh - (v-GMIN)/(GMAX-GMIN)*gyh
    # zero line
    s.append(f'<line x1="{X(-60):.1f}" y1="{GY(0):.1f}" x2="{X(60):.1f}" y2="{GY(0):.1f}" stroke="#c9bda9" stroke-width="1" stroke-dasharray="4,3"/>')
    pts=[]
    for k in range(0,241):
        xk=-60+0.5*k
        pts.append(f"{X(xk):.1f},{GY(gval(xk,H['grav'])):.1f}")
    s.append(f'<polyline points="{" ".join(pts)}" fill="none" stroke="{C_ANOM}" stroke-width="2.6"/>')
    s.append(f'<text x="{X(-60)+4:.1f}" y="{gy0+13:.1f}" font-family="{FONT}" font-size="11.5" fill="{C_ANOM}">residual gravity (schematic, mGal)</text>')
    # ---- section ----
    # basement polygon (grey) below basement surface
    top=[(xk,basement_depth(xk,H["relief"])) for xk in [(-60+0.5*k) for k in range(0,241)]]
    bpoly=" ".join(f"{X(x):.1f},{Z(z):.1f}" for x,z in top)
    bpoly+=f" {X(60):.1f},{Z(KMD):.1f} {X(-60):.1f},{Z(KMD):.1f}"
    s.append(f'<polygon points="{bpoly}" fill="{C_BASE}" stroke="none"/>')
    # sediments (blue) between cover base (0.3) and basement surface where deeper
    spoly=f"{X(-60):.1f},{Z(0.3):.1f} {X(60):.1f},{Z(0.3):.1f} "
    spoly+=" ".join(f"{X(x):.1f},{Z(max(z,0.3)):.1f}" for x,z in reversed(top))
    s.append(f'<polygon points="{spoly}" fill="{C_SED}" stroke="none"/>')
    # basement surface line
    s.append(f'<polyline points="{" ".join(f"{X(x):.1f},{Z(z):.1f}" for x,z in top)}" fill="none" stroke="#5b636b" stroke-width="1.6"/>')
    # cover
    s.append(f'<rect x="{X(-60):.1f}" y="{Z(0):.1f}" width="{BOXW}" height="{0.3*sz:.1f}" fill="{C_COVER}" stroke="none"/>')
    # shock-reduced core at centre
    apex=basement_depth(0,H["relief"])
    s.append(f'<ellipse cx="{X(0):.1f}" cy="{Z(apex+0.7):.1f}" rx="{5*sx:.1f}" ry="{0.9*sz:.1f}" fill="{C_CORE}" stroke="{C_LINE}" stroke-width="1.2"/>')
    s.append(f'<text x="{X(0):.1f}" y="{Z(apex+0.75):.1f}" text-anchor="middle" font-family="{FONT}" font-size="9.5" font-weight="700" fill="#fff">shock core</text>')
    # frame + axes
    s.append(f'<rect x="{X(-60):.1f}" y="{box_y:.1f}" width="{BOXW}" height="{BOXH}" fill="none" stroke="{C_LINE}" stroke-width="2.4"/>')
    # radius ticks
    for xk in [-60,-40,-20,0,20,40,60]:
        s.append(f'<line x1="{X(xk):.1f}" y1="{box_y+BOXH:.1f}" x2="{X(xk):.1f}" y2="{box_y+BOXH+5:.1f}" stroke="#444" stroke-width="1.2"/>')
        s.append(f'<text x="{X(xk):.1f}" y="{box_y+BOXH+17:.1f}" text-anchor="middle" font-family="{FONT}" font-size="10.5" fill="#333">{abs(xk)}</text>')
    s.append(f'<text x="{X(60)+20:.1f}" y="{box_y+BOXH+17:.1f}" text-anchor="start" font-family="{FONT}" font-size="10.5" fill="#333">km radius</text>')
    # depth ticks
    for zk in [0,4,8]:
        s.append(f'<text x="{X(-60)-6:.1f}" y="{Z(zk)+4:.1f}" text-anchor="end" font-family="{FONT}" font-size="10.5" fill="#333">{zk}</text>')
    s.append(f'<text x="{X(-60)-26:.1f}" y="{box_y+BOXH/2:.1f}" text-anchor="middle" font-family="{FONT}" font-size="11" font-weight="700" fill="{INK}" transform="rotate(-90 {X(-60)-26:.1f} {box_y+BOXH/2:.1f})">depth km</text>')
    # feature labels (align to gravity)
    for xk,txt in H["labels"]:
        if xk>=0 or txt not in [t for _,t in H["labels"] if _>=0]:
            pass
        s.append(f'<line x1="{X(xk):.1f}" y1="{GY(0):.1f}" x2="{X(xk):.1f}" y2="{box_y:.1f}" stroke="#d9b" stroke-width="0.7" stroke-dasharray="2,3" opacity="0.5"/>')
    for xk,txt in H["labels"]:
        if xk>0 or (xk==0):
            s.append(f'<text x="{X(xk):.1f}" y="{box_y-3:.1f}" text-anchor="middle" font-family="{FONT}" font-size="9.5" fill="#7a2018">{esc(txt)}</text>')
    # status chip + callout
    s.append(f'<text x="{X(60):.1f}" y="{y0+20:.1f}" text-anchor="end" font-family="{FONT}" font-size="12.5" font-weight="700" fill="{stc}">{esc(st)}</text>')
    cy=box_y+BOXH+26
    s.append(f'<rect x="{bx0}" y="{cy}" width="{BOXW}" height="46" rx="4" fill="#fff" stroke="#3a3a3a" stroke-width="1.1"/>')
    s.append(f'<text x="{bx0+10}" y="{cy+18}" font-family="{FONT}" font-size="12.5" font-weight="700" fill="{INK}">{esc(H["callout"][0])}</text>')
    s.append(f'<text x="{bx0+10}" y="{cy+35}" font-family="{FONT}" font-size="12.5" fill="{INK}">{esc(H["callout"][1])}</text>')
    return s

H_TOTAL=HEADER+3*PANEL+10
out=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H_TOTAL}" viewBox="0 0 {W} {H_TOTAL}" font-family="{FONT}">']
out.append(f'<rect width="{W}" height="{H_TOTAL}" fill="#ffffff"/>')
out.append(f'<text x="{bx0}" y="40" font-family="{FONT}" font-size="24" font-weight="800" fill="{INK}">Woodleigh — three rival crater geometries (how big is the buried structure?)</text>')
out.append(f'<text x="{bx0}" y="63" font-family="{FONT}" font-size="14" fill="#555">Radial diameter sections; the gravity ring pattern (top strip) is the discriminator. Geometry from GSWA Report 79. Schematic, VE ≈ 3×.</text>')
# legend
items=[("cover",C_COVER),("basin sediments",C_SED),("basement",C_BASE),("shock-reduced core",C_CORE)]
lx=bx0; ly=88
for nm,col in items:
    out.append(f'<rect x="{lx}" y="{ly-11}" width="15" height="15" fill="{col}" stroke="#111" stroke-width="1"/>')
    out.append(f'<text x="{lx+20}" y="{ly+1}" font-family="{FONT}" font-size="12.5" fill="{INK}">{esc(nm)}</text>')
    lx+=20+len(nm)*7.2+18
for i,key in enumerate(["H1","H2","H3"]): out+=panel(i,key)
out.append('</svg>')
open("/tmp/woodleigh/Woodleigh_hypothesis_sketches.svg","w",encoding="utf-8").write("\n".join(out))
print("wrote svg", len("\n".join(out)))
