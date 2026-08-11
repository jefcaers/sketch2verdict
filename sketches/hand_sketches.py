# -*- coding: utf-8 -*-
"""Five hand-drawn hypothesis sketches (H1..H5, staged set, v1-vintage per PREREGISTRATION.md).
Style: skilled field-geologist notebook — wobbly ink, hachured valley walls, colored-pencil washes,
handwritten annotations (Humor Sans)."""
import numpy as np, html
from PIL import ImageFont
def esc(s): return html.escape(str(s),quote=True)
FONT="Architects Daughter, DejaVu Sans"
_HANDFONT="/root/.fonts/ArchitectsDaughter-Regular.ttf"; _fcache={}
def _measure(size):
    k=max(6,int(round(size)))
    if k not in _fcache:
        try: _fcache[k]=ImageFont.truetype(_HANDFONT,k)
        except Exception: _fcache[k]=None
    return _fcache[k]
INK="#000000"; PAPER="#ffffff"
PENCIL={'g1':'#b0563c','g2':'#487256','g3':'#a8873a','g4':'#6a5a8f','deep':'#3f5d8a'}
rng=np.random.default_rng(20)

def wob(pts,amp=2.2,n=None):
    """resample polyline (px coords) and add smooth hand wobble."""
    P=np.array(pts,float)
    d=np.r_[0,np.cumsum(np.hypot(np.diff(P[:,0]),np.diff(P[:,1])))]
    L=d[-1]
    if L<1: return P
    if n is None: n=max(int(L/7),8)
    t=np.linspace(0,L,n)
    x=np.interp(t,d,P[:,0]); y=np.interp(t,d,P[:,1])
    dx=np.gradient(x); dy=np.gradient(y); nn=np.hypot(dx,dy)+1e-9
    nx,ny=-dy/nn,dx/nn
    noise=np.convolve(rng.normal(0,1,n+8),np.ones(9)/9,'same')[4:n+4]
    x+=nx*noise*amp; y+=ny*noise*amp
    return np.c_[x,y]

class Page:
    def __init__(self,W=1120,H=840):
        self.W,self.H=W,H
        self.S=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" font-family="{FONT}">',
                f'<rect width="{W}" height="{H}" fill="{PAPER}"/>']
    def stroke(self,pts,w=2.0,col=INK,dash=None,opac=1.0,close=False,amp=2.2):
        P=wob(pts,amp)
        d="M "+" L ".join(f"{x:.1f} {y:.1f}" for x,y in P)+(" Z" if close else "")
        dd=f' stroke-dasharray="{dash}"' if dash else ""
        self.S.append(f'<path d="{d}" fill="none" stroke="{col}" stroke-width="{w}" stroke-linecap="round" stroke-linejoin="round"{dd} opacity="{opac}"/>')
        return P
    def wash(self,pts,col,opac=0.22,amp=3.0):
        P=wob(pts,amp)
        d="M "+" L ".join(f"{x:.1f} {y:.1f}" for x,y in P)+" Z"
        self.S.append(f'<path d="{d}" fill="{col}" opacity="{opac}" stroke="none"/>')
        return P
    def text(self,x,y,s,size=17,col=INK,rot=None,anchor="start",opac=1.0):
        s=str(s); base=rot if rot is not None else rng.uniform(-1.6,1.6)
        f=_measure(size)
        if f is None:
            self.S.append(f'<text x="{x:.0f}" y="{y:.0f}" font-size="{size}" fill="{col}" text-anchor="{anchor}" opacity="{opac}" transform="rotate({base:.1f} {x:.0f} {y:.0f})" font-family="{FONT}">{esc(s)}</text>'); return
        widths=[f.getlength(ch) for ch in s]; total=sum(widths)
        x0 = x-total/2 if anchor=="middle" else (x-total if anchor=="end" else x)
        self.S.append(f'<g transform="rotate({base:.1f} {x:.1f} {y:.1f})" fill="{col}" stroke="{col}" stroke-linejoin="round" stroke-linecap="round" opacity="{opac}" font-family="{FONT}">')
        cx=x0; drift=0.0; dlim=size*0.11
        for ch,w in zip(s,widths):
            drift=max(-dlim,min(dlim,drift+rng.uniform(-0.55,0.55)))
            if ch.strip():
                jr=rng.uniform(-3.8,3.8); dx=rng.uniform(-1.0,1.0); dy=drift+rng.uniform(-1.6,1.6)
                fs=size*rng.uniform(0.90,1.11); sw=fs*0.045
                self.S.append(f'<text x="{cx+dx:.1f}" y="{y+dy:.1f}" font-size="{fs:.1f}" stroke-width="{sw:.2f}" transform="rotate({jr:.1f} {cx:.1f} {y:.1f})">{esc(ch)}</text>')
            cx+=w
        self.S.append('</g>')
    def arrow(self,x0,y0,x1,y1,col=INK,w=1.6):
        self.stroke([(x0,y0),(x1,y1)],w=w,col=col,amp=1.4)
        a=np.arctan2(y1-y0,x1-x0)
        for da in (2.6,-2.6):
            self.stroke([(x1,y1),(x1-9*np.cos(a+da*0.5),y1-9*np.sin(a+da*0.5))],w=w,col=col,amp=0.6)
    def save(self,fn):
        self.S.append('</svg>')
        open(fn,"w",encoding="utf-8").write("\n".join(self.S))

# ---------- map geometry ----------
MB=dict(x0=68,y0=140,x1=692,y1=660)          # map box px; domain 12x10 km
def M(x,y): return (MB['x0']+x/12*(MB['x1']-MB['x0']), MB['y1']-y/10*(MB['y1']-MB['y0']))

def corridor(pg,cl_km,hw_px,col,label=None,erase=True,dashed=False,ghost=False):
    """hand-drawn valley: erase under, pencil wash, two wobbly edges, inward hachures."""
    P=np.array([M(x,y) for x,y in cl_km],float)
    t=np.linspace(0,1,60)
    d=np.r_[0,np.cumsum(np.hypot(np.diff(P[:,0]),np.diff(P[:,1])))]; d/=d[-1]
    cx=np.interp(t,d,P[:,0]); cy=np.interp(t,d,P[:,1])
    dx=np.gradient(cx); dy=np.gradient(cy); nn=np.hypot(dx,dy)+1e-9; nx,ny=-dy/nn,dx/nn
    left=np.c_[cx+nx*hw_px,cy+ny*hw_px]; right=np.c_[cx-nx*hw_px,cy-ny*hw_px]
    poly=list(map(tuple,np.vstack([left,right[::-1]])))
    if ghost:
        pg.stroke(list(map(tuple,left)),w=1.6,col=col,dash="7,6",opac=0.8)
        pg.stroke(list(map(tuple,right)),w=1.6,col=col,dash="7,6",opac=0.8)
        return cx,cy
    if erase: pg.wash(poly,PAPER,opac=1.0,amp=2.0)
    dd="6,5" if dashed else None
    pg.stroke(list(map(tuple,left)),w=2.1,col=col,dash=dd)
    pg.stroke(list(map(tuple,right)),w=2.1,col=col,dash=dd)
    # hachures (inward ticks) — the classic hand-drawn valley symbol
    for edge,sgn in ((left,-1),(right,1)):
        for i in range(2,58,3):
            ex,ey=edge[i]; vx,vy=sgn*nx[i],sgn*ny[i]
            ln=hw_px*rng.uniform(0.26,0.46)
            pg.stroke([(ex,ey),(ex+vx*ln,ey+vy*ln)],w=1.1,col=col,amp=0.5,opac=0.85)
    if label:
        li=rng.integers(20,40)
        pg.text(cx[li],cy[li]+5,label,size=15,col=INK)
    return cx,cy

def base_page(title,subtitle):
    pg=Page()
    pg.text(66,58,title,size=27,rot=-0.8)
    pg.text(66,88,subtitle,size=15.5,col=INK,rot=-0.4)
    # map frame (double wobbly line)
    fr=[(MB['x0'],MB['y0']),(MB['x1'],MB['y0']),(MB['x1'],MB['y1']),(MB['x0'],MB['y1']),(MB['x0'],MB['y0'])]
    pg.stroke(fr,w=2.4); pg.stroke([(p[0]+3,p[1]+3) for p in fr],w=1.0,opac=0.5)
    pg.text(MB['x0'],MB['y0']-10,"plan view",size=15,col=INK)
    # compass
    cxp,cyp=MB['x1']-38,MB['y0']+52
    pg.arrow(cxp,cyp+26,cxp,cyp-16); pg.text(cxp-6,cyp-24,"N",size=17)
    # scale bar
    sx,sy=MB['x0']+16,MB['y1']-16
    km2=2/12*(MB['x1']-MB['x0'])
    pg.stroke([(sx,sy),(sx+2*km2,sy)],w=2.2)
    for k in range(3): pg.stroke([(sx+k*km2,sy-5),(sx+k*km2,sy+5)],w=2.0,amp=0.4)
    pg.text(sx+2*km2+8,sy+5,"0 — 2 — 4 km",size=13)
    # section frame
    global SB; SB=dict(x0=730,y0=190,x1=1078,y1=470)
    fr2=[(SB['x0'],SB['y0']),(SB['x1'],SB['y0']),(SB['x1'],SB['y1']),(SB['x0'],SB['y1']),(SB['x0'],SB['y0'])]
    pg.stroke(fr2,w=2.2)
    pg.text(SB['x0'],SB['y0']-10,"cross-section (schematic, W→E)",size=15,col=INK)
    return pg

def S2(x_km,z_m):
    """section coords: x 0..12 km, z +50..-350 m."""
    return (SB['x0']+x_km/12*(SB['x1']-SB['x0']), SB['y0']+ (50-z_m)/400*(SB['y1']-SB['y0']))

def section(pg,valleys,deep=False,missing=None):
    """valleys: list of (x_center_km, halfw_km, floor_m, color, label)"""
    # depth ticks
    for z in (0,-100,-200,-300):
        x,y=S2(-0.0,z)
        pg.stroke([(SB['x0']-5,y),(SB['x0'],y)],w=1.6,amp=0.3)
        pg.text(SB['x0']-10,y+5,f"{z}",size=12,anchor="end")
    pg.text(SB['x0']-12,SB['y0']-8,"m",size=12,anchor="end")
    terr=[(x,rng.uniform(28,42)) for x in np.linspace(0,12,25)]
    pg.stroke([S2(x,z) for x,z in terr],w=2.3)
    # pre-Q dashed
    pg.stroke([S2(x,z-40) for x,z in terr],w=1.4,dash="8,6",opac=0.7)
    pg.text(*S2(6.2,12),"pre-Quaternary surface",size=12.5,col=INK,anchor="middle")
    for (xc,hw,fl,col,lab) in valleys:
        if missing and lab==missing:
            # ghost valley with ? marks
            pts=[S2(xc-hw,-12),S2(xc-hw*0.5,fl),S2(xc+hw*0.5,fl),S2(xc+hw,-12)]
            pg.stroke(pts,w=1.6,col=col,dash="6,6",opac=0.85)
            pg.text(*S2(xc,fl-40),"?",size=22,col=col,anchor="middle"); continue
        pts=[S2(xc-hw,-10)]+[S2(xc-hw*0.55,fl*0.9),S2(xc,fl),S2(xc+hw*0.55,fl*0.9)]+[S2(xc+hw,-10)]
        pg.stroke(pts,w=2.1,col=col)
        for i in range(1,len(pts)-1,1):
            px,py=pts[i]
            pg.stroke([(px,py),(px+rng.uniform(-5,5),py-rng.uniform(6,12))],w=1.0,col=col,amp=0.4,opac=0.85)
        if lab: pg.text(*S2(xc,fl-28),lab,size=13,col=INK,anchor="middle")
    if deep:
        pg.text((SB["x0"]+SB["x1"])/2,SB["y1"]+22,"deep!  180–320 m below pre-Q",size=15,col=PENCIL["deep"],anchor="middle")

# ---------- shared H2-family network ----------
G1=[(2.2,10.0),(3.2,5.5),(4.0,1.0)]           # az~160
SW=[(0.8,3.6),(2.0,2.0),(3.0,0.4)]            # SW-most valley (same family)
G2=[(0.5,2.0),(5.0,5.0),(9.5,7.5)]            # az~60
G3=[(11.5,7.6),(8.0,6.4),(4.8,5.4)]           # az~110
G4=[(7.8,10.0),(8.3,5.5),(8.8,1.2)]           # az~10
HW=26

def draw_h2_network(pg,h4_terminate=False,sw_ghost=False,sw_absent=False):
    corridor(pg,G1,HW,PENCIL['g1'],label="g1")
    if sw_ghost:
        cx,cy=corridor(pg,SW,HW,PENCIL['g1'],ghost=True)
        pg.text(cx[30],cy[30]-12,"absent?",size=16,col=PENCIL['g1'])
        for i in (12,30,48):
            pg.text(cx[i],cy[i]+6,"×",size=19,col=PENCIL['g1'],anchor="middle")
    elif not sw_absent:
        corridor(pg,SW,HW,PENCIL['g1'],label="g1")
    corridor(pg,G2,HW,PENCIL['g2'],label="g2")
    g3line=G3 if not h4_terminate else [(11.5,7.6),(8.6,6.55),(6.6,5.95)]
    cx3,cy3=corridor(pg,g3line,HW,PENCIL['g3'],label="g3")
    if h4_terminate:
        ex,ey=cx3[-1],cy3[-1]
        pg.stroke([(ex-4,ey-HW),(ex-2,ey),(ex-4,ey+HW)],w=2.4,col=INK)   # blunt end
        pg.text(ex-14,ey+44,"stops here!",size=16,col=PENCIL['g3'])
        pg.arrow(ex-20,ey+34,ex-2,ey+6,col=PENCIL['g3'])
        x2,y2=M(4.6,5.2)
        pg.text(x2-10,y2-30,"...never joins g2",size=14,col=INK)
    corridor(pg,G4,HW*0.9,PENCIL['g4'],label="g4")

SEC_H2=[(3.1,0.9,-120,PENCIL['g1'],"g1"),(5.3,0.8,-70,PENCIL['g2'],"g2"),
        (8.4,0.7,-95,PENCIL['g4'],"g4"),(10.6,0.6,-55,PENCIL['g3'],"g3")]
SEC_H5=[(3.1,0.9,-250,PENCIL['g1'],"g1"),(5.3,0.8,-190,PENCIL['g2'],"g2"),
        (8.4,0.7,-300,PENCIL['g4'],"g4"),(10.6,0.6,-200,PENCIL['g3'],"g3")]

def notes(pg,lines,x=730,y=520,col=INK,size=15.5):
    for i,ln in enumerate(lines):
        pg.text(x,y+i*24,ln,size=size,col=col)

# ================= H1 =================
pg=base_page("Hypothesis H1 — ONE generation","single erosional event; all valleys the same age (v1-vintage; incision 50–180 m)")
for i,cl in enumerate([[(1.2,1.2),(5.2,4.6),(9.8,7.8)],[(2.8,0.4),(6.8,3.6),(11.4,6.4)],[(0.4,3.4),(4.0,6.4),(8.2,9.6)]]):
    corridor(pg,cl,HW,PENCIL['g1'],label="g1")
pg.text(*M(5.2,9.2),"all ONE family — one ice-flow direction (strict H1s)",size=15,col=PENCIL['g1'])
section(pg,[(2.6,0.8,-90,PENCIL['g1'],"g1"),(5.9,0.9,-120,PENCIL['g1'],"g1"),(9.3,0.8,-75,PENCIL['g1'],"g1")])
notes(pg,["one event, one age everywhere —","no cross-cutting anywhere.","",
          "(weak variant H1w: orientations free,","still a single generation — same floors!)"])
pg.save("/tmp/denmark/hyp_sketch_H1.svg")

# ================= H2 =================
rng=np.random.default_rng(21)
pg=base_page("Hypothesis H2 — FOUR generations","the published reading: az families 160/60/110/10; younger cuts older")
draw_h2_network(pg)
x,y=M(3.85,4.35); pg.arrow(x-52,y+44,x-6,y+6,col=INK); pg.text(x-118,y+62,"g2 cuts g1",size=14)
x,y=M(8.35,6.05); pg.arrow(x+44,y+40,x+8,y+6,col=INK); pg.text(x+30,y+58,"g4 cuts g3",size=14)
section(pg,SEC_H2)
notes(pg,["four incision events, in order","g1 < g2 < g3 < g4 —","each junction records who cut whom."])
pg.save("/tmp/denmark/hyp_sketch_H2.svg")

# ================= H3 =================
rng=np.random.default_rng(22)
pg=base_page("Hypothesis H3 — the SW valley does NOT exist","H2's network, minus the mapped 'possible' segment in the south-west")
draw_h2_network(pg,sw_ghost=True)
section(pg,[(2.0,0.7,-95,PENCIL['g1'],"sw")]+SEC_H2[1:],missing="sw")
notes(pg,["everything as H2, except:","the SW segment is only 'possible' —","here we commit: it is NOT there.","Wells/TEM on that corridor should","find plain layer-cake."])
pg.save("/tmp/denmark/hyp_sketch_H3.svg")

# ================= H4 =================
rng=np.random.default_rng(23)
pg=base_page("Hypothesis H4 — the junction TERMINATES","H2's network, but g3 stops short — it never joins g2")
draw_h2_network(pg,h4_terminate=True)
section(pg,SEC_H2)
notes(pg,["same four generations as H2 —","the difference is pure CONNECTIVITY:","g3 ends blind before the junction.","(matters for groundwater pathways!)"])
pg.save("/tmp/denmark/hyp_sketch_H4.svg")

# ================= H5 =================
rng=np.random.default_rng(24)
pg=base_page("Hypothesis H5 — same network, DEEP incision","H2's map exactly — but valleys cut 180–320 m below the pre-Quaternary surface")
draw_h2_network(pg)
pg.text(*M(1.2,9.3),"map identical to H2 —",size=15,col=PENCIL['deep'])
pg.text(*M(1.2,8.7),"the difference is DEPTH (see section)",size=15,col=PENCIL['deep'])
section(pg,SEC_H5,deep=True)
notes(pg,["plan view cannot tell H2 from H5;","only depth-sensing data can.","(engineered contrast: boreholes are","censored ~100 m — predicted blind!)"])
pg.save("/tmp/denmark/hyp_sketch_H5.svg")
print("5 sketches written")
