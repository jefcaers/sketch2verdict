# -*- coding: utf-8 -*-
"""Five hand-drawn crater-study sketches (impact_scene_grammar_final.json):
1 shared scene · 2 reading A (dense uplift) · 3 reading B (breccia column) ·
4 Woodleigh diameter families · 5 the gravity-ambiguity open question.
Same field-notebook style as the Denmark set (wobbly ink, hachures, pencil washes, Humor Sans)."""
import numpy as np, html
from PIL import ImageFont
def esc(s): return html.escape(str(s),quote=True)
FONT="Architects Daughter, DejaVu Sans"
FONT_SCALE=1.3   # larger, legible sketch annotations
_HANDFONT="/root/.fonts/ArchitectsDaughter-Regular.ttf"
_fcache={}
def _measure(size):
    k=max(6,int(round(size)))
    if k not in _fcache:
        try: _fcache[k]=ImageFont.truetype(_HANDFONT,k)
        except Exception: _fcache[k]=None
    return _fcache[k]
INK="#000000"; PAPER="#ffffff"; RED="#9c2f18"
COL=dict(cover='#c9b98a',target='#7a8ea0',base='#b0563c',brec='#8a8375',dense='#b0563c',grav='#3f5d8a')
rng=np.random.default_rng(30)

def wob(pts,amp=2.2,n=None):
    P=np.array(pts,float)
    d=np.r_[0,np.cumsum(np.hypot(np.diff(P[:,0]),np.diff(P[:,1])))]; L=d[-1]
    if L<1: return P
    if n is None: n=max(int(L/7),8)
    t=np.linspace(0,L,n)
    x=np.interp(t,d,P[:,0]); y=np.interp(t,d,P[:,1])
    dx=np.gradient(x); dy=np.gradient(y); nn=np.hypot(dx,dy)+1e-9
    noise=np.convolve(rng.normal(0,1,n+8),np.ones(9)/9,'same')[4:n+4]
    return np.c_[x+(-dy/nn)*noise*amp, y+(dx/nn)*noise*amp]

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
    def wash(self,pts,col,opac=0.20,amp=3.0):
        P=wob(pts,amp)
        d="M "+" L ".join(f"{x:.1f} {y:.1f}" for x,y in P)+" Z"
        self.S.append(f'<path d="{d}" fill="{col}" opacity="{opac}" stroke="none"/>')
    def text(self,x,y,s,size=17,col=INK,rot=None,anchor="start",opac=1.0):
        s=str(s); size=size*FONT_SCALE; base=rot if rot is not None else rng.uniform(-1.6,1.6)
        f=_measure(size)
        if f is None:
            self.S.append(f'<text x="{x:.0f}" y="{y:.0f}" font-size="{size}" fill="{col}" text-anchor="{anchor}" opacity="{opac}" transform="rotate({base:.1f} {x:.0f} {y:.0f})" font-family="{FONT}">{esc(s)}</text>')
            return
        widths=[f.getlength(ch) for ch in s]; total=sum(widths)
        if anchor=="middle": x0=x-total/2
        elif anchor=="end": x0=x-total
        else: x0=x
        # per-character jitter + a gently wandering baseline so repeats stop looking stamped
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
        self.S.append('</svg>'); open(fn,"w",encoding="utf-8").write("\n".join(self.S))

# ---- layout: plan (left square) + gravity strip + section (right) ----
PB=dict(cx=240,cy=340,half=180)                 # plan: 120x120 km -> 3 px/km
def P2(x_km,y_km): return (PB['cx']+x_km*3, PB['cy']-y_km*3)
GB=dict(x0=470,x1=1070,y0=170,y1=225)           # gravity strip
SBx=dict(x0=470,x1=1070,y0=245,y1=520)          # section: x -60..60 km, z 0..6 km
def S2(x_km,z_km): return (SBx['x0']+(x_km+60)/120*(SBx['x1']-SBx['x0']), SBx['y0']+z_km/6*(SBx['y1']-SBx['y0']))

def circle(pg,r_km,col=INK,w=2.0,dash=None,label=None,lab_ang=45):
    th=np.linspace(0,2*np.pi,72)
    pts=[(PB['cx']+r_km*3*np.cos(t),PB['cy']+r_km*3*np.sin(t)) for t in th]
    pg.stroke(pts,w=w,col=col,dash=dash,close=False)
    if label:
        a=np.deg2rad(lab_ang)
        pg.text(PB['cx']+(r_km*3+12)*np.cos(a),PB['cy']-(r_km*3+12)*np.sin(a),label,size=13,col=col)

def stipple(pg,inside,n,col):
    """inside(x,y)->bool over px region bbox; scatter dots (breccia symbol)."""
    got=0; tries=0
    while got<n and tries<n*40:
        tries+=1
        x=rng.uniform(SBx['x0'],SBx['x1']); y=rng.uniform(SBx['y0'],SBx['y1'])
        if inside(x,y):
            pg.S.append(f'<circle cx="{x:.0f}" cy="{y:.0f}" r="{rng.uniform(0.8,1.6):.1f}" fill="{col}" opacity="0.7"/>')
            got+=1

def hatch(pg,inside,n,col,ang=0.8):
    got=0; tries=0
    while got<n and tries<n*40:
        tries+=1
        x=rng.uniform(SBx['x0'],SBx['x1']); y=rng.uniform(SBx['y0'],SBx['y1'])
        if inside(x,y):
            L=rng.uniform(6,11)
            pg.stroke([(x-L*np.cos(ang),y-L*np.sin(ang)),(x+L*np.cos(ang),y+L*np.sin(ang))],w=1.0,col=col,amp=0.4,opac=0.7)
            got+=1

def base_page(title,subtitle,plan_title="plan view (buried)"):
    pg=Page()
    pg.text(56,54,title,size=26,rot=-0.8)
    pg.text(56,84,subtitle,size=15,col=INK,rot=-0.4)
    # plan frame
    fr=[(PB['cx']-PB['half'],PB['cy']-PB['half']),(PB['cx']+PB['half'],PB['cy']-PB['half']),
        (PB['cx']+PB['half'],PB['cy']+PB['half']),(PB['cx']-PB['half'],PB['cy']+PB['half']),
        (PB['cx']-PB['half'],PB['cy']-PB['half'])]
    pg.stroke(fr,w=2.3)
    pg.text(PB['cx']-PB['half'],PB['cy']-PB['half']-10,plan_title,size=15,col=INK)
    # scale + north
    pg.stroke([(PB['cx']-PB['half']+12,PB['cy']+PB['half']-14),(PB['cx']-PB['half']+12+60,PB['cy']+PB['half']-14)],w=2.2)
    pg.text(PB['cx']-PB['half']+78,PB['cy']+PB['half']-9,"20 km",size=13)
    pg.arrow(PB['cx']+PB['half']-26,PB['cy']-PB['half']+44,PB['cx']+PB['half']-26,PB['cy']-PB['half']+12)
    pg.text(PB['cx']+PB['half']-32,PB['cy']-PB['half']+58,"N",size=15)
    # gravity strip frame (just a baseline)
    pg.stroke([(GB['x0'],GB['y1']),(GB['x1'],GB['y1'])],w=1.3,dash="7,6",opac=0.7)
    pg.text(GB['x0'],GB['y0']-6,"measured gravity anomaly",size=14,col=INK)
    # section frame
    fr2=[(SBx['x0'],SBx['y0']),(SBx['x1'],SBx['y0']),(SBx['x1'],SBx['y1']),(SBx['x0'],SBx['y1']),(SBx['x0'],SBx['y0'])]
    pg.stroke(fr2,w=2.2)
    pg.text(SBx['x0'],SBx['y1']+20,"radial cross-section (axisymmetric); depth 0–6 km; half-width 60 km",size=13.5,col=INK)
    for z in (0,2,4,6):
        x,y=S2(-60,z); pg.stroke([(x-5,y),(x,y)],w=1.5,amp=0.3); pg.text(x-9,y+4,f"{z}",size=12,anchor="end")
    pg.text(SBx['x0']-11,SBx['y0']-8,"km",size=12,anchor="end")
    return pg

def strata(pg,cover=True):
    """cover slab + target bedding + basement with '+' marks."""
    if cover:
        for zz in (0.5,1.0):
            pg.stroke([S2(x,zz) for x in np.linspace(-60,60,25)],w=1.1,col='#9a8a5e',dash="9,7",opac=0.6)
        pg.text(*S2(-57,1.0),"post-impact cover",size=13,col=INK)
    pg.stroke([S2(x,1.5) for x in np.linspace(-60,60,25)],w=1.8)
    for zz in (2.3,3.1,3.9):
        pg.stroke([S2(x,zz) for x in np.linspace(-60,60,25)],w=1.2,col=COL['target'],opac=0.8)
    pg.text(*S2(-57,3.0),"target rocks",size=13,col=INK)
    pg.stroke([S2(x,4.5) for x in np.linspace(-60,60,25)],w=1.8)
    for _ in range(70):
        x=rng.uniform(-58,58); z=rng.uniform(4.7,5.9)
        px,py=S2(x,z)
        L=rng.uniform(2.4,4.8); th=rng.uniform(-0.6,0.6)
        wv=rng.uniform(0.8,1.3); op=rng.uniform(0.5,0.85)
        ct,st=np.cos(th),np.sin(th)
        R=lambda dx,dy:(px+dx*ct-dy*st, py+dx*st+dy*ct)
        pg.stroke([R(-L,0),R(L*rng.uniform(0.8,1.15),0)],w=wv,col=COL['base'],amp=0.3,opac=op)
        pg.stroke([R(0,-L*rng.uniform(0.8,1.15)),R(0,L)],w=wv,col=COL['base'],amp=0.3,opac=op)
    pg.text(*S2(57,5.75),"crystalline basement",size=12,col=INK,anchor="end")

def central_cone(pg,mode,apex=1.7):
    """mode: 'A' dense hatch, 'B' breccia stipple, 'split' half/half, 'none'."""
    tri=[S2(-12,4.5),S2(0,apex),S2(12,4.5)]
    def inside(x,y):
        (x0,y0),(x1,y1),(x2,y2)=tri
        d=lambda ax,ay,bx,by: (x-bx)*(ay-by)-(ax-bx)*(y-by)
        b1,b2,b3=d(x0,y0,x1,y1)<0,d(x1,y1,x2,y2)<0,d(x2,y2,x0,y0)<0
        return b1==b2==b3
    pg.stroke(tri+[tri[0]],w=2.3,close=False)
    if mode=='A': hatch(pg,inside,150,COL['dense'])
    elif mode=='B': stipple(pg,inside,220,COL['brec'])
    elif mode=='split':
        hatch(pg,lambda x,y: inside(x,y) and x<S2(0,0)[0],80,COL['dense'])
        stipple(pg,lambda x,y: inside(x,y) and x>=S2(0,0)[0],120,COL['brec'])
        pg.stroke([S2(0,apex),S2(0,4.5)],w=1.4,dash="6,5",opac=0.8)

def ring_lobes(pg,r=29,tube=5,zc=3.0,dash=None,col=None,label=True):
    for s in (-1,1):
        th=np.linspace(0,2*np.pi,40)
        pts=[S2(s*r+tube*0.9*np.cos(t), zc+0.55*np.sin(t)) for t in th]
        pg.stroke(pts,w=1.9,col=col or INK,dash=dash)
        if not dash:
            cxp,czp=s*r,zc
            stipple(pg,lambda x,y,cx=cxp: (x-S2(cx,0)[0])**2/( (tube*0.9*5)**2 )+(y-S2(0,czp)[1])**2/(26**2)<1,60,COL['brec'])
    if label: pg.text(*S2(r-4,2.2),"breccia ring",size=13,col=INK)

def gravity_curve(pg,kind,col=COL['grav'],label=None,opac=1.0):
    xs=np.linspace(-60,60,80)
    if kind=='high':   g=-8*np.exp(-(xs/30)**2)-6*np.exp(-((abs(xs)-29)/7)**2)+13*np.exp(-(xs/9)**2)
    elif kind=='low':  g=-10*np.exp(-(xs/26)**2)-6*np.exp(-((abs(xs)-29)/7)**2)-5*np.exp(-(xs/9)**2)
    y0=GB['y1']; sc=1.8
    pts=[(GB['x0']+(x+60)/120*(GB['x1']-GB['x0']), y0-g[i]*sc-14) for i,x in enumerate(xs)]
    pg.stroke(pts,w=2.2,col=col,opac=opac)
    if label:
        pg.text(pts[8][0],pts[8][1]-10,label,size=13,col=col)

def notes(pg,lines,x=56,y=580,col=INK,size=15.5):
    for i,ln in enumerate(lines): pg.text(x,y+i*24,ln,size=size,col=col)

def outcome(pg,lines,x=640,y=580):
    pg.text(x,y,"outcome (open GA gravity, α=.025):",size=14.5,col=RED)
    for i,ln in enumerate(lines): pg.text(x+14,y+24+i*22,ln,size=14,col=RED)

def plan_common(pg,ring_dash=None):
    circle(pg,12,label="central zone",lab_ang=120)
    circle(pg,29,dash=ring_dash or "0",label=None); circle(pg,24)
    pg.text(*P2(20,-25),"breccia ring",size=13,col=INK)
    circle(pg,34,dash="8,7",label="rim (buried)",lab_ang=210)

# ============ 1 — shared scene ============
pg=base_page("Impact crater — the shared scene (ONE prior)","cover · target · basement · central zone · breccia ring — younging: basement → target → center → ring → cover")
plan_common(pg)
strata(pg); central_cone(pg,'split'); ring_lobes(pg)
gravity_curve(pg,'high',opac=0.5,label="A?"); gravity_curve(pg,'low',opac=0.5,label="B?")
pg.text(*S2(0,1.25),"central zone — TWO readings, both in the prior (w=0.5 each)",size=13.5,anchor="middle")
notes(pg,["the LLM schema flagged the center as an OPEN QUESTION;","the geologist carried BOTH readings into the original prior —","the falsification test adjudicates.  (provenance tags:","annotation / assumption / literature / elicited-alternative)"])
pg.save("/tmp/denmark/crater_sketch_1_scene.svg")

# ============ 2 — reading A ============
rng=np.random.default_rng(31)
pg=base_page("Reading A — dense central UPLIFT","central zone = uplifted crystalline basement (rho~2.67) → central gravity HIGH")
plan_common(pg); strata(pg); central_cone(pg,'A'); ring_lobes(pg)
gravity_curve(pg,'high',label="central HIGH")
x,y=S2(0,3.2); pg.arrow(x-110,y+34,x-20,y+4); pg.text(x-252,y+44,"dense rock, pushed up",size=14)
notes(pg,["the classic textbook reading:","rebound lifts dense basement into the","crater center → a gravity bump in the","middle of the annular low.","","variant (crystalline target): shock-reduced","core rho~2.52 — as drilled at Woodleigh"])
outcome(pg,["Tookoonooka: FALSIFIED (OD p=.016)","Woodleigh (measured rho + shock core):","  survives, marginally (OD p=.066)"])
pg.save("/tmp/denmark/crater_sketch_2_readingA.svg")

# ============ 3 — reading B ============
rng=np.random.default_rng(32)
pg=base_page("Reading B — BRECCIA column","central zone = brecciated, low-density fill (rho~2.32) → central gravity LOW")
plan_common(pg); strata(pg); central_cone(pg,'B'); ring_lobes(pg)
gravity_curve(pg,'low',label="one broad LOW")
x,y=S2(0,2.6); pg.arrow(x+94,y-70,x+16,y-12); pg.text(x+30,y-80,"smashed-up, porous",size=14)
notes(pg,["Pilkington & Grieve (1992): terrestrial craters","characteristically show gravity LOWS —","expected for sedimentary / marine targets.","(density order: center < target, enforced)"])
outcome(pg,["Tookoonooka: SURVIVES (OD p=.098)","— the data prefer the breccia center"])
pg.save("/tmp/denmark/crater_sketch_3_readingB.svg")

# ============ 4 — Woodleigh diameter ============
rng=np.random.default_rng(33)
pg=base_page("Woodleigh — which DIAMETER?","the published debate: D ~ 40 vs 70 vs 120 km — three ring families, one test",plan_title="plan view — three proposed rims")
circle(pg,12,label="central zone",lab_ang=120)
for r,dsh,cl in ((20,"6,5","#8a5a3c"),(35,None,"#3f6d4e"),(58,"6,5","#8a5a3c")):
    circle(pg,r,dash=dsh,col=cl,w=2.2)
pg.text(*P2(-4,-15),"D40",size=14,col="#8a5a3c"); pg.text(*P2(-6,-31),"D70",size=14,col="#3f6d4e")
pg.text(*P2(-8,-52),"D120",size=14,col="#8a5a3c")
strata(pg); central_cone(pg,'A');
for r,dsh,cl in ((20,"6,5","#8a5a3c"),(35,None,"#3f6d4e"),(58,"6,5","#8a5a3c")):
    ring_lobes(pg,r=r,dash=dsh,col=cl,label=False)
pg.text(*S2(35,2.15),"ring at D70",size=12.5,col="#3f6d4e")
gravity_curve(pg,'high')
notes(pg,["same scene, three diameter families —","the ring radius is the hypothesis.","Regional-field treatment matters, so the","test is run under BOTH treatments."])
outcome(pg,["D40: falsified (both regionals)","D70: SURVIVES (both regionals)","D120: falsified (both regionals)"])
pg.save("/tmp/denmark/crater_sketch_4_diameter.svg")

# ============ 5 — the ambiguity ============
rng=np.random.default_rng(34)
pg=Page()
pg.text(56,54,"Open question — two centers, ONE gravity curve",size=26,rot=-0.8)
pg.text(56,84,"breccia column THROUGH the uplift  vs  low-density lens ABOVE a dense uplift — gravity cannot tell",size=15,col=INK)
def mini(x0,mode,title):
    global SBx
    SBx=dict(x0=x0,x1=x0+460,y0=250,y1=500)
    fr=[(SBx['x0'],SBx['y0']),(SBx['x1'],SBx['y0']),(SBx['x1'],SBx['y1']),(SBx['x0'],SBx['y1']),(SBx['x0'],SBx['y0'])]
    pg.stroke(fr,w=2.1); pg.text(SBx['x0'],SBx['y0']-10,title,size=15)
    strata(pg,cover=True)
    if mode=='through':
        central_cone(pg,'A')
        # breccia pipe punching through
        pipe=[S2(-4,1.5),S2(-3,4.4),S2(3,4.4),S2(4,1.5)]
        pg.wash(pipe,PAPER,opac=1.0); pg.stroke(pipe+[pipe[0]],w=1.8)
        stipple(pg,lambda x,y: SBx['x0']<x<SBx['x1'] and abs(x-(S2(0,0)[0]))<16 and S2(0,1.5)[1]<y<S2(0,4.4)[1],90,COL['brec'])
    else:
        central_cone(pg,'A')
        lens=[S2(-11,1.5),S2(-8,2.4),S2(0,2.7),S2(8,2.4),S2(11,1.5)]
        pg.wash(lens+[S2(11,1.5),S2(-11,1.5)],PAPER,opac=1.0)
        pg.stroke(lens,w=1.8); stipple(pg,lambda x,y: abs(x-S2(0,0)[0])<30 and S2(0,1.6)[1]<y<S2(0,2.6)[1],70,COL['brec'])
    ring_lobes(pg,label=False)
gb=dict(x0=100,x1=1020,y0=150,y1=205)
GB.update(gb)
xs=np.linspace(-60,60,80); g=-6*np.exp(-(xs/26)**2)-5*np.exp(-((abs(xs)-29)/7)**2)+3*np.exp(-(xs/9)**2)
pts=[(GB['x0']+(x+60)/120*(GB['x1']-GB['x0']), GB['y1']-g[i]*1.8-12) for i,x in enumerate(xs)]
pg.stroke([(GB['x0'],GB['y1']),(GB['x1'],GB['y1'])],w=1.2,dash="7,6",opac=0.7)
pg.stroke(pts,w=2.4,col=COL['grav'])
pg.text(GB['x0'],GB['y0']-4,"ONE gravity curve — produced by BOTH configurations below  (~ same Δg!)",size=14.5,col=COL['grav'])
mini(100,'through',"(i) breccia column through the uplift")
mini(600,'lens',"(ii) low-density lens above dense uplift")
pg.text(560,560,"vs",size=30,anchor="middle")
for i,ln in enumerate(["the two readings predict the same gravity anomaly;","SEISMIC (geometry of reflectors) is what separates them.","Recorded as an open_question in the schema."]):
    pg.text(100,600+i*26,ln,size=15.5)
pg.save("/tmp/denmark/crater_sketch_5_ambiguity.svg")
print("5 crater sketches written")
