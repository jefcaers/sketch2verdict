# -*- coding: utf-8 -*-
"""SKETCHING-STYLE — the project's hand-drawn field-notebook figure style (named, reusable).

Recipe (what makes the look):
  * cream paper (#f8f4e6) with faint speckle
  * wobbly ink lines: resample any polyline, add smoothed gaussian noise perpendicular (wob())
  * ink #3a3127, round caps; double-stroke frames
  * geological symbols by hand: inward-tick hachures (valley/scarp), '+' marks (crystalline
    basement), dot stipple (breccia/diatreme fill), short dashes (cover), long wobbly lines (bedding)
  * colored-pencil washes: low-opacity fills (~0.2) in muted palette
  * handwritten labels: Humor Sans (apt: fonts-humor-sans), each with a small random rotation
  * annotations as arrows + short notes; verdict/outcome notes in red pencil (#a34434)
  * provenance can be encoded in label color (ink = annotated, orange = assumption)
Used by: hand_sketches.py (Denmark H1–H5), crater_sketches.py (crater study), tkc_sketches.py (DO-27).
"""
import numpy as np, html
from PIL import ImageFont
def esc(s): return html.escape(str(s),quote=True)
FONT="Architects Daughter, DejaVu Sans"
FONT_SCALE=1.0   # global handwriting size multiplier (set per-figure before drawing)
_HANDFONT="/root/.fonts/ArchitectsDaughter-Regular.ttf"; _fcache={}
def _measure(size):
    k=max(6,int(round(size)))
    if k not in _fcache:
        try: _fcache[k]=ImageFont.truetype(_HANDFONT,k)
        except Exception: _fcache[k]=None
    return _fcache[k]
INK="#000000"; PAPER="#ffffff"; RED="#9c2f18"; ASSUME="#c07f2e"
rng=np.random.default_rng(1)
def set_seed(s):
    global rng; rng=np.random.default_rng(s)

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
        if opac < 0.95:   # no solid color shading
            return
        P=wob(pts,amp)
        d="M "+" L ".join(f"{x:.1f} {y:.1f}" for x,y in P)+" Z"
        self.S.append(f'<path d="{d}" fill="{PAPER}" opacity="1.0" stroke="none"/>')
    def text(self,x,y,s,size=17,col=INK,rot=None,anchor="start",opac=1.0):
        s=str(s); size=size*FONT_SCALE; base=rot if rot is not None else rng.uniform(-1.6,1.6)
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
    def dots(self,inside,bbox,n,col,rmax=1.6):
        got=0; tries=0
        x0,x1,y0,y1=bbox
        while got<n and tries<n*40:
            tries+=1
            x=rng.uniform(x0,x1); y=rng.uniform(y0,y1)
            if inside(x,y):
                self.S.append(f'<circle cx="{x:.0f}" cy="{y:.0f}" r="{rng.uniform(0.8,rmax):.1f}" fill="{col}" opacity="0.7"/>')
                got+=1
    def plus_marks(self,inside,bbox,n,col,L=3.4):
        got=0; tries=0
        x0,x1,y0,y1=bbox
        while got<n and tries<n*40:
            tries+=1
            x=rng.uniform(x0,x1); y=rng.uniform(y0,y1)
            if inside(x,y):
                self.stroke([(x-L,y),(x+L,y)],w=1.0,col=col,amp=0.2,opac=0.6)
                self.stroke([(x,y-L),(x,y+L)],w=1.0,col=col,amp=0.2,opac=0.6)
                got+=1
    def save(self,fn):
        self.S.append('</svg>'); open(fn,"w",encoding="utf-8").write("\n".join(self.S))
