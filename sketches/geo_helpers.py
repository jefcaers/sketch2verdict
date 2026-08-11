# -*- coding: utf-8 -*-
"""Shared helpers to draw Hoyer-et-al-2015-style geological sketches (SVG):
organic facies-filled valleys over layered pre-Quaternary, in the Danish buried-valley palette."""
import numpy as np, html
def esc(s): return html.escape(str(s),quote=True)
FONT="Segoe UI, Calibri, Arial, sans-serif"

# Hoyer 2015 palette
PAL=dict(
 palaeogene="#26356e",   # Palaeogene clay (navy)
 miocene="#a9c9e0",      # Miocene sand (light blue)
 claytill="#5b3a22",     # clay till (dark brown)
 mwclay="#e0b23c",       # meltwater clay (golden)
 sandtill="#a5342b",     # sand till (brick red)
 mwsand="#c77a3a",       # meltwater sand (orange-brown)
 open="#d9d2c4",         # neutral 'fill lithology OPEN'
)
FACIES_LEGEND=[("Palaeogene clay","palaeogene"),("Miocene sand","miocene"),
               ("Clay till","claytill"),("Meltwater clay","mwclay"),
               ("Sand till","sandtill"),("Meltwater sand","mwsand")]

def wavy(x0,x1,z,amp,ph,n=48,k=1.0):
    xs=np.linspace(x0,x1,n); zz=z+amp*np.sin(k*np.linspace(0,2*np.pi,n)+ph)
    return list(zip(xs,zz))

class Geo:
    """coordinate + drawing context. SX,SZ map data->pixels."""
    def __init__(self,SX,SZ): self.S=[]; self.SX=SX; self.SZ=SZ; self._cid=0
    def path(self,pts,fill,stroke="none",sw=0,dash=None,opac=1.0,clip=None):
        d="M "+" L ".join(f"{self.SX(x):.1f} {self.SZ(z):.1f}" for x,z in pts)+" Z"
        dd=f' stroke-dasharray="{dash}"' if dash else ""
        cl=f' clip-path="url(#{clip})"' if clip else ""
        self.S.append(f'<path d="{d}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"{dd} opacity="{opac}"{cl}/>')
    def polyline(self,pts,stroke,sw=1.0,dash=None,opac=1.0,clip=None):
        d="M "+" L ".join(f"{self.SX(x):.1f} {self.SZ(z):.1f}" for x,z in pts)
        dd=f' stroke-dasharray="{dash}"' if dash else ""
        cl=f' clip-path="url(#{clip})"' if clip else ""
        self.S.append(f'<path d="{d}" fill="none" stroke="{stroke}" stroke-width="{sw}"{dd} opacity="{opac}"{cl}/>')
    def clip_poly(self,pts):
        self._cid+=1; cid=f"cl{self._cid}"
        d="M "+" L ".join(f"{self.SX(x):.1f} {self.SZ(z):.1f}" for x,z in pts)+" Z"
        self.S.append(f'<clipPath id="{cid}"><path d="{d}"/></clipPath>'); return cid
    def text(self,x,z,s,size=11,col="#1a1a1a",weight="400",anchor="start",italic=False,px=False):
        X,Z=(x,z) if px else (self.SX(x),self.SZ(z))
        st=' font-style="italic"' if italic else ''
        self.S.append(f'<text x="{X:.1f}" y="{Z:.1f}" font-size="{size}" font-weight="{weight}" fill="{col}" text-anchor="{anchor}"{st} font-family="{FONT}">{esc(s)}</text>')
    def blob(self,xc,zc,rx,rz,fill,rot=0,opac=1.0,clip=None):
        cl=f' clip-path="url(#{clip})"' if clip else ""
        self.S.append(f'<ellipse cx="{self.SX(xc):.1f}" cy="{self.SZ(zc):.1f}" rx="{rx:.1f}" ry="{rz:.1f}" fill="{fill}" opacity="{opac}" transform="rotate({rot} {self.SX(xc):.1f} {self.SZ(zc):.1f})"{cl}/>')

def valley_walls(xc, wtop, wfloor, ztop, zfloor, rng, wob=0.10):
    """organic valley cross-section outline (top boundary flat at ztop, U/V walls, wavy floor).
    returns (outline_pts for clip, floor_pts)."""
    # left wall down, wavy floor, right wall up
    nL=14
    zs=np.linspace(ztop,zfloor,nL)
    frac=(zs-ztop)/(zfloor-ztop+1e-9)
    halfw=wtop/2+(wfloor/2-wtop/2)*frac
    lx=xc-halfw+rng.normal(0,wob,nL)*halfw; lz=zs
    rx=xc+halfw+rng.normal(0,wob,nL)*halfw; rz=zs
    # wavy floor between
    fx=np.linspace(lx[-1],rx[-1],10); fz=zfloor+rng.normal(0,abs(zfloor-ztop)*0.02,10)
    outline=list(zip(lx,lz))+list(zip(fx,fz))+list(zip(rx[::-1],rz[::-1]))
    return outline
