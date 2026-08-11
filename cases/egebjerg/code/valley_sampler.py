# -*- coding: utf-8 -*-
"""
Egebjerg curvilinear-valley grammar sampler (borehole rung, first pass).

Scene model (declared simplifications):
  Facies classes: 0=TILL, 1=MW_SAND, 2=GL_CLAY (fine/glaciolacustrine), 3=PREQ (pre-Quaternary).
  Vertical logic at (x,y), elevation z (m DVR90), terrain zt:
    - regional pre-Quaternary surface zpq(x,y) = mu + smooth undulation (drawn per realization)
    - each valley j: centreline polyline, half-width hw_j, incision depth d_j (below LOCAL zpq),
      generation g_j; base elevation zb_j = zpq(x,y) - d_j where corridor covers (x,y)
    - effective Quaternary base zbase(x,y) = min_j zb_j over covering valleys, else zpq(x,y)
    - facies:  z <  zbase             -> PREQ
               zbase <= z < zpq       -> valley fill of the YOUNGEST covering generation whose
                                          incision reaches this depth (younging-order cross-cut)
               z >= zpq               -> Quaternary "cover" blanket (shared background beds)
  Hypotheses differ in RELATIONS:
    H1 single generation (one azimuth family, no cross-cuts -> motif rate structurally 0)
    H2 four generations G1<G2<G3<G4 (published reading; cross-cuts -> incision motifs)
    H3 = H2 minus the SW ("possible") segment  -> hit-map gap there
    H4 = H2 with a junction toggled join/terminate -> connectivity variant

Azimuth families are ASSUMPTION-flagged (egebjerg_prior_objects.json); not yet fit to the
published GEUS Bull. 20 map. This module proves the machinery on real well locations.
"""
import numpy as np

FACIES = {0:"TILL",1:"MW_SAND",2:"GL_CLAY",3:"PREQ"}
# model domain (SkyTEM x well sweet spot), UTM32/EUREF89 km
DOM = dict(X0=549000.0, X1=561000.0, Y0=6194000.0, Y1=6204000.0)
GEN_AZ = {1:160.0, 2:60.0, 3:110.0, 4:10.0}   # deg, per generation (assumption)

def _rng(seed): return np.random.default_rng(seed)

def _seg_dist(px, py, ax, ay, bx, by):
    """min distance from points (px,py) to segment a-b (vectorized over points)."""
    vx, vy = bx-ax, by-ay
    wx, wy = px-ax, py-ay
    L2 = vx*vx + vy*vy + 1e-9
    t = np.clip((wx*vx + wy*vy)/L2, 0.0, 1.0)
    cx, cy = ax+t*vx, ay+t*vy
    return np.hypot(px-cx, py-cy)

def _polyline_dist(px, py, pts):
    """min distance from points to a polyline given by list of (x,y)."""
    d = np.full(px.shape, np.inf)
    for (ax,ay),(bx,by) in zip(pts[:-1], pts[1:]):
        d = np.minimum(d, _seg_dist(px,py,ax,ay,bx,by))
    return d

def _centreline(rng, az_deg, jitter=15.0):
    """polyline crossing the domain along azimuth az (deg from N), with lateral wander."""
    cx = 0.5*(DOM["X0"]+DOM["X1"]); cy = 0.5*(DOM["Y0"]+DOM["Y1"])
    # offset the line laterally within the domain
    span = 0.5*np.hypot(DOM["X1"]-DOM["X0"], DOM["Y1"]-DOM["Y0"])
    th = np.deg2rad(az_deg + rng.normal(0, jitter))
    dirx, diry = np.sin(th), np.cos(th)             # az from N: x=E=sin, y=N=cos
    perpx, perpy = np.cos(th), -np.sin(th)
    off = rng.uniform(-0.45, 0.45)*(DOM["X1"]-DOM["X0"])
    ox, oy = cx+off*perpx, cy+off*perpy
    ts = np.linspace(-span, span, 5)
    pts=[]
    for i,t in enumerate(ts):
        wob = rng.normal(0, 350) if 0<i<len(ts)-1 else 0.0
        pts.append((ox+t*dirx+wob*perpx, oy+t*diry+wob*perpy))
    return pts

def _bed_stack(rng, ztop, zbot, thick=(3,12), probs=(0.5,0.3,0.2)):
    """background Quaternary cover beds top-down: list of (ztop,zbot,facies) in {0,1,2}."""
    beds=[]; z=ztop; classes=np.array([0,1,2])
    prev=None
    while z>zbot:
        h=rng.uniform(*thick)
        # mild Markov: avoid immediate repeat sometimes
        p=np.array(probs,float)
        if prev is not None: p[prev]*=0.5
        p/=p.sum()
        f=int(rng.choice(classes,p=p)); prev=f
        beds.append((z, z-h, f)); z-=h
    return beds

import os as _os
# Continuous infill sand-fraction knob (calibrated). INFILL_PSAND in [0,1] = probability a fill bed
# is MW_SAND; remainder split GL_CLAY(0.55)/TILL(0.45). Basal coarse-lag probability scales with it.
# (Legacy switches: INFILL_CLAY=1 -> psand~0.15; default None -> psand=0.45 sandy.)
def _psand():
    v=_os.environ.get("INFILL_PSAND")
    if v is not None: return float(v)
    return 0.15 if _os.environ.get("INFILL_CLAY","0")=="1" else 0.45

def _valley_motif(rng, zb, top):
    """valley fill motif from base zb up: basal coarse lag (prob scales with sandiness), then beds
    drawn MW_SAND w.p. psand else GL_CLAY/TILL. psand set by INFILL_PSAND (calibrated to data)."""
    ps=_psand(); beds=[]; z=zb
    if rng.random()<(0.30+0.55*ps):                    # basal coarse lag more likely if sandier
        h=rng.uniform(2,12); beds.append((min(z+h,top), z, 1)); z=min(z+h,top)
    classes=np.array([1,2,0]); p=np.array([ps,(1-ps)*0.55,(1-ps)*0.45])
    while z<top:
        h=rng.uniform(4,10); z2=min(z+h,top)
        f=int(rng.choice(classes,p=p)); beds.append((z2,z,f)); z=z2
    return [(a,b,f) for (a,b,f) in sorted(beds,key=lambda r:-r[0])]

class Scene:
    def __init__(self, rng, valleys, pqd_mu, pqd_amp, pqd_ph, cover, motifs):
        self.rng=rng; self.valleys=valleys
        self.pqd_mu=pqd_mu; self.pqd_amp=pqd_amp; self.pqd_ph=pqd_ph   # pre-Q DEPTH below terrain (m)
        self.cover=cover; self.motifs=motifs
    def pqd(self, x, y):
        """regional pre-Quaternary DEPTH below terrain (m, positive down)."""
        xn=(x-DOM["X0"])/(DOM["X1"]-DOM["X0"]); yn=(y-DOM["Y0"])/(DOM["Y1"]-DOM["Y0"])
        a1,a2=self.pqd_amp
        return (self.pqd_mu + a1*np.sin(2*np.pi*(xn*1.3)+self.pqd_ph[0])
                            + a2*np.sin(2*np.pi*(yn*1.1)+self.pqd_ph[1]))
    def _facies_from_beds(self, beds, z):
        for (ztop,zbot,f) in beds:
            if zbot<=z<ztop: return f
        return None
    def facies_column(self, x, y, zt, dd, dz=5.0):
        """return facies codes at 5 m samples from terrain zt down to zt-dd."""
        zs=np.arange(zt-dz*0.5, zt-dd, -dz)
        zpq=zt-float(self.pqd(np.array([x]),np.array([y]))[0])   # pre-Q ELEV = terrain - depth
        # covering valleys at this xy
        cov=[]
        for v in self.valleys:
            d=_polyline_dist(np.array([x]),np.array([y]),v["pts"])[0]
            if d<=v["hw"]:
                cov.append((v["g"], zpq - v["depth"]))   # (generation, base elev)
        zbase = min([zb for _,zb in cov], default=zpq)
        out=[]
        for z in zs:
            if z<zbase:
                out.append(3)                            # PREQ
            elif z>=zpq:
                f=self._facies_from_beds(self.cover, z)
                out.append(f if f is not None else 0)
            else:
                # valley fill: youngest generation whose incision reaches this depth
                elig=[(g,zb) for (g,zb) in cov if zb<=z]
                if not elig:
                    out.append(3)
                else:
                    g=max(elig,key=lambda t:t[0])[0]
                    m=self.motifs[g]
                    f=self._facies_from_beds(m, z-(zpq - dict((gg,zb) for gg,zb in cov)[g]))
                    out.append(f if f is not None else 0)
        return np.array(out, dtype=int)

def build_scene(hypo, seed):
    """construct a Scene realization for hypothesis in {H1,H2,H3,H4}."""
    rng=_rng(seed)
    # pre-Quaternary DEPTH below terrain (m): calibrated to observed median depth-to-base ~37.5 m
    # (E Jutland uplands; earlier absolute-elevation prior was the calibration bug).
    pqd_mu=rng.uniform(28,48); pqd_amp=(rng.uniform(4,12),rng.uniform(4,12))
    pqd_ph=(rng.uniform(0,6.28),rng.uniform(0,6.28))
    cover=_bed_stack(rng, 120.0, -20.0)   # cover beds span terrain-relative depths (top-down)
    # generations present
    if hypo=="H1":
        gens=[1]; az={1:rng.uniform(0,180)}
    else:
        gens=[1,2,3,4]; az=dict(GEN_AZ)
    # valleys per generation
    valleys=[]
    for g in gens:
        nv = rng.integers(1,3) if hypo!="H1" else rng.integers(2,4)
        for _ in range(nv):
            pts=_centreline(rng, az[g])
            hw=rng.uniform(250,1250)                     # half-width (0.5-2.5 km valley)
            depth=rng.uniform(50,180)
            valleys.append(dict(g=g, pts=pts, hw=hw, depth=depth))
    # H3: drop the SW-most valley (lowest mean x+? ) as the "possible" segment
    if hypo=="H3" and valleys:
        key=lambda v: np.mean([p[0] for p in v["pts"]])+np.mean([p[1] for p in v["pts"]])
        sw=min(valleys,key=key); valleys=[v for v in valleys if v is not sw]
    # H4: toggle a junction -> shorten one valley (terminate) vs full (join)
    if hypo=="H4" and valleys:
        v=valleys[rng.integers(len(valleys))]
        if rng.random()<0.5:
            v["pts"]=v["pts"][:3]                        # terminate early
    # motif templates per generation (base at 0, up to a generous top)
    motifs={g:_valley_motif(rng, 0.0, 200.0) for g in set(v["g"] for v in valleys)}
    for g in gens: motifs.setdefault(g,_valley_motif(rng,0.0,200.0))
    return Scene(rng, valleys, pqd_mu, pqd_amp, pqd_ph, cover, motifs)

if __name__=="__main__":
    s=build_scene("H2", 1)
    c=s.facies_column(555000,6199000, 60.0, 120.0)
    print("sample column facies:", c[:24], "...", "n valleys", len(s.valleys))
