# -*- coding: utf-8 -*-
"""Two-fidelity forwards + frozen feature extraction (NICU_PREREGISTRATION.md).
Gravity gz (point-mass per cell, mGal) · TMI (induced dipole, nT, B0=55000 nT, I=70, D=0)
· EM proxy (sigma-V vertical-dipole kernel, conductor cells sigma>1 S/m). Noise per prereg."""
import numpy as np
G=6.674e-11; B0=55000e-9; INC=np.deg2rad(70.0)
FHAT=np.array([np.cos(INC),0.0,np.sin(INC)])   # z positive down

GXY=np.linspace(0,4000,21); EXY=np.linspace(0,4000,11)
GS=np.array([(x,y,0.0) for x in GXY for y in GXY])
ES=np.array([(x,y,0.0) for x in EXY for y in EXY])

def _r(stns,c):
    dx=stns[:,0,None]-c['x'][None,:]; dy=stns[:,1,None]-c['y'][None,:]; dz=c['z'][None,:]
    r2=dx*dx+dy*dy+dz*dz; return dx,dy,dz,np.sqrt(r2)

def grav(c):
    dx,dy,dz,r=_r(GS,c)
    gz=(G*(c['drho']*1000*c['V'])[None,:]*dz/r**3).sum(1)*1e5
    return gz.reshape(21,21)

def tmi(c):
    dx,dy,dz,r=_r(GS,c)
    rf=(dx*FHAT[0]+dy*FHAT[1]+dz*FHAT[2])/r
    pre=(c['dk']*c['V'])[None,:]*B0/(4*np.pi)
    dT=(pre*(3*rf**2-1.0)/r**3).sum(1)*1e9
    return dT.reshape(21,21)

def em(c):
    m=c['sig']>1.0
    if m.sum()==0: return np.zeros((11,11))
    cc={k:v[m] for k,v in c.items()}
    dx,dy,dz,r=_r(ES,cc)
    e=((cc['sig']*cc['V'])[None,:]*(2*dz*dz-dx*dx-dy*dy)/r**5).sum(1)
    return e.reshape(11,11)

def add_noise(g,mm,e,rng):
    g=g+rng.normal(0,0.05,g.shape)
    mm=mm+rng.normal(0,2.0,mm.shape)
    fl=0.005*np.abs(e).max() if np.abs(e).max()>0 else 1e-12
    e=e*(1+rng.normal(0,0.05,e.shape))+rng.normal(0,fl,e.shape)
    return g,mm,e

def _shape_feats(M,thr,cell_km):
    """area (km2), aspect, from thresholded map; peak location."""
    W=np.clip(M-thr,0,None)
    area=float((W>0).sum())*cell_km**2
    ij=np.unravel_index(np.argmax(M),M.shape)
    if W.sum()<=0: return area,1.0,ij
    ii,jj=np.meshgrid(range(M.shape[0]),range(M.shape[1]),indexing='ij')
    w=W/W.sum(); mi=(w*ii).sum(); mj=(w*jj).sum()
    c11=(w*(ii-mi)**2).sum(); c22=(w*(jj-mj)**2).sum(); c12=(w*(ii-mi)*(jj-mj)).sum()
    ev=np.linalg.eigvalsh([[c11,c12],[c12,c22]]); ev=np.clip(ev,1e-9,None)
    return area,float(np.sqrt(ev[1]/ev[0])),ij

def features(g,mm,e):
    eps=1e-9
    gmax=max(g.max(),eps); ga,gasp,gij=_shape_feats(g,0.3,0.2)
    gg=np.hypot(*np.gradient(g)); gsharp=float(gg.max()/gmax)
    am=np.abs(mm); mmax=max(am.max(),eps); ma,masp,_=_shape_feats(am,20.0,0.2)
    emax=max(e.max(),eps); ea,easp,eij=_shape_feats(e,0.5*emax,0.4)
    gx,gy=GXY[gij[0]],GXY[gij[1]]; ex,ey=EXY[eij[0]],EXY[eij[1]]
    off=np.hypot(gx-ex,gy-ey)/1000.0
    return np.array([np.log10(gmax),ga,gasp,gsharp,
                     np.log10(mmax),ma,masp,
                     np.log10(emax),ea,easp,
                     off,np.log10(gmax)-np.log10(emax)])
SETS=dict(GRAV=[0,1,2,3],MAG=[4,5,6],EM=[7,8,9],JOINT=list(range(12)))
FNAMES=["g_logmax","g_area","g_aspect","g_sharp","m_logmax","m_area","m_aspect",
        "e_logmax","e_area","e_aspect","off_eg_km","lr_g_e"]
