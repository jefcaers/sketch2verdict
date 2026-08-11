# -*- coding: utf-8 -*-
"""
Observed CBA grid -> regional removed -> residual crater anomaly + radial profile
-> tested against a scale-matched SDF prior-predictive cloud (SD + OD).
First-pass: single-ring impact prior; densities from the demo. Flagged as such.
"""
import rasterio, numpy as np, json, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from numpy.linalg import svd, inv, norm
np.random.seed(11)

# ---------- SDF prior-predictive (radial gz profiles) ----------
def sdf_below(Z,s): return s-Z
def sdf_slab(Z,a,b): return np.maximum(a-Z,Z-b)
def sdf_vcone(X,Y,Z,ap,bz,rt,rb):
    r=np.sqrt(X**2+Y**2); t=np.clip((Z-ap)/(bz-ap),0,1)
    return np.maximum(np.maximum(r-(rt+t*(rb-rt)),ap-Z),Z-bz)
def sdf_torus(X,Y,Z,R,tu,z0): return np.sqrt((np.sqrt(X**2+Y**2)-R)**2+(Z-z0)**2)-tu
def union(*a): return np.minimum.reduce(a)

xs=np.linspace(-70,70,113); ys=np.linspace(-70,70,113); zs=np.linspace(0.1,8,32)
X,Y,Z=np.meshgrid(xs,ys,zs,indexing="ij")
dV=((xs[1]-xs[0])*1e3)*((ys[1]-ys[0])*1e3)*((zs[1]-zs[0])*1e3)
stations=np.linspace(0,66,34)   # radius grid (km)
Gc=6.674e-11
def fgz_profile(rho):
    ref=rho[0,0,:][None,None,:]; drho=(rho-ref)*1000.0; m=drho!=0
    xf,yf,zf,df=X[m]*1e3,Y[m]*1e3,Z[m]*1e3,drho[m]
    g=np.empty_like(stations)
    for i,st in enumerate(stations):
        ddx=xf-st*1e3; d3=(ddx*ddx+yf*yf+zf*zf)**1.5+1.0
        g[i]=Gc*np.sum(df*dV*zf/d3)*1e5
    return g
def gen_prior(ring_lo,ring_hi,N=60):
    prof=[]
    for _ in range(N):
        cz=np.random.uniform(1.0,2.0); bz=np.random.normal(4.5,0.3)
        ap=np.random.uniform(1.2,2.2); ur=np.random.uniform(10,14)
        rr=np.random.uniform(ring_lo,ring_hi); rt=np.random.uniform(4,6); rd=np.random.uniform(2.5,3.5)
        rho_c,rho_t=np.random.normal(2.25,.08),np.random.normal(2.45,.10)
        rho_b,rho_br=np.random.normal(2.67,.04),np.random.normal(2.30,.05)
        base=union(sdf_below(Z,np.full_like(Z,bz)),sdf_vcone(X,Y,Z,ap,bz,1.0,ur))<0
        brec=(sdf_torus(X,Y,Z,rr,rt,rd)<0)&(~base); cov=sdf_slab(Z,0,cz)<0
        rho=np.full(Z.shape,rho_t); rho[base]=rho_b; rho[brec]=rho_br; rho[cov]=rho_c
        prof.append(fgz_profile(rho))
    return np.array(prof)

# ---------- observed processing ----------
def process(path, clon, clat):
    with rasterio.open(path) as ds:
        a=ds.read(1).astype(float); nd=ds.nodata
        if nd is not None: a[a==nd]=np.nan
        T=ds.transform; H,W=a.shape
    cols,rows=np.meshgrid(np.arange(W),np.arange(H))
    lon=T.c+(cols+0.5)*T.a+(rows+0.5)*T.b
    lat=T.f+(cols+0.5)*T.d+(rows+0.5)*T.e
    kmlat=111.32; kmlon=111.32*np.cos(np.radians(clat))
    xkm=(lon-clon)*kmlon; ykm=(lat-clat)*kmlat; r=np.sqrt(xkm**2+ykm**2)
    obs=a/10.0   # um/s2 -> mGal
    # regional: 2nd-order poly fit to r>35 km, subtract
    reg=(r>35)&np.isfinite(obs)
    A=np.c_[np.ones(reg.sum()),xkm[reg],ykm[reg],xkm[reg]**2,xkm[reg]*ykm[reg],ykm[reg]**2]
    coef,*_=np.linalg.lstsq(A,obs[reg],rcond=None)
    Af=np.c_[np.ones(obs.size),xkm.ravel(),ykm.ravel(),xkm.ravel()**2,(xkm*ykm).ravel(),ykm.ravel()**2]
    trend=(Af@coef).reshape(obs.shape)
    res=obs-trend
    res-=np.nanmedian(res[r>50])   # zero the far field
    # radial profile (azimuthal mean) on the station radius grid
    prof=np.array([np.nanmean(res[(r>=st-1.5)&(r<st+1.5)]) if np.any((r>=st-1.5)&(r<st+1.5)) else np.nan for st in stations])
    # fill any nan by interp
    good=np.isfinite(prof); prof=np.interp(stations,stations[good],prof[good])
    return dict(res=res,xkm=xkm,ykm=ykm,r=r,prof=prof)

# ---------- SD / OD ----------
def sd_od(prior,obs,var_keep=0.9):
    mu=prior.mean(0); Pc=prior-mu
    U,s,Vt=svd(Pc,full_matrices=False)
    cum=np.cumsum(s**2)/np.sum(s**2); k=int(np.argmax(cum>=var_keep)+1); k=max(k,2)
    V=Vt[:k].T; Tt=Pc@V
    cov=np.cov(Tt.T)+1e-6*np.eye(k); ci=inv(cov)
    SDp=np.sqrt(np.einsum('ij,jk,ik->i',Tt,ci,Tt))
    ODp=norm(Pc-Tt@V.T,axis=1)
    oc=obs-mu; to=oc@V; SDo=float(np.sqrt(to@ci@to)); ODo=float(norm(oc-to@V.T))
    p_sd=(np.sum(SDp>=SDo)+1)/(len(prior)+1); p_od=(np.sum(ODp>=ODo)+1)/(len(prior)+1)
    return dict(SDo=SDo,ODo=ODo,p_sd=float(p_sd),p_od=float(p_od),SDp=SDp,ODp=ODp,k=k)

CASES=dict(
  tookoonooka=dict(clon=142.80,clat=-27.10,ring=(25,33),title="Tookoonooka",fav="impact ~55–66 km"),
  woodleigh=dict(clon=114.66,clat=-26.05,ring=(28,45),title="Woodleigh",fav="impact (diameter disputed)"),
)
RES={}
for key,C in CASES.items():
    obs=process(f"/mnt/user-data/uploads/sketch2prior_falsification/{key}_cba.tif",C["clon"],C["clat"])
    prior=gen_prior(*C["ring"])
    v=sd_od(prior,obs["prof"])
    RES[key]=dict(C=C,obs=obs,prior=prior,v=v)
    print("%-12s SD p=%.3f OD p=%.3f  SDo=%.2f ODo=%.2f k=%d  obs range %.1f..%.1f mGal"%(
        key,v["p_sd"],v["p_od"],v["SDo"],v["ODo"],v["k"],np.nanmin(obs["prof"]),np.nanmax(obs["prof"])))

# ---------- figures ----------
for key in RES:
    C=RES[key]["C"]; obs=RES[key]["obs"]; prior=RES[key]["prior"]; v=RES[key]["v"]
    fig,ax=plt.subplots(1,3,figsize=(14.5,3.9))
    # residual map
    ext=[obs["xkm"].min(),obs["xkm"].max(),obs["ykm"].min(),obs["ykm"].max()]
    im=ax[0].imshow(obs["res"],extent=ext,origin="lower",cmap="RdBu_r",
                    vmin=-np.nanpercentile(np.abs(obs["res"]),98),vmax=np.nanpercentile(np.abs(obs["res"]),98))
    for rr in C["ring"]: ax[0].add_patch(plt.Circle((0,0),rr,fill=False,ec="k",lw=0.7,ls="--"))
    ax[0].plot(0,0,"k+"); ax[0].set_title(f"{C['title']} — observed residual CBA (mGal)",fontsize=10)
    ax[0].set_xlabel("E km"); ax[0].set_ylabel("N km"); plt.colorbar(im,ax=ax[0],pad=0.01)
    # profile vs prior cloud
    for p in prior: ax[1].plot(stations,p,color="#5b9dff",alpha=0.12,lw=1)
    mu=prior.mean(0); sd=prior.std(0)
    ax[1].fill_between(stations,mu-sd,mu+sd,color="#5b9dff",alpha=0.2,label="prior ±1σ")
    ax[1].plot(stations,obs["prof"],color="#d1362f",lw=2.6,label="observed")
    ax[1].axhline(0,color="#bbb",lw=.7,ls="--"); ax[1].set_xlabel("radius km"); ax[1].set_ylabel("residual gz (mGal)")
    ax[1].set_title("observed vs prior-predictive",fontsize=10); ax[1].legend(fontsize=8)
    # SD-OD scatter
    ax[2].scatter(v["SDp"],v["ODp"],s=16,color="#5b9dff",alpha=.6,label="prior")
    ax[2].scatter([v["SDo"]],[v["ODo"]],s=120,marker="*",color="#d1362f",edgecolor="k",zorder=5,label="observed")
    ax[2].set_xlabel("score distance SD"); ax[2].set_ylabel("orthogonal distance OD")
    ax[2].set_title(f"SD p={v['p_sd']:.3f} · OD p={v['p_od']:.3f}",fontsize=10); ax[2].legend(fontsize=8)
    fig.suptitle(f"{C['title']}  —  first-pass falsification (single-ring impact prior)",fontweight="bold")
    fig.tight_layout(rect=[0,0,1,0.93]); fig.savefig(f"/tmp/pipe/fals_{key}.png",dpi=140,bbox_inches="tight"); plt.close(fig)

json.dump({k:{"p_sd":RES[k]["v"]["p_sd"],"p_od":RES[k]["v"]["p_od"],
              "SDo":RES[k]["v"]["SDo"],"ODo":RES[k]["v"]["ODo"],
              "obs_min":float(np.nanmin(RES[k]["obs"]["prof"])),"obs_max":float(np.nanmax(RES[k]["obs"]["prof"]))}
           for k in RES}, open("/tmp/pipe/falsify_summary.json","w"),indent=2)
print("done")
