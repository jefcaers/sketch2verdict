# -*- coding: utf-8 -*-
"""Fig-9 foil: deterministic smooth gravity inversion (Tikhonov + depth weighting,
Li–Oldenburg style) on the SAME data. Two demonstrations:
  (1) it fits both observed craters essentially perfectly -> one blurred model each, no verdict;
  (2) concept-blindness: synthetic data from reading A (dense centre) and reading B (breccia
      centre) are BOTH fit to the noise level by the same smooth inversion -> it cannot reject
      either concept. The falsification test can (A: OD p=0.016; B: p=0.098).
Axisymmetric ring-cell mesh; plain numpy."""
import rasterio, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
np.random.seed(3)
Gc=6.674e-11
stations=np.linspace(0,66,34)

# ---------- axisymmetric ring-cell kernel ----------
r_edges=np.linspace(0,66,23); z_edges=np.linspace(0.2,6.2,11)
rc=0.5*(r_edges[:-1]+r_edges[1:]); zc=0.5*(z_edges[:-1]+z_edges[1:])
NR,NZ=len(rc),len(zc); NC=NR*NZ
az=np.linspace(0,2*np.pi,73)[:-1]
G=np.zeros((len(stations),NC))
for j in range(NC):
    ir,iz=j%NR,j//NR
    V=np.pi*(r_edges[ir+1]**2-r_edges[ir]**2)*(z_edges[iz+1]-z_edges[iz])*1e9  # m^3
    xs_=rc[ir]*np.cos(az)*1e3; ys_=rc[ir]*np.sin(az)*1e3; zz=zc[iz]*1e3
    mpt=V*1000.0/len(az)   # kg per point per 1 g/cc
    for i,st in enumerate(stations):
        d3=((xs_-st*1e3)**2+ys_**2+zz**2)**1.5+1.0
        G[i,j]=Gc*np.sum(mpt*zz/d3)*1e5
Wz=np.diag((zc.repeat(1)[np.newaxis,:].repeat(NR,0).T.ravel()+1.0)**1.5)  # depth weight per cell
wz=((np.tile(zc,(NR,1)).T.ravel())+1.0)**1.5

def invert(d, target_rms=0.5):
    # solve min ||Gm-d||^2 + a||wz m||^2 ; bisect a to hit target RMS
    GtG=G.T@G; Gtd=G.T@d; W2=np.diag(wz**2)
    lo,hi=1e-8,1e4
    for _ in range(60):
        a=np.sqrt(lo*hi)
        m=np.linalg.solve(GtG+a*W2,Gtd)
        rms=np.sqrt(np.mean((G@m-d)**2))
        if rms>target_rms: hi=a
        else: lo=a
    return m,G@m,rms

# ---------- observed profiles (same processing as falsify.py) ----------
def profile(path,clon,clat,reg_r=35):
    with rasterio.open(path) as ds:
        a=ds.read(1).astype(float); a[a==ds.nodata]=np.nan; T=ds.transform; H,W=a.shape
    cols,rows=np.meshgrid(np.arange(W),np.arange(H))
    lon=T.c+(cols+0.5)*T.a; lat=T.f+(rows+0.5)*T.e
    xkm=(lon-clon)*111.32*np.cos(np.radians(clat)); ykm=(lat-clat)*111.32
    r=np.sqrt(xkm**2+ykm**2); obs=a/10.0
    reg=(r>reg_r)&np.isfinite(obs)
    A=np.c_[np.ones(reg.sum()),xkm[reg],ykm[reg],xkm[reg]**2,xkm[reg]*ykm[reg],ykm[reg]**2]
    coef,*_=np.linalg.lstsq(A,obs[reg],rcond=None)
    Af=np.c_[np.ones(obs.size),xkm.ravel(),ykm.ravel(),xkm.ravel()**2,(xkm*ykm).ravel(),ykm.ravel()**2]
    res=obs-(Af@coef).reshape(obs.shape); res-=np.nanmedian(res[r>50])
    p=np.array([np.nanmean(res[(r>=s-1.5)&(r<s+1.5)]) for s in stations])
    good=np.isfinite(p); return np.interp(stations,stations[good],p[good])
UP="/mnt/user-data/uploads/sketch2prior_falsification"
d_tk=profile(f"{UP}/tookoonooka_cba.tif",142.80,-27.10)
d_wd=profile(f"{UP}/woodleigh_cba.tif",114.66,-26.05)

# ---------- synthetic concept data (A dense centre vs B breccia centre) ----------
def sdf_below(Z,s): return s-Z
def sdf_slab(Z,a,b): return np.maximum(a-Z,Z-b)
def sdf_vcone(X,Y,Z,ap,bz,rt,rb):
    r=np.sqrt(X**2+Y**2); t=np.clip((Z-ap)/(bz-ap),0,1)
    return np.maximum(np.maximum(r-(rt+t*(rb-rt)),ap-Z),Z-bz)
def sdf_torus(X,Y,Z,R,tu,z0): return np.sqrt((np.sqrt(X**2+Y**2)-R)**2+(Z-z0)**2)-tu
xs=np.linspace(-70,70,113); ys=np.linspace(-70,70,113); zs=np.linspace(0.1,8,32)
X,Y,Z=np.meshgrid(xs,ys,zs,indexing="ij")
dV=((xs[1]-xs[0])*1e3)**2*((zs[1]-zs[0])*1e3)
def fgz(rho):
    ref=rho[0,0,:][None,None,:]; drho=(rho-ref)*1000.0; m=drho!=0
    xf,yf,zf,df=X[m]*1e3,Y[m]*1e3,Z[m]*1e3,drho[m]
    g=np.empty_like(stations)
    for i,st in enumerate(stations):
        ddx=xf-st*1e3; g[i]=Gc*np.sum(df*dV*zf/((ddx*ddx+yf*yf+zf*zf)**1.5+1.0))*1e5
    return g
def concept(central):  # mean-parameter model
    flat=sdf_below(Z,np.full_like(Z,4.5))<0; cone=sdf_vcone(X,Y,Z,1.7,4.5,1.0,12)<0
    brec=(sdf_torus(X,Y,Z,29,5,3)<0)&(~flat)&(~cone); cov=sdf_slab(Z,0,1.4)<0
    rho=np.full(Z.shape,2.45); rho[flat]=2.67
    rho[cone]=2.67 if central=="A" else 2.32
    rho[brec]=2.30; rho[cov]=2.25
    return fgz(rho)
dA=concept("A")+np.random.normal(0,0.5,len(stations))
dB=concept("B")+np.random.normal(0,0.5,len(stations))

# ---------- invert all four ----------
out={}
for k,d in [("Tookoonooka (observed)",d_tk),("Woodleigh (observed)",d_wd),
            ("synthetic: concept A (dense centre)",dA),("synthetic: concept B (breccia centre)",dB)]:
    m,pred,rms=invert(d); out[k]=(m,pred,rms)
    print("%-38s smooth-inversion RMS = %.2f mGal"%(k,rms))

fig,axs=plt.subplots(4,2,figsize=(12,12.5),gridspec_kw=dict(width_ratios=[1.35,1]))
for row,(k,(m,pred,rms)) in enumerate(out.items()):
    sec=m.reshape(NZ,NR)
    vm=np.percentile(np.abs(sec),99)
    im=axs[row,0].imshow(sec,extent=[0,66,z_edges[-1],z_edges[0]],aspect="auto",cmap="RdBu_r",vmin=-vm,vmax=vm)
    axs[row,0].set_title(f"{k} — recovered Δρ (smooth inversion)",fontsize=9.5)
    axs[row,0].set_xlabel("radius km"); axs[row,0].set_ylabel("depth km")
    plt.colorbar(im,ax=axs[row,0],pad=0.01,label="Δρ g/cc")
    axs[row,1].plot(stations,list(out.values())[row][1],color="#111",lw=1.8,label=f"predicted (RMS {rms:.2f})")
    dvals=[d_tk,d_wd,dA,dB][row]
    axs[row,1].plot(stations,dvals,"o",ms=3.5,color="#d1362f",label="data")
    axs[row,1].axhline(0,color="#bbb",lw=.6,ls="--"); axs[row,1].legend(fontsize=7.5)
    axs[row,1].set_xlabel("radius km"); axs[row,1].set_ylabel("gz mGal"); axs[row,1].set_title("data fit",fontsize=9.5)
fig.suptitle("The deterministic foil — smooth regularized inversion fits EVERYTHING (obs + both rival concepts)\n→ one blurred model per dataset, near-perfect fits, no concept ever rejected",fontweight="bold",fontsize=11)
fig.tight_layout(rect=[0,0,1,0.95])
fig.savefig("/tmp/pipe/foil_inversion.png",dpi=130,bbox_inches="tight")
print("wrote foil_inversion.png")
