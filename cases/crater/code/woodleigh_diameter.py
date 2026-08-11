# -*- coding: utf-8 -*-
"""Woodleigh diameter adjudication: 40 / 70 / 120 km ring families (measured Report-79
densities + shock-reduced core in all three), SD+OD per family, under TWO regional
treatments (quad r>35 biases against 120; planar r>60 is the fair one)."""
import rasterio, numpy as np, json, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from numpy.linalg import svd, inv, norm
np.random.seed(11)
def sdf_below(Z,s): return s-Z
def sdf_slab(Z,a,b): return np.maximum(a-Z,Z-b)
def sdf_vcone(X,Y,Z,ap,bz,rt,rb):
    r=np.sqrt(X**2+Y**2); t=np.clip((Z-ap)/(bz-ap),0,1)
    return np.maximum(np.maximum(r-(rt+t*(rb-rt)),ap-Z),Z-bz)
def sdf_torus(X,Y,Z,R,tu,z0): return np.sqrt((np.sqrt(X**2+Y**2)-R)**2+(Z-z0)**2)-tu
xs=np.linspace(-70,70,113); ys=np.linspace(-70,70,113); zs=np.linspace(0.1,8,32)
X,Y,Z=np.meshgrid(xs,ys,zs,indexing="ij"); R2=np.sqrt(X**2+Y**2)
dV=((xs[1]-xs[0])*1e3)**2*((zs[1]-zs[0])*1e3)
stations=np.linspace(0,66,34); Gc=6.674e-11
def fgz(rho):
    ref=rho[0,0,:][None,None,:]; drho=(rho-ref)*1000.0; m=drho!=0
    xf,yf,zf,df=X[m]*1e3,Y[m]*1e3,Z[m]*1e3,drho[m]
    g=np.empty_like(stations)
    for i,st in enumerate(stations):
        ddx=xf-st*1e3; g[i]=Gc*np.sum(df*dV*zf/((ddx*ddx+yf*yf+zf*zf)**1.5+1.0))*1e5
    return g
FAM=dict(D40=(18,22), D70=(30,35), D120=(50,60))
def gen(fam,N=60):
    lo,hi=FAM[fam]; prof=[]
    for _ in range(N):
        cz=np.random.uniform(1.0,2.0); bz=np.random.normal(4.5,0.3)
        ap=np.random.uniform(1.2,2.2); ur=np.random.uniform(10,14)
        rr=np.random.uniform(lo,hi); rt=np.random.uniform(4,6); rd=np.random.uniform(2.5,3.5)
        flat=sdf_below(Z,np.full_like(Z,bz))<0; cone=sdf_vcone(X,Y,Z,ap,bz,1.0,ur)<0
        brec=(sdf_torus(X,Y,Z,rr,rt,rd)<0)&(~flat)&(~cone); cov=sdf_slab(Z,0,cz)<0
        rho=np.full(Z.shape,np.random.normal(2.38,.05)); rho[flat]=np.random.normal(2.67,.03)
        rho[cone]=np.random.normal(2.67,.03)
        rho[cone&(R2<np.random.uniform(4,9))]=np.random.normal(2.52,.04)
        rho[brec]=np.random.normal(2.31,.04); rho[cov]=np.random.normal(2.10,.05)
        prof.append(fgz(rho))
    return np.array(prof)
def profile(reg_mode):
    with rasterio.open("/mnt/user-data/uploads/sketch2prior_falsification/woodleigh_cba.tif") as ds:
        a=ds.read(1).astype(float); a[a==ds.nodata]=np.nan; T=ds.transform; H,W=a.shape
    cols,rows=np.meshgrid(np.arange(W),np.arange(H))
    lon=T.c+(cols+0.5)*T.a; lat=T.f+(rows+0.5)*T.e
    xkm=(lon-114.66)*111.32*np.cos(np.radians(-26.05)); ykm=(lat+26.05)*111.32
    r=np.sqrt(xkm**2+ykm**2); obs=a/10.0
    if reg_mode=="quad35":
        reg=(r>35)&np.isfinite(obs)
        A=np.c_[np.ones(reg.sum()),xkm[reg],ykm[reg],xkm[reg]**2,xkm[reg]*ykm[reg],ykm[reg]**2]
        Af=np.c_[np.ones(obs.size),xkm.ravel(),ykm.ravel(),xkm.ravel()**2,(xkm*ykm).ravel(),ykm.ravel()**2]
    else:  # planar60 — fair to large diameters
        reg=(r>60)&np.isfinite(obs)
        A=np.c_[np.ones(reg.sum()),xkm[reg],ykm[reg]]
        Af=np.c_[np.ones(obs.size),xkm.ravel(),ykm.ravel()]
    coef,*_=np.linalg.lstsq(A,obs[reg],rcond=None)
    res=obs-(Af@coef).reshape(obs.shape); res-=np.nanmedian(res[r>60])
    p=np.array([np.nanmean(res[(r>=s-1.5)&(r<s+1.5)]) for s in stations])
    good=np.isfinite(p); return np.interp(stations,stations[good],p[good])
def sd_od(prior,o,var_keep=0.9):
    mu=prior.mean(0); Pc=prior-mu
    U,s,Vt=svd(Pc,full_matrices=False)
    cum=np.cumsum(s**2)/np.sum(s**2); k=max(int(np.argmax(cum>=var_keep)+1),2)
    V=Vt[:k].T; Tt=Pc@V; ci=inv(np.cov(Tt.T)+1e-6*np.eye(k))
    SDp=np.sqrt(np.einsum('ij,jk,ik->i',Tt,ci,Tt)); ODp=norm(Pc-Tt@V.T,axis=1)
    oc=o-mu; to=oc@V
    return dict(p_sd=float((np.sum(SDp>=np.sqrt(to@ci@to))+1)/(len(prior)+1)),
                p_od=float((np.sum(ODp>=norm(oc-to@V.T))+1)/(len(prior)+1)),
                SDo=float(np.sqrt(to@ci@to)),ODo=float(norm(oc-to@V.T)),SDp=SDp,ODp=ODp)
priors={f:gen(f) for f in FAM}
results={}
for regm in ["quad35","planar60"]:
    o=profile(regm); results[regm]={"obs":o}
    for f in FAM:
        v=sd_od(priors[f],o); results[regm][f]=v
        print("%-9s %-5s SD p=%.3f  OD p=%.3f"%(regm,f,v["p_sd"],v["p_od"]))
# figure: fair regional (planar60) clouds + verdict table both regionals
fig,axs=plt.subplots(2,3,figsize=(13.5,7),gridspec_kw=dict(height_ratios=[1.25,1]))
cols={"D40":"#5b9dff","D70":"#46c980","D120":"#f0a742"}
lbl={"D40":"~40 km (conservative)","D70":"~60–70 km (Reimold)","D120":"~120 km (Mory)"}
o=results["planar60"]["obs"]
for j,f in enumerate(FAM):
    A_=axs[0,j]
    for p in priors[f]: A_.plot(stations,p,color=cols[f],alpha=0.10,lw=1)
    mu=priors[f].mean(0); sd=priors[f].std(0)
    A_.fill_between(stations,mu-sd,mu+sd,color=cols[f],alpha=0.22)
    A_.plot(stations,o,color="#d1362f",lw=2.4,label="observed (planar r>60 regional)")
    A_.axhline(0,color="#bbb",lw=.6,ls="--"); A_.set_ylim(-30,25)
    v=results["planar60"][f]
    A_.set_title(f"{lbl[f]}\nSD p={v['p_sd']:.3f} · OD p={v['p_od']:.3f}",fontsize=10)
    A_.set_xlabel("radius km");
    if j==0: A_.set_ylabel("residual gz (mGal)"); A_.legend(fontsize=7.5)
for j,f in enumerate(FAM):
    A_=axs[1,j]; v=results["planar60"][f]
    A_.scatter(v["SDp"],v["ODp"],s=15,color=cols[f],alpha=.6)
    A_.scatter([v["SDo"]],[v["ODo"]],s=130,marker="*",color="#d1362f",edgecolor="k",zorder=5)
    v2=results["quad35"][f]
    A_.set_title("planar60: OD p=%.3f  |  quad35: OD p=%.3f"%(v["p_od"],v2["p_od"]),fontsize=9)
    A_.set_xlabel("score distance");
    if j==0: A_.set_ylabel("orthogonal distance")
fig.suptitle("Woodleigh diameter adjudication — 40 / 70 / 120 km ring families vs observed GA gravity\n(measured Report-79 densities + shock-reduced core in ALL families; verdicts under both regional treatments)",fontweight="bold",fontsize=11)
fig.tight_layout(rect=[0,0,1,0.92])
fig.savefig("/tmp/pipe/woodleigh_diameter.png",dpi=135,bbox_inches="tight")
json.dump({rm:{f:{k:results[rm][f][k] for k in ("p_sd","p_od","SDo","ODo")} for f in FAM} for rm in results},
          open("/tmp/pipe/woodleigh_diameter_summary.json","w"),indent=2)
print("done")
