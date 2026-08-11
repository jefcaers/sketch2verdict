# -*- coding: utf-8 -*-
"""Woodleigh v1 vs v2 retest.
v2 revision (independent of Tookoonooka's): GSWA Report 79 MEASURED densities
(target sediments ~2.38, breccia collar contrast ~-0.08) + the shock-reduced
granite core (2.52 vs 2.67) inside the central uplift. Crystalline target ->
central high is MUTED, not flipped."""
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
X,Y,Z=np.meshgrid(xs,ys,zs,indexing="ij")
dV=((xs[1]-xs[0])*1e3)*((ys[1]-ys[0])*1e3)*((zs[1]-zs[0])*1e3)
stations=np.linspace(0,66,34); Gc=6.674e-11
def fgz(rho):
    ref=rho[0,0,:][None,None,:]; drho=(rho-ref)*1000.0; m=drho!=0
    xf,yf,zf,df=X[m]*1e3,Y[m]*1e3,Z[m]*1e3,drho[m]
    g=np.empty_like(stations)
    for i,st in enumerate(stations):
        ddx=xf-st*1e3; d3=(ddx*ddx+yf*yf+zf*zf)**1.5+1.0
        g[i]=Gc*np.sum(df*dV*zf/d3)*1e5
    return g
R2=np.sqrt(X**2+Y**2)
def gen(version,N=60):
    prof=[]
    for _ in range(N):
        cz=np.random.uniform(1.0,2.0); bz=np.random.normal(4.5,0.3)
        ap=np.random.uniform(1.2,2.2); ur=np.random.uniform(10,14)
        rr=np.random.uniform(28,45); rt=np.random.uniform(4,6); rd=np.random.uniform(2.5,3.5)
        flat=sdf_below(Z,np.full_like(Z,bz))<0
        cone=sdf_vcone(X,Y,Z,ap,bz,1.0,ur)<0
        brec=(sdf_torus(X,Y,Z,rr,rt,rd)<0)&(~flat)&(~cone)
        cov=sdf_slab(Z,0,cz)<0
        if version==1:   # demo densities (v1, as falsified)
            rho_t=np.random.normal(2.45,.10); rho_b=np.random.normal(2.67,.04)
            rho=np.full(Z.shape,rho_t); rho[flat]=rho_b; rho[cone]=rho_b
            rho[brec]=np.random.normal(2.30,.05); rho[cov]=np.random.normal(2.25,.08)
        else:            # v2: Report 79 measured densities + shock-reduced core
            rho_t=np.random.normal(2.38,.05)          # Woodleigh Fm/Kopke/Tumblagooda 2.35-2.40
            rho_b=np.random.normal(2.67,.03)
            rho_sc=np.random.normal(2.52,.04)         # shock-reduced granite core
            core_r=np.random.uniform(4,9)
            rho=np.full(Z.shape,rho_t); rho[flat]=rho_b; rho[cone]=rho_b
            rho[cone&(R2<core_r)]=rho_sc
            rho[brec]=np.random.normal(2.31,.04)      # collar contrast ~ -0.07
            rho[cov]=np.random.normal(2.10,.05)       # Report 79 cover 2.10
        prof.append(fgz(rho))
    return np.array(prof)

with rasterio.open("/mnt/user-data/uploads/sketch2prior_falsification/woodleigh_cba.tif") as ds:
    a=ds.read(1).astype(float); a[a==ds.nodata]=np.nan; T=ds.transform; H,W=a.shape
cols,rows=np.meshgrid(np.arange(W),np.arange(H))
lon=T.c+(cols+0.5)*T.a; lat=T.f+(rows+0.5)*T.e
clon,clat=114.66,-26.05
xkm=(lon-clon)*111.32*np.cos(np.radians(clat)); ykm=(lat-clat)*111.32
r=np.sqrt(xkm**2+ykm**2); obs=a/10.0
reg=(r>35)&np.isfinite(obs)
A=np.c_[np.ones(reg.sum()),xkm[reg],ykm[reg],xkm[reg]**2,xkm[reg]*ykm[reg],ykm[reg]**2]
coef,*_=np.linalg.lstsq(A,obs[reg],rcond=None)
Af=np.c_[np.ones(obs.size),xkm.ravel(),ykm.ravel(),xkm.ravel()**2,(xkm*ykm).ravel(),ykm.ravel()**2]
res=obs-(Af@coef).reshape(obs.shape); res-=np.nanmedian(res[r>50])
prof=np.array([np.nanmean(res[(r>=s-1.5)&(r<s+1.5)]) for s in stations])
good=np.isfinite(prof); prof=np.interp(stations,stations[good],prof[good])

def sd_od(prior,o,var_keep=0.9):
    mu=prior.mean(0); Pc=prior-mu
    U,s,Vt=svd(Pc,full_matrices=False)
    cum=np.cumsum(s**2)/np.sum(s**2); k=max(int(np.argmax(cum>=var_keep)+1),2)
    V=Vt[:k].T; Tt=Pc@V; ci=inv(np.cov(Tt.T)+1e-6*np.eye(k))
    SDp=np.sqrt(np.einsum('ij,jk,ik->i',Tt,ci,Tt)); ODp=norm(Pc-Tt@V.T,axis=1)
    oc=o-mu; to=oc@V
    return dict(SDo=float(np.sqrt(to@ci@to)),ODo=float(norm(oc-to@V.T)),
                p_sd=float((np.sum(SDp>=np.sqrt(to@ci@to))+1)/(len(prior)+1)),
                p_od=float((np.sum(ODp>=norm(oc-to@V.T))+1)/(len(prior)+1)),SDp=SDp,ODp=ODp)

p1=gen(1); p2=gen(2); v1=sd_od(p1,prof); v2=sd_od(p2,prof)
print("Woodleigh v1: SD p=%.3f OD p=%.3f ODo=%.1f"%(v1["p_sd"],v1["p_od"],v1["ODo"]))
print("Woodleigh v2: SD p=%.3f OD p=%.3f ODo=%.1f"%(v2["p_sd"],v2["p_od"],v2["ODo"]))

fig,ax=plt.subplots(2,2,figsize=(12.5,7.2))
for A_,pr,tt,col in [(ax[0,0],p1,"v1 prior — demo densities (FALSIFIED)","#5b9dff"),
                     (ax[0,1],p2,"v2 prior — Report-79 densities + shock-reduced core","#46c980")]:
    for p in pr: A_.plot(stations,p,color=col,alpha=0.10,lw=1)
    mu=pr.mean(0); sd=pr.std(0)
    A_.fill_between(stations,mu-sd,mu+sd,color=col,alpha=0.22)
    A_.plot(stations,prof,color="#d1362f",lw=2.6,label="observed")
    A_.axhline(0,color="#bbb",lw=.7,ls="--"); A_.set_xlabel("radius km"); A_.set_ylabel("residual gz (mGal)")
    A_.set_title(tt,fontsize=10.5); A_.legend(fontsize=8); A_.set_ylim(-42,32)
for A_,vv,tt,col in [(ax[1,0],v1,"v1  SD p=%.3f · OD p=%.3f"%(v1["p_sd"],v1["p_od"]),"#5b9dff"),
                     (ax[1,1],v2,"v2  SD p=%.3f · OD p=%.3f"%(v2["p_sd"],v2["p_od"]),"#46c980")]:
    A_.scatter(vv["SDp"],vv["ODp"],s=16,color=col,alpha=.6)
    A_.scatter([vv["SDo"]],[vv["ODo"]],s=140,marker="*",color="#d1362f",edgecolor="k",zorder=5)
    A_.set_xlabel("score distance"); A_.set_ylabel("orthogonal distance"); A_.set_title(tt,fontsize=10.5)
fig.suptitle("Woodleigh — retest: measured densities + shock-reduced core (crystalline-target revision)",fontweight="bold")
fig.tight_layout(rect=[0,0,1,0.94])
fig.savefig("/tmp/pipe/retest_woodleigh_v1v2.png",dpi=140,bbox_inches="tight")
json.dump(dict(v1=dict(p_sd=v1["p_sd"],p_od=v1["p_od"],ODo=v1["ODo"]),
               v2=dict(p_sd=v2["p_sd"],p_od=v2["p_od"],ODo=v2["ODo"])),
          open("/tmp/pipe/retest_woodleigh_summary.json","w"),indent=2)
print("done")
