# -*- coding: utf-8 -*-
"""
Sketch -> object prior ensemble -> prior-predictive gravity.
Reads the metric-prior RANGES from impact_scene_grammar.json, samples N realizations,
builds each as an SDF density model, forwards gz, and writes ensemble figures + a summary.
"""
import json, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
np.random.seed(7)

# ---- SDF primitives ----
def sdf_below(Z, surf): return surf - Z
def sdf_slab(Z, z0, z1): return np.maximum(z0 - Z, Z - z1)
def sdf_vcone(X, Y, Z, apex, base_z, r_top, r_base):
    r = np.sqrt(X**2 + Y**2); t = np.clip((Z-apex)/(base_z-apex), 0, 1)
    return np.maximum(np.maximum(r-(r_top+t*(r_base-r_top)), apex-Z), Z-base_z)
def sdf_torus(X, Y, Z, R, tube, z0):
    return np.sqrt((np.sqrt(X**2+Y**2)-R)**2 + (Z-z0)**2) - tube
def union(*a): return np.minimum.reduce(a)

# ---- read ranges from the scene grammar (the parse of the sketch) ----
G = json.load(open("/tmp/pipe/impact_scene_grammar.json"))
def rng(obj, key):
    p = next(o for o in G["objects"] if o["id"]==obj)
    d = p["parameters"][key] if key in p.get("parameters",{}) else p["properties"][key]
    return d
def draw(d):
    if d["dist"]=="U": return np.random.uniform(d["min"], d["max"])
    if d["dist"]=="N": return np.random.normal(d["mean"], d["sd"])
    return d.get("mean")

# ---- fixed grid ----
xs = np.linspace(-70,70,113); ys = np.linspace(-70,70,113); zs = np.linspace(0.1,8,32)
X,Y,Z = np.meshgrid(xs,ys,zs, indexing="ij")
dV = ((xs[1]-xs[0])*1e3)*((ys[1]-ys[0])*1e3)*((zs[1]-zs[0])*1e3)
jy = int(np.argmin(np.abs(ys))); stations = np.linspace(-70,70,61)
Gc = 6.674e-11
CATN = 4  # 0 cover,1 target,2 basement,3 breccia

def build(P):
    basement = union(sdf_below(Z, np.full_like(Z,P["bz"])),
                     sdf_vcone(X,Y,Z, P["apex"], P["bz"], 1.0, P["ur"])) < 0
    breccia  = (sdf_torus(X,Y,Z, P["rr"], P["rt"], P["rd"]) < 0) & (~basement)
    cover    = sdf_slab(Z, 0.0, P["cz"]) < 0
    rho = np.full(Z.shape, P["rho_t"]); cat = np.full(Z.shape, 1, np.int8)
    rho[basement]=P["rho_b"]; cat[basement]=2
    rho[breccia]=P["rho_br"]; cat[breccia]=3
    rho[cover]=P["rho_c"];    cat[cover]=0
    return rho, cat

def fgz(rho):
    ref = rho[0,0,:][None,None,:]
    drho = (rho-ref)*1000.0; m = drho!=0
    xf,yf,zf,df = X[m]*1e3, Y[m]*1e3, Z[m]*1e3, drho[m]
    g=np.empty_like(stations)
    for i,st in enumerate(stations):
        ddx=xf-st*1e3
        d3=(ddx*ddx+yf*yf+zf*zf)**1.5+1.0
        g[i]=Gc*np.sum(df*dV*zf/d3)*1e5
    return g

N=48
gzs=[]; cat_slices=[]; rows=[]; sections=[]
for n in range(N):
    P=dict(cz=draw(rng("cover","z_bottom_km")), bz=draw(rng("basement","top_km")),
           apex=draw(rng("central_uplift","apex_depth_km")), ur=draw(rng("central_uplift","radius_km")),
           rr=draw(rng("breccia_ring","radius_km")), rt=draw(rng("breccia_ring","tube_km")),
           rd=draw(rng("breccia_ring","depth_km")),
           rho_c=draw(rng("cover","density_gcc")), rho_t=draw(rng("target","density_gcc")),
           rho_b=draw(rng("basement","density_gcc")), rho_br=draw(rng("breccia_ring","density_gcc")))
    # topology check
    valid = (P["apex"] < P["bz"]) and (P["rr"] > P["ur"]) and (P["rho_br"] < P["rho_t"])
    rho,cat = build(P)
    g = fgz(rho); gzs.append(g); cat_slices.append(cat[:,jy,:])
    if n<6: sections.append(rho[:,jy,:])
    ch = g[np.argmin(np.abs(stations))]; al = g.min(); alr = abs(stations[np.argmin(g)])
    rows.append(dict(valid=valid, diam=2*P["rr"], apex=P["apex"], ur=P["ur"],
                     central_high=ch, annular_low=al, ring_r_grav=alr))
gzs=np.array(gzs); cat_slices=np.array(cat_slices)
R=rows

# ---- probability + entropy on y=0 slice ----
counts=np.zeros((len(xs),len(zs),CATN))
for c in cat_slices:
    for k in range(CATN): counts[:,:,k]+= (c==k)
prob=counts/N
p_base=prob[:,:,2]; p_brec=prob[:,:,3]
with np.errstate(divide='ignore',invalid='ignore'):
    ent=-np.nansum(np.where(prob>0, prob*np.log(prob),0),axis=2)/np.log(CATN)

ext=[-70,70,8,0]
def sec_ax(ax,img,title,cmap,vmin=None,vmax=None,cb=True,lbl=""):
    im=ax.imshow(img.T,extent=ext,aspect="auto",cmap=cmap,vmin=vmin,vmax=vmax)
    ax.set_title(title,fontsize=10); ax.set_xlabel("radius km"); ax.set_ylabel("depth km")
    if cb:
        c=plt.colorbar(im,ax=ax,pad=0.01);
        if lbl:c.set_label(lbl,fontsize=8)

# Fig 1: montage
fig,axs=plt.subplots(2,3,figsize=(11,5.2));
for i,ax in enumerate(axs.ravel()):
    im=ax.imshow(sections[i].T,extent=ext,aspect="auto",cmap="viridis",vmin=2.2,vmax=2.7)
    ax.set_title(f"realization {i+1}",fontsize=9); ax.set_xticks([-50,0,50])
    if i%3==0: ax.set_ylabel("depth km")
    if i>=3: ax.set_xlabel("radius km")
fig.suptitle("Ensemble density sections (SDF object prior)  —  same idea, varied parameters",fontweight="bold")
fig.colorbar(im,ax=axs,shrink=0.7,label="density g/cc",pad=0.01)
fig.savefig("/tmp/pipe/ens_montage.png",dpi=140,bbox_inches="tight"); plt.close(fig)

# Fig 2: prob + entropy
fig,axs=plt.subplots(1,3,figsize=(13,3.4))
sec_ax(axs[0],p_base,"P(basement)","magma",0,1,lbl="prob")
sec_ax(axs[1],p_brec,"P(breccia ring)","magma",0,1,lbl="prob")
sec_ax(axs[2],ent,"normalized entropy (disagreement)","cividis",0,1,lbl="entropy")
fig.suptitle("Probability & entropy on the sketch section  —  where one section leaves the model unconstrained",fontweight="bold",fontsize=11)
fig.tight_layout(rect=[0,0,1,0.94]); fig.savefig("/tmp/pipe/ens_prob.png",dpi=140,bbox_inches="tight"); plt.close(fig)

# Fig 3: prior-predictive gravity fan
fig,ax=plt.subplots(figsize=(11,3.8))
for g in gzs: ax.plot(stations,g,color="#d1362f",alpha=0.15,lw=1)
mu=gzs.mean(0); sd=gzs.std(0)
ax.plot(stations,mu,color="#7a1810",lw=2.4,label="mean")
ax.fill_between(stations,mu-sd,mu+sd,color="#d1362f",alpha=0.18,label="±1σ")
ax.axhline(0,color="#bbb",lw=.8,ls="--"); ax.set_xlim(-70,70)
ax.set_xlabel("radius km"); ax.set_ylabel("gz anomaly (mGal)")
ax.set_title("Prior-predictive gravity  —  the sketch's testable consequence (48 realizations)",fontweight="bold")
ax.legend(loc="upper right",fontsize=9)
fig.savefig("/tmp/pipe/ens_gravity.png",dpi=140,bbox_inches="tight"); plt.close(fig)

# Fig 4: distributions
fig,axs=plt.subplots(1,4,figsize=(13,3.1))
def hist(ax,vals,title,xl,col):
    ax.hist(vals,bins=12,color=col,edgecolor="white"); ax.set_title(title,fontsize=10); ax.set_xlabel(xl); ax.set_yticks([])
hist(axs[0],[r["diam"] for r in R],"rim diameter","km","#5b9dff")
hist(axs[1],[r["apex"] for r in R],"central-uplift apex","km depth","#3fbfae")
hist(axs[2],[r["central_high"] for r in R],"central gravity high","mGal","#d1362f")
hist(axs[3],[-r["annular_low"] for r in R],"annular gravity low","mGal (depth)","#f0a742")
fig.suptitle("Realized parameter & prior-predictive metric distributions",fontweight="bold",fontsize=11)
fig.tight_layout(rect=[0,0,1,0.9]); fig.savefig("/tmp/pipe/ens_hist.png",dpi=140,bbox_inches="tight"); plt.close(fig)

# ---- summary ----
import statistics as st
def ms(v): return (float(np.mean(v)), float(np.std(v)))
summ=dict(N=N, n_valid=int(sum(r["valid"] for r in R)),
          diam=ms([r["diam"] for r in R]), apex=ms([r["apex"] for r in R]),
          central_high=ms([r["central_high"] for r in R]), annular_low=ms([r["annular_low"] for r in R]),
          ring_r_grav=ms([r["ring_r_grav"] for r in R]))
json.dump(summ, open("/tmp/pipe/ prior_summary.json".replace(" ",""),"w"), indent=2)
print("N=%d valid=%d"%(summ["N"],summ["n_valid"]))
print("diam %.0f±%.0f km | central high %.1f±%.1f mGal | annular low %.1f±%.1f mGal | ring_r(grav) %.1f±%.1f km"%(
    *summ["diam"], *summ["central_high"], *summ["annular_low"], *summ["ring_r_grav"]))
