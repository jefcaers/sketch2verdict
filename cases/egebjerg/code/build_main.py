# -*- coding: utf-8 -*-
"""
Egebjerg borehole-rung falsification: forward the valley grammar at REAL Jupiter wells,
reduce to Level-A summaries, run distance-based kernel SD/OD verdicts per hypothesis.
First pass (declared simplifications in valley_sampler.py). Data = real wells; azimuths = assumption.
"""
import numpy as np, pandas as pd, json, sys
sys.path.insert(0,'/tmp/denmark/build')
from valley_sampler import build_scene, DOM, _polyline_dist, FACIES

DZ=5.0; TAU=40.0            # thick-Quaternary threshold (m) for valley-hit
MOTIF_MINDEP=30.0
rng_global=np.random.default_rng(0)

# ---------- confusion matrix: empirical (from close pairs) if available, else declared ----------
import os,json as _json
if os.path.exists('/tmp/denmark/build/confusion_empirical.json'):
    _c=_json.load(open('/tmp/denmark/build/confusion_empirical.json'))
    CONF=np.array(_c['confusion_used']); CONF_SRC='empirical (close-pair, PREQ regularized)'
else:
    CONF=np.array([[0.80,0.10,0.08,0.02],[0.10,0.82,0.05,0.03],
                   [0.10,0.06,0.80,0.04],[0.03,0.03,0.06,0.88]]); CONF_SRC='declared'
CONF=CONF/CONF.sum(1,keepdims=True)

# ---------- DGU symbol -> facies mapping (from CODE table, decoded) ----------
MAP={}
for s in ['ml','ms','o','m']: MAP[s]=0            # till / fill / topsoil -> TILL-ish cover
for s in ['ds','dg','di','ts','s','g','es','u']: MAP[s]=1   # meltwater/sand/gravel -> MW_SAND
for s in ['dl','l','tl','i','ft','hp']: MAP[s]=2   # fine / glaciolacustrine / organic -> GL_CLAY
for s in ['gl','gs','k','p','sl','rl','pl','ka','kk']: MAP[s]=3   # pre-Quaternary -> PREQ
# 'x' unknown left unmapped

# ============================ observed logs ============================
def load_observed():
    w=pd.read_csv('/tmp/denmark/data/egebjerg_wells.csv',low_memory=False)
    # step-0 CSV already carries x,y,depth,elev; use them
    w=w.rename(columns={'depth':'dd','elev':'zt','BOREHOLEID':'id'})
    for c in ['x','y','zt','dd']: w[c]=pd.to_numeric(w[c],errors='coerce')
    m=(w.x>=DOM['X0'])&(w.x<=DOM['X1'])&(w.y>=DOM['Y0'])&(w.y<=DOM['Y1'])&w.zt.notna()&w.dd.notna()&(w.dd>0)
    w=w[m].copy()
    l=pd.read_csv('/tmp/denmark/data/egebjerg_lith.csv',low_memory=False)
    l=l.rename(columns={'BOREHOLEID':'id','TOP':'top','BOTTOM':'bot','ROCKSYMBOL':'sym'})
    l['top']=pd.to_numeric(l['top'],errors='coerce'); l['bot']=pd.to_numeric(l['bot'],errors='coerce')
    l['sym']=l['sym'].astype(str).str.strip().str.lower()
    l=l.dropna(subset=['top','bot','sym'])
    l['f']=l['sym'].map(MAP)
    logs={}
    for wid,g in l.groupby('id'):
        g=g.sort_values('top')
        logs[wid]=g[['top','bot','f']].values
    wells=[]
    for _,r in w.iterrows():
        wells.append(dict(id=r['id'],x=r['x'],y=r['y'],zt=r['zt'],dd=r['dd']))
    return wells, logs

def observed_column(well, logs):
    """facies at 5 m samples (depth) for an observed well; -1 where no lith / unknown."""
    dd=well['dd']; zs_dep=np.arange(DZ*0.5, dd, DZ)
    arr=np.full(len(zs_dep),-1,dtype=int)
    lg=logs.get(well['id'])
    if lg is not None:
        for i,dep in enumerate(zs_dep):
            for (top,bot,f) in lg:
                if top<=dep<bot and not np.isnan(f):
                    arr[i]=int(f); break
    return arr

# ============================ Level-A summaries ============================
def summarize(col, dd):
    """col: facies codes (may contain -1 unknown). returns dict of Level-A summaries."""
    valid=col[col>=0]
    reachedPREQ = (col==3).any()
    if reachedPREQ:
        idx=np.argmax(col==3); dtb=(idx+0.5)*DZ; cens=False
    else:
        dtb=dd; cens=True
    hit = 1 if ((not cens and dtb>TAU) or (cens and dd>TAU)) else 0
    nonpq = valid[valid!=3]
    sandfrac = (nonpq==1).mean() if len(nonpq)>0 else np.nan
    # transitions
    seq=col[col>=0]
    ntrans = int((np.diff(seq)!=0).sum()) if len(seq)>1 else 0
    # incision-motif COUNT: number of deep MW_SAND-over-GL_CLAY couplets (>MOTIF_MINDEP).
    # Multiple couplets in one deep well is the cross-cutting fingerprint (H2>H1).
    motif=0
    for i in range(len(col)-1):
        dep=(i+0.5)*DZ
        if dep>=MOTIF_MINDEP and col[i]==1 and col[i+1]==2:
            motif+=1
    return dict(dtb=dtb,cens=cens,hit=hit,sandfrac=sandfrac,ntrans=ntrans,motif=motif,
                deep=(dd>TAU or reachedPREQ))

# ============================ forward (simulated) ============================
def forward_realization(scene, wells, seed):
    rng=np.random.default_rng(seed)
    xs=np.array([w['x'] for w in wells]); ys=np.array([w['y'] for w in wells])
    zts=np.array([w['zt'] for w in wells])
    zpq=zts-scene.pqd(xs,ys)          # pre-Q ELEV = terrain - depth (terrain-relative, calibrated)
    # covering valleys per well
    cov=[[] for _ in wells]
    for v in scene.valleys:
        d=_polyline_dist(xs,ys,v['pts'])
        inside=np.where(d<=v['hw'])[0]
        for i in inside: cov[i].append((v['g'], float(zpq[i]-v['depth'])))
    sums=[]
    for i,w in enumerate(wells):
        zt=w['zt']; dd=w['dd']; zpq_i=float(zpq[i])
        zs=np.arange(zt-DZ*0.5, zt-dd, -DZ)
        zbase=min([zb for _,zb in cov[i]], default=zpq_i)
        col=np.empty(len(zs),dtype=int)
        for k,z in enumerate(zs):
            if z<zbase: col[k]=3
            elif z>=zpq_i:
                f=scene._facies_from_beds(scene.cover,z); col[k]=f if f is not None else 0
            else:
                elig=[(g,zb) for (g,zb) in cov[i] if zb<=z]
                if not elig: col[k]=3
                else:
                    g=max(elig,key=lambda t:t[0])[0]
                    zb_g=dict((gg,zb) for gg,zb in cov[i])[g]
                    f=scene._facies_from_beds(scene.motifs[g], z-zb_g)
                    col[k]=f if f is not None else 0
        # apply confusion matrix
        u=rng.random(len(col))
        noisy=col.copy()
        for c in range(4):
            m=col==c
            if m.any():
                draws=rng.choice(4,size=m.sum(),p=CONF[c])
                noisy[m]=draws
        sums.append(summarize(noisy,dd))
    return sums

# ============================ dataset-level channels ============================
def channels(sumlist, deepmask):
    """extract channel-ready arrays from a list of per-well summaries."""
    hit=np.array([s['hit'] for s in sumlist])[deepmask]
    dtb=np.array([s['dtb'] for s in sumlist])
    cens=np.array([s['cens'] for s in sumlist])
    dtb_unc=dtb[deepmask & ~cens]                     # uncensored depth-to-base on deep wells
    sand=np.array([s['sandfrac'] for s in sumlist]); sand=sand[~np.isnan(sand)]
    ntr=np.array([s['ntrans'] for s in sumlist])[deepmask]
    motif=np.array([s['motif'] for s in sumlist])[deepmask]        # per-well couplet COUNTS
    return dict(hit=hit, dtb=dtb_unc, sand=sand, ntr=ntr, motif=motif,
                motif_rate=float((motif>0).mean()) if len(motif) else 0.0)

def emd(a,b):
    if len(a)==0 or len(b)==0: return 0.0
    grid=np.linspace(min(a.min(),b.min()), max(a.max(),b.max()), 64)
    fa=np.searchsorted(np.sort(a),grid)/len(a); fb=np.searchsorted(np.sort(b),grid)/len(b)
    return np.trapezoid(np.abs(fa-fb),grid)/ (grid[-1]-grid[0]+1e-9)

def js(a,b,bins):
    ha,_=np.histogram(a,bins=bins,density=True); hb,_=np.histogram(b,bins=bins,density=True)
    ha=ha/ (ha.sum()+1e-12)+1e-12; hb=hb/(hb.sum()+1e-12)+1e-12
    m=0.5*(ha+hb)
    kl=lambda p,q:np.sum(p*np.log(p/q))
    return 0.5*kl(ha,m)+0.5*kl(hb,m)

def dist(cA,cB):
    """per-channel distances between two datasets' channel dicts."""
    dhit=np.mean(np.abs(cA['hit'].astype(float)-cB['hit'].astype(float))) if len(cA['hit'])==len(cB['hit']) and len(cA['hit'])>0 else 0.0
    ddtb=emd(cA['dtb'],cB['dtb'])
    dsand=js(cA['sand'],cB['sand'],np.linspace(0,1,9)) if len(cA['sand'])>0 and len(cB['sand'])>0 else 0.0
    dntr=emd(cA['ntr'].astype(float),cB['ntr'].astype(float))
    dmot=emd(cA['motif'].astype(float),cB['motif'].astype(float))
    return np.array([dhit,ddtb,dsand,dntr,dmot])

# ============================ kernel SD/OD ============================
def mds_coords(D):
    n=D.shape[0]; J=np.eye(n)-np.ones((n,n))/n
    B=-0.5*J@(D**2)@J
    w,V=np.linalg.eigh(B)
    order=np.argsort(w)[::-1]; w=w[order]; V=V[:,order]
    w=np.clip(w,0,None)
    Y=V*np.sqrt(w+1e-12)
    return Y, w

def sd_od_from_D(D, obs_idx, var_keep=0.9):
    Y,w=mds_coords(D)
    pos=w>1e-9; Yp=Y[:,pos]; wv=w[pos]
    cum=np.cumsum(wv)/np.sum(wv); k=max(int(np.argmax(cum>=var_keep)+1),2); k=min(k,Yp.shape[1])
    pri=np.ones(D.shape[0],bool); pri[obs_idx]=False
    T=Yp[:,:k]; mu=T[pri].mean(0); C=np.cov(T[pri].T)+1e-6*np.eye(k); Ci=np.linalg.inv(C)
    d=T-mu; SD=np.sqrt(np.einsum('ij,jk,ik->i',d,Ci,d))
    OD=np.sqrt(np.sum(Yp[:,k:]**2,axis=1)) if Yp.shape[1]>k else np.zeros(D.shape[0])
    N=pri.sum()
    p_sd=(np.sum(SD[pri]>=SD[obs_idx])+1)/(N+1)
    p_od=(np.sum(OD[pri]>=OD[obs_idx])+1)/(N+1)
    return dict(SD=SD,OD=OD,k=int(k),p_sd=float(p_sd),p_od=float(p_od),pri=pri)

# ============================ main ============================
def run(N=120, seed0=1000):
    print("loading observed…")
    print(f"  confusion matrix: {CONF_SRC}")
    wells,logs=load_observed()
    print(f"  {len(wells)} wells in domain")
    obs_sum=[summarize(observed_column(w,logs), w['dd']) for w in wells]
    deepmask=np.array([s['deep'] for s in obs_sum])
    print(f"  deep/informative wells: {deepmask.sum()}")
    obs_ch=channels(obs_sum,deepmask)
    print(f"  OBS: hit-rate {obs_ch['hit'].mean():.3f}, motif-rate {obs_ch['motif_rate']:.3f}, "
          f"median dtb {np.median(obs_ch['dtb']) if len(obs_ch['dtb']) else float('nan'):.1f}, n_uncens_dtb {len(obs_ch['dtb'])}")
    results={}
    for hypo in ["H1","H2","H3","H4"]:
        print(f"\n=== {hypo}: forwarding {N} realizations ===")
        chs=[]
        for j in range(N):
            sc=build_scene(hypo, seed0+ j + {"H1":0,"H2":10000,"H3":20000,"H4":30000}[hypo])
            sm=forward_realization(sc, wells, seed0+100000+j)
            chs.append(channels(sm,deepmask))
        ens_hit=np.mean([c['hit'].mean() for c in chs]); ens_mot=np.mean([c['motif_rate'] for c in chs])
        ens_dtb=np.median(np.concatenate([c['dtb'] for c in chs if len(c['dtb'])])) if any(len(c['dtb']) for c in chs) else float('nan')
        print(f"  ensemble means: hit={ens_hit:.3f} (obs {obs_ch['hit'].mean():.3f}) "
              f"motif_rate={ens_mot:.3f} (obs {obs_ch['motif_rate']:.3f}) med_dtb={ens_dtb:.1f} (obs {np.median(obs_ch['dtb']) if len(obs_ch['dtb']) else float('nan'):.1f})")
        # build combined + per-channel distance matrices over [priors..., obs]
        allc=chs+[obs_ch]; n=len(allc); obs_idx=n-1
        Dch=np.zeros((5,n,n))
        for a in range(n):
            for b in range(a+1,n):
                dv=dist(allc[a],allc[b])
                Dch[:,a,b]=dv; Dch[:,b,a]=dv
        # standardize each channel by median prior-prior distance, sum -> joint
        Dj=np.zeros((n,n))
        chan_p={}
        names=['hit','dtb','sand','ntrans','motif']
        JOINT_CHANNELS={'hit','dtb','motif'}          # ntrans EXCLUDED: obs unknown-gaps (over-res §4).
                                                       # sand EXCLUDED: cover-dominated + distributionally
                                                       # uncalibratable (calib_infill.py: ensemble sand
                                                       # saturates ~0.17 < obs 0.20 for any psand) -> not
                                                       # a robust discriminator. Verdict = GEOMETRY only.
        for ci,nm in enumerate(names):
            Dc=Dch[ci]
            pri_pairs=Dc[:N,:N][np.triu_indices(N,1)]
            med=np.median(pri_pairs)+1e-9
            if nm in JOINT_CHANNELS: Dj+=Dc/med
            r=sd_od_from_D(Dc,obs_idx)
            chan_p[nm]=dict(p_sd=r['p_sd'],p_od=r['p_od'])
        rj=sd_od_from_D(Dj,obs_idx)
        verdict = "FALSIFIED" if (rj['p_od']<0.025 or rj['p_sd']<0.025) else "survives"
        results[hypo]=dict(joint=dict(p_sd=rj['p_sd'],p_od=rj['p_od'],k=rj['k']),
                           channels=chan_p, verdict=verdict,
                           SD=rj['SD'].tolist(), OD=rj['OD'].tolist(), obs_idx=obs_idx, N=N)
        print(f"  joint: p_SD={rj['p_sd']:.3f} p_OD={rj['p_od']:.3f} k={rj['k']} -> {verdict}")
        print("  per-channel p_SD:", {k:round(v['p_sd'],3) for k,v in chan_p.items()})
        print("  per-channel p_OD:", {k:round(v['p_od'],3) for k,v in chan_p.items()})
    json.dump({"results":{h:{kk:vv for kk,vv in r.items() if kk not in ('SD','OD')} for h,r in results.items()},
               "obs":{ 'hit_rate':float(obs_ch['hit'].mean()),'motif_rate':float(obs_ch['motif_rate']),
                       'median_dtb':float(np.median(obs_ch['dtb'])) if len(obs_ch['dtb']) else None,
                       'n_deep':int(deepmask.sum()),'n_wells':len(wells)}},
              open('/tmp/denmark/build/verdicts.json','w'),indent=2)
    np.save('/tmp/denmark/build/sdod.npy', results, allow_pickle=True)
    print("\nsaved verdicts.json + sdod.npy")
    return results

if __name__=="__main__":
    run(N=int(sys.argv[1]) if len(sys.argv)>1 else 120)
