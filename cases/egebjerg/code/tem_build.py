# -*- coding: utf-8 -*-
"""EM rung: forward the grammar at subsampled SkyTEM soundings with the VALIDATED loop forward,
reduce to gain-independent decay SHAPE, save per-hypothesis. Run per hypothesis: python tem_build.py H2
"""
import numpy as np, pandas as pd, json, sys, os
sys.path.insert(0,'/tmp/denmark/build')
from valley_sampler import build_scene, DOM
import tem_forward as F
from scipy.spatial import cKDTree

NS=80; N=40                     # soundings, realizations per hypothesis
RP=json.load(open('/tmp/denmark/build/resistivity_prior.json'))['facies_ohm_m']
ORDER=['TILL','MW_SAND','GL_CLAY','PREQ']

def draw_res(rng):
    return np.array([np.exp(rng.uniform(np.log(RP[k]['lo']),np.log(RP[k]['hi']))) for k in ORDER])

def pick_soundings():
    pos=pd.read_csv('/tmp/denmark/data/skytem/skytem_pos.csv').drop_duplicates('position')
    g=pd.read_csv('/tmp/denmark/data/skytem/skytem_gates.csv')
    gt=pd.read_csv('/tmp/denmark/data/skytem/skytem_gatetimes.csv')
    tHM=gt[gt.temsegno==2].sort_values('gateno')
    # HM positions inside domain
    m=(pos.xutm>=DOM['X0'])&(pos.xutm<=DOM['X1'])&(pos.yutm>=DOM['Y0'])&(pos.yutm<=DOM['Y1'])
    hmpos=set(g[g.temsegno==2].position.unique())
    cand=pos[m & pos.position.isin(hmpos)].copy()
    # spatially spread subsample
    rng=np.random.default_rng(3)
    idx=rng.choice(len(cand),size=min(NS,len(cand)),replace=False)
    sub=cand.iloc[idx].copy()
    # observed HM shape per chosen sounding (real dbdt, quality=1)
    gh=g[(g.temsegno==2)&(g.quality==1)&(g.dbdt>0)]
    tmap=dict(zip(tHM.gateno,tHM.gcentertime))
    tref=np.sort(tHM.gcentertime.values)              # common HM gate-time grid
    obs_sh=[]; keep=[]
    for _,r in sub.iterrows():
        gg=gh[gh.position==r['position']].sort_values('gateno')
        if len(gg)>=10:
            t=gg.gateno.map(tmap).values; d=gg.dbdt.values
            o=np.argsort(t); t=t[o]; d=d[o]
            span=np.log10(t.max())-np.log10(t.min())
            tot=np.log10(tref.max())-np.log10(tref.min())
            if span>=0.55*tot:                         # covers >=55% of the HM log-time range
                sh=np.interp(np.log10(tref),np.log10(t),F.shape(d))  # clamps outside available range
                obs_sh.append(sh); keep.append(True)
            else: keep.append(False)
        else: keep.append(False)
    sub=sub[keep].reset_index(drop=True)
    self_tref=tref
    # terrain from nearest well
    w=pd.read_csv('/tmp/denmark/data/egebjerg_wells.csv',low_memory=False)
    wt=cKDTree(np.c_[pd.to_numeric(w.x),pd.to_numeric(w.y)])
    we=pd.to_numeric(w.elev,errors='coerce').values
    _,wi=wt.query(np.c_[sub.xutm,sub.yutm],k=1)
    zt=we[wi]; med=np.nanmedian(we); zt=np.where(np.isfinite(zt),zt,med)
    sub['zt']=zt
    return sub, np.array(obs_sh), tref

def res_column(scene, x, y, zt, res_facies, zmax=200.0):
    codes=scene.facies_column(x,y,zt,zmax)          # 5 m facies from terrain down
    rho=res_facies[codes]
    # merge into layers, bottoms as depths
    dep=np.arange(5.0, zmax+0.1, 5.0)[:len(rho)]
    return rho, dep

def run(hypo):
    sub,OBS,tref=pick_soundings()                     # OBS: (nS, ngates) observed shape on tref
    ns=len(sub)
    print(f"{hypo}: {ns} soundings, N={N}")
    SH=np.zeros((N,ns,len(tref)))
    for j in range(N):
        sc=build_scene(hypo, 5000+j+{'H1':0,'H2':1000,'H3':2000,'H4':3000}[hypo])
        rng=np.random.default_rng(9000+j)
        rf=draw_res(rng)
        for i,r in sub.iterrows():
            rho,dep=res_column(sc, r['xutm'], r['yutm'], r['zt'], rf)
            d=F.dbdt(list(rho),list(dep),tref)
            SH[j,i]=F.shape(d)
    np.save(f'/tmp/denmark/build/tem_sh_{hypo}.npy', SH)
    if not os.path.exists('/tmp/denmark/build/tem_sh_OBS.npy'):
        np.save('/tmp/denmark/build/tem_sh_OBS.npy', OBS)
        sub[['position','xutm','yutm','zt']].to_csv('/tmp/denmark/build/tem_soundings.csv',index=False)
    print(f"  saved tem_sh_{hypo}.npy shape {SH.shape}")

if __name__=="__main__":
    run(sys.argv[1])
