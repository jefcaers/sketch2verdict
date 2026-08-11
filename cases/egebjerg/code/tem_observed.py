# -*- coding: utf-8 -*-
"""Forward-free observed-SkyTEM reduction: per-sounding gain-INDEPENDENT decay-shape features
(early/late log-log slopes of dB/dt), mapped and tested against the borehole valley signal.
No forward solver — this is a direct data reduction that corroborates/challenges the borehole rung."""
import numpy as np, pandas as pd, json, sys
sys.path.insert(0,'/tmp/denmark/build')
from scipy.spatial import cKDTree

def load():
    pos=pd.read_csv('/tmp/denmark/data/skytem/skytem_pos.csv').drop_duplicates('position')
    g=pd.read_csv('/tmp/denmark/data/skytem/skytem_gates.csv')
    gt=pd.read_csv('/tmp/denmark/data/skytem/skytem_gatetimes.csv')
    return pos,g,gt

def slopes():
    pos,g,gt=load()
    g=g[(g.quality==1)&(g.dbdt>0)].copy()
    tmap={(int(r.temsegno),int(r.gateno)):r.gcentertime for r in gt.itertuples()}
    g['t']=[tmap.get((int(a),int(b)),np.nan) for a,b in zip(g.temsegno,g.gateno)]
    g=g.dropna(subset=['t'])
    g['lt']=np.log(g['t']); g['ld']=np.log(g['dbdt'])
    # each position carries ONE moment (LM temsegno1 = early/shallow, HM temsegno2 = late/deep)
    rows=[]
    for p,gg in g.groupby('position'):
        seg=int(gg.temsegno.iloc[0])
        if len(gg)>=5:
            sl=np.polyfit(gg['lt'],gg['ld'],1)[0]
            # late-window slope over the latest half of the decay (deep-sensing part)
            late=gg[gg['t']>=gg['t'].median()]
            slL=np.polyfit(late['lt'],late['ld'],1)[0] if len(late)>=3 else sl
            rows.append((p,seg,sl,slL))
    df=pd.DataFrame(rows,columns=['position','moment','slope_full','slope_late'])
    df=df.merge(pos[['position','xutm','yutm']],on='position')
    return df

def corroborate(df):
    """test: do soundings near thick-Quaternary ('hit') wells show a different decay shape
    than soundings near thin-Quaternary ('no-hit', shallow pre-Q) wells?"""
    from build_main import load_observed, observed_column, summarize
    wells,logs=load_observed()
    lab=[]; wx=[]; wy=[]
    for w in wells:
        s=summarize(observed_column(w,logs),w['dd'])
        if s['deep']:
            wx.append(w['x']); wy.append(w['y']); lab.append(s['hit'])
    wx=np.array(wx); wy=np.array(wy); lab=np.array(lab)
    tree=cKDTree(np.c_[wx,wy])
    d,idx=tree.query(np.c_[df.xutm,df.yutm],k=1)
    near=d<400
    hit=lab[idx]
    # use HM (late/deep) soundings for the deep-geometry corroboration
    hm=df.moment==2
    res={}
    for grp,name in [(1,'over thick-Quaternary (hit) wells'),(0,'over thin-Quaternary (no-hit) wells')]:
        m=near&hm.values&(hit==grp)
        res[name]=dict(n=int(m.sum()),
                       slope_late_median=float(np.median(df.slope_late[m])) if m.any() else None,
                       slope_full_median=float(np.median(df.slope_full[m])) if m.any() else None)
    return res, near, hit

if __name__=="__main__":
    df=slopes()
    print(f"soundings with usable decay: {len(df)} (LM {int((df.moment==1).sum())}, HM {int((df.moment==2).sum())})")
    hm=df[df.moment==2]
    print(f"HM late-slope: median {hm.slope_late.median():.2f}, IQR [{hm.slope_late.quantile(.25):.2f},{hm.slope_late.quantile(.75):.2f}]")
    res,near,hit=corroborate(df)
    print("\nCORROBORATION (HM late decay shape vs borehole valley signal):")
    for k,v in res.items(): print(f"  {k}: n={v['n']}, late-slope median={v['slope_late_median']}, full-slope median={v['slope_full_median']}")
    df.to_csv('/tmp/denmark/build/tem_obs_slopes.csv',index=False)
    json.dump(res,open('/tmp/denmark/build/tem_corroboration.json','w'),indent=2)
    print("saved tem_obs_slopes.csv + tem_corroboration.json")
