# -*- coding: utf-8 -*-
"""EM verdict + joint borehole+EM. Distance between datasets = mean over soundings of L2 between
gain-independent decay-SHAPE vectors. Kernel SD/OD (same machinery as build_main). Joint = standardized
EM distance + standardized borehole joint distance."""
import numpy as np, json, sys
sys.path.insert(0,'/tmp/denmark/build')
from build_main import sd_od_from_D

HYPS=['H1','H2','H3','H4']
OBS=np.load('/tmp/denmark/build/tem_sh_OBS.npy')     # (nS, ng)
SH={h:np.load(f'/tmp/denmark/build/tem_sh_{h}.npy') for h in HYPS}  # (N,nS,ng)

def dset_dist(A,B):
    """A,B: (nS,ng) shape matrices -> mean over soundings of L2 distance."""
    return np.mean(np.sqrt(np.sum((A-B)**2,axis=1)))

res={}
for h in HYPS:
    M=SH[h]; N=M.shape[0]
    alld=list(M)+[OBS]; n=N+1; oi=N
    D=np.zeros((n,n))
    for a in range(n):
        for b in range(a+1,n):
            d=dset_dist(alld[a],alld[b]); D[a,b]=d; D[b,a]=d
    r=sd_od_from_D(D,oi)
    verdict="FALSIFIED" if (r['p_od']<0.025 or r['p_sd']<0.025) else "survives"
    res[h]=dict(p_sd=r['p_sd'],p_od=r['p_od'],k=r['k'],verdict=verdict,
                SD=r['SD'].tolist(),OD=r['OD'].tolist(),N=N,obs_idx=oi,
                Dmed=float(np.median(D[:N,:N][np.triu_indices(N,1)])),
                Dobs=float(np.median(D[oi,:N])))
    print(f"EM {h}: p_SD={r['p_sd']:.3f} p_OD={r['p_od']:.3f} k={r['k']} -> {verdict}"
          f"  (median prior-prior dist {res[h]['Dmed']:.3f}, obs-to-prior {res[h]['Dobs']:.3f})")

# joint borehole + EM
bore=json.load(open('/tmp/denmark/build/verdicts.json'))['results']
print("\nJOINT borehole+EM (equal-weight standardized):")
joint={}
for h in HYPS:
    # EM joint distance matrix (standardized) already have D via res; recompute standardized sum
    M=SH[h]; N=M.shape[0]; alld=list(M)+[OBS]; n=N+1; oi=N
    Dem=np.zeros((n,n))
    for a in range(n):
        for b in range(a+1,n):
            d=dset_dist(alld[a],alld[b]); Dem[a,b]=d; Dem[b,a]=d
    Dem/= (np.median(Dem[:N,:N][np.triu_indices(N,1)])+1e-12)
    # borehole SD/OD are summarized; for a clean joint we use the borehole joint p as an independent
    # block via Fisher combination of the two independent joint p_OD/p_SD (EM vs borehole).
    from scipy.stats import combine_pvalues
    b=bore[h]['joint']
    # combine the more-conservative (larger) of SD/OD per method as the method's joint p
    pbore=max(b['p_sd'],b['p_od']); pem=max(res[h]['p_sd'],res[h]['p_od'])
    stat,pj=combine_pvalues([pbore,pem],method='fisher')
    verdict="FALSIFIED" if pj<0.025 else "survives"
    joint[h]=dict(p_borehole=pbore,p_em=pem,p_joint=float(pj),verdict=verdict)
    print(f"  {h}: p_borehole={pbore:.3f}  p_EM={pem:.3f}  ->  Fisher joint p={pj:.4f}  {verdict}")

json.dump({"em":{h:{k:v for k,v in res[h].items() if k not in ('SD','OD')} for h in HYPS},
           "joint":joint,"n_soundings":int(OBS.shape[0])},
          open('/tmp/denmark/build/tem_verdicts.json','w'),indent=2)
np.save('/tmp/denmark/build/tem_sdod.npy',res,allow_pickle=True)
print("\nsaved tem_verdicts.json + tem_sdod.npy")
