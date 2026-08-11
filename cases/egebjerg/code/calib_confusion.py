# -*- coding: utf-8 -*-
"""Empirical confusion matrix from close well pairs (<50 m): near-twin logs should agree;
their disagreement rate per facies IS the effective misclassification noise (method §2.1)."""
import numpy as np, pandas as pd, json, sys
sys.path.insert(0,'/tmp/denmark/build')
from build_main import load_observed, observed_column, MAP, DZ
from scipy.spatial import cKDTree

def run(radius=50.0):
    wells,logs=load_observed()
    xy=np.array([[w['x'],w['y']] for w in wells])
    cols=[observed_column(w,logs) for w in wells]
    tree=cKDTree(xy); pairs=tree.query_pairs(radius)
    C=np.zeros((4,4)); npairs_used=0; nbins=0
    for i,j in pairs:
        a,b=cols[i],cols[j]; n=min(len(a),len(b))
        if n==0: continue
        used=False
        for k in range(n):
            fa,fb=a[k],b[k]
            if fa>=0 and fb>=0:
                C[fa,fb]+=1; C[fb,fa]+=1; nbins+=1; used=True
        if used: npairs_used+=1
    # row-normalize (symmetric co-occurrence -> conditional)
    Cn=C/ (C.sum(1,keepdims=True)+1e-9)
    print(f"pairs<{radius:.0f}m used: {npairs_used}, matched 5m bins: {nbins}")
    lab=['TILL','MW_SAND','GL_CLAY','PREQ']
    print("empirical confusion (row=one log's call, col=near-twin's call):")
    print("            "+"  ".join(f"{l:>8}" for l in lab))
    for r in range(4):
        print(f"{lab[r]:>10}  "+"  ".join(f"{Cn[r,c]:8.3f}" for c in range(4)))
    print("diagonal (agreement):", np.round(np.diag(Cn),3).tolist())
    support=C.sum(1).astype(int)
    # regularize under-supported rows (PREQ: only ~39 bins in close pairs -> unreliable).
    # keep well-supported rows (TILL/MW_SAND/GL_CLAY, >1000 bins) empirical;
    # replace PREQ row with a conservative diagonal-dominant row (modest clay leakage) so the
    # depth-to-base signal is not destroyed by an under-sampled estimate.
    Cu=Cn.copy()
    MINSUP=300
    PREQ_ROW=np.array([0.05,0.05,0.10,0.80])   # conservative; reflects clay/pre-Q ambiguity
    for r in range(4):
        if support[r]<MINSUP:
            Cu[r]= PREQ_ROW if r==3 else np.eye(4)[r]*0.8+0.0667
    Cu=Cu/Cu.sum(1,keepdims=True)
    print("USED confusion (PREQ row regularized, support<%d):"%MINSUP)
    for r in range(4):
        print(f"{lab[r]:>10}  "+"  ".join(f"{Cu[r,c]:8.3f}" for c in range(4))+f"   (support {support[r]})")
    json.dump({"radius_m":radius,"npairs":npairs_used,"nbins":nbins,"labels":lab,
               "confusion_empirical":Cn.tolist(),"support":support.tolist(),
               "confusion_used":Cu.tolist(),
               "note":"rows with support<%d regularized; PREQ (support %d) set conservative diagonal-dominant; includes real lateral variability so it is an UPPER bound on pure misclassification (conservative for falsification)."%(MINSUP,support[3])},
              open('/tmp/denmark/build/confusion_empirical.json','w'),indent=2)
    print("saved confusion_empirical.json (empirical + used)")
    return Cu

if __name__=="__main__":
    run()
