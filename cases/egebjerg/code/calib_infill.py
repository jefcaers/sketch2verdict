# -*- coding: utf-8 -*-
"""Prior-predictive calibration of infill sand fraction: sweep INFILL_PSAND, forward the grammar at
real wells, compare ensemble sand-fraction distribution to observed. Pick psand that brackets data."""
import numpy as np, os, sys, json
sys.path.insert(0,'/tmp/denmark/build')

def ens_sandfrac(psand, hypo="H2", N=25):
    os.environ["INFILL_PSAND"]=f"{psand}"
    # reimport modules so the new env is picked up in the motif
    import importlib, valley_sampler, build_main
    importlib.reload(valley_sampler); importlib.reload(build_main)
    from build_main import load_observed, forward_realization, channels
    from valley_sampler import build_scene
    wells,logs=load_observed()
    import numpy as np
    from build_main import observed_column, summarize
    obs=[summarize(observed_column(w,logs),w['dd']) for w in wells]
    deep=np.array([s['deep'] for s in obs])
    meds=[]
    for j in range(N):
        sc=build_scene(hypo, 42000+j)
        sm=forward_realization(sc, wells, 43000+j)
        ch=channels(sm,deep)
        if len(ch['sand']): meds.append(np.median(ch['sand']))
    return np.mean(meds), np.std(meds)

if __name__=="__main__":
    # observed target
    os.environ.pop("INFILL_PSAND",None)
    import importlib, valley_sampler, build_main
    importlib.reload(valley_sampler); importlib.reload(build_main)
    from build_main import load_observed, observed_column, summarize, channels
    wells,logs=load_observed()
    obs=[summarize(observed_column(w,logs),w['dd']) for w in wells]
    deep=np.array([s['deep'] for s in obs]); obs_med=np.median(channels(obs,deep)['sand'])
    print(f"observed sand-fraction median (deep wells) = {obs_med:.3f}\n")
    print("psand  ens_median(±sd)")
    best=None
    for ps in [0.10,0.15,0.20,0.25,0.30,0.40]:
        m,s=ens_sandfrac(ps)
        flag=""
        if best is None or abs(m-obs_med)<best[1]: best=(ps,abs(m-obs_med),m)
        print(f"{ps:.2f}   {m:.3f} (±{s:.3f})")
    print(f"\nbest psand ≈ {best[0]:.2f} (ensemble median {best[2]:.3f} vs observed {obs_med:.3f})")
    json.dump({"observed_median":float(obs_med),"best_psand":float(best[0])},
              open('/tmp/denmark/build/infill_calibration.json','w'),indent=2)
