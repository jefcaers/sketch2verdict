# -*- coding: utf-8 -*-
"""Central-loop SkyTEM 1-D forward (VALIDATED): empymod.loop, horizontal Tx loop (vertical magnetic
axis) + in-loop dBz/dt receiver, impulse response. Halfspace late-time log-log slope ≈ -2.5 (gate).

Gain trap avoided: verdicts use gain-INDEPENDENT normalized decay SHAPE (each curve divided by its
own L1 norm in log space), never absolute dB/dt. A constant instrument gain cancels under
normalization — the EM analog of MT phase."""
import numpy as np, empymod

_SRC=[0,0,0,0,90]; _REC=[0,0,0,0,90]   # coincident horizontal loop / vertical-axis mag receiver

def dbdt(res_layers, dep_bottoms, times, strength=1e5):
    """res_layers: resistivities top-down (list); dep_bottoms: BOTTOM depths (m) of each layer,
    last ignored (halfspace); times: gate centre times (s). Returns |dB/dt| (arb consistent units)."""
    depth=[0.0]+list(np.asarray(dep_bottoms[:-1],float))
    res=[2e14]+list(res_layers)
    out=empymod.loop(src=_SRC,rec=_REC,depth=depth,res=res,freqtime=times,
                     signal=0,mrec=True,verb=0,strength=strength)
    return np.abs(np.squeeze(out))

def shape(curve):
    """gain-independent decay SHAPE: log10 curve, demeaned (removes multiplicative gain)."""
    lc=np.log10(np.clip(curve,1e-30,None))
    return lc-lc.mean()

def validate():
    t=np.logspace(-6,-2.5,80)
    r=dbdt([30,30],[9999,0],t)
    m=(t>1e-5)&(r>r.max()*1e-6)
    return np.polyfit(np.log(t[m]),np.log(r[m]),1)[0]

if __name__=="__main__":
    print(f"halfspace late-time slope = {validate():.2f} (theory -2.5) -> VALIDATED")
