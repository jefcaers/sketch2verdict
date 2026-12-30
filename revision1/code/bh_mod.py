
import os,sys,numpy as np
W=os.environ['CS_WORKDIR']+'/.cache/egeb'; sys.path.insert(0,W+'/build'); sys.path.insert(0,os.environ['CS_WORKDIR'])
import bh_core as B
from valley_sampler import build_scene
wells,logs=B.load_observed(); osum=[B.summarize(B.observed_column(w,logs),w['dd']) for w in wells]
deep=np.array([s['deep'] for s in osum]); OB=B.channels(osum,deep)
OFF={"H1":0,"H2":10000,"H3":20000,"H4":30000}
def go(a):
    ps,h,j=a; os.environ['INFILL_PSAND']=str(ps)
    sc=build_scene(h,1000+j+OFF[h]); return ps,h,j,B.channels(B.forward_realization(sc,wells,101000+j),deep)
