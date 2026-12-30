
import os,sys,json,time,numpy as np,pandas as pd,shutil,subprocess
W=os.environ['CS_WORKDIR']+'/.cache/egeb'
os.makedirs(W+'/data',exist_ok=True); S='/home/claude/src/dk/'
for f in ('egebjerg_wells.csv','egebjerg_lith.csv'): shutil.copy(S+f,W+'/data/'+f)
shutil.copy(S+'confusion_empirical.json',W+'/build/'); 
src=open(S+'build_main.py').read().replace('/tmp/denmark/build','%s/build'%W).replace('/tmp/denmark/data','%s/data'%W)
import re; print(re.findall(r"open\(.*?\)|read_csv\(.*?\)",src)[:8]); print('HERE' in src)
open(os.environ['CS_WORKDIR']+'/bh_core.py','w').write(src)
job='''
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
'''
open(os.environ['CS_WORKDIR']+'/bh_mod.py','w').write(job)
sys.path.insert(0,os.environ['CS_WORKDIR']); import bh_mod as M
t=time.time(); M.go((.25,'H2',0)); print('one',time.time()-t,'wells',len(M.wells),'deep',M.deep.sum())
