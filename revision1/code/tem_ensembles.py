
import os,sys,json,time,shutil,numpy as np
W=os.environ['CS_WORKDIR']+'/.cache/egeb'; os.makedirs(W+'/build',exist_ok=True)
S='/home/claude/src/dk/'
for f in ['tem_section_verdict.py','build_main.py','staged_sampler.py','valley_sampler_v2.py','resistivity_prior.json','sections_features.json','sec_rho_a.npy','sec_rho_b.npy','sec_rho_c.npy','stage1_tem.json']:
    shutil.copy(S+f,W+'/build/'+f)
shutil.copy('/home/claude/src/repo/sketch2verdict-repo/cases/egebjerg/code/valley_sampler.py',W+'/build/valley_sampler.py')
os.environ['INFILL_PSAND']='0.25'; sys.path.insert(0,W+'/build')
import tem_section_verdict as SV, build_main as BM
from staged_sampler import build_scene_staged,HYPS
from valley_sampler import _polyline_dist
FEAT=SV.FEAT; LN=['a','b','c']
def runs(inc,north):
    sp=north[1]-north[0]; ml=max(int(300/sp),1); c=r=0
    for b in inc:
        if b: r+=1
        else:
            c+=r>=ml; r=0
    return c+(r>=ml)
def cnt_model(sc,ln):
    f=FEAT[ln];E=float(f['east']);n=np.array(f['north']);t=np.array(f['terrain'],float);g=np.isfinite(t)
    z=np.where(g,t,np.nan)-sc.pqd(np.full(len(n),E),n); b=z.copy()
    for v in sc.valleys:
        d=_polyline_dist(np.full(len(n),E),n,v['pts']); b=np.where(d<=v['hw'],np.minimum(b,z-v['depth']),b)
    return runs(g&(b<-20),n)
def cnt_obs(ln):
    f=FEAT[ln];n=np.array(f['north']);b=np.array(f['base'],float); return runs(np.isfinite(b)&(b<-20),n)
def one(sc,rf,ln):
    SV.LINES=[ln]; b,w=SV.model_channels(sc,rf); return (b,w,cnt_model(sc,ln))
obs={}
for ln in LN:
    SV.LINES=[ln]; b,w=SV.observed_channels(); obs[ln]=(b,w,cnt_obs(ln))
print({l:(len(o[0]),round(float(np.median(o[0])),1),round(float(np.percentile(o[0],10)),1),round(float((o[1]>0).mean()),3),int(o[2])) for l,o in obs.items()})
t=time.time(); one(build_scene_staged('H2',40000),SV.draw_res(np.random.default_rng(9000)),'a'); dt=time.time()-t
print('sec per line-scene',dt,'cpus',os.cpu_count())
