
import types,sys,json,time,numpy as np,pandas as pd
from PIL import Image
from scipy.stats import beta
D='/home/claude/src/dk/'; N_='/home/claude/src/ni/'
# --- AUC threshold sensitivity
rows=[]
def cnt(src,name,pairs):
    v=np.array(list(pairs.values())); rows.append(dict(case=src,data=name,n_pairs=len(v),**{f'>={t:.2f}':int((v>=t).sum()) for t in (.65,.70,.75,.80,.85,.90)},min=v.min().round(3)))
a=json.load(open(N_+'nicu_stage0_auc.json'))['auc']
for k in a: cnt('Ni-Cu',k,a[k]['pairs'])
e=json.load(open(D+'stage0_auc_main.json'))['auc']; cnt('Egebjerg','boreholes',e['B']); cnt('Egebjerg','TEM',e['T'])
print(pd.DataFrame(rows).to_string()); pd.DataFrame(rows).to_csv('auc_threshold_sensitivity.csv',index=False)
rot=json.load(open(N_+'nicu_rotation.json'))['runs']; C=['H1','H2','H3','H4','H5']
k=sum(r['falsified'][r['truth']] for r in rot); n=len(rot); w=sum(not r['falsified'][c] for r in rot for c in C if c!=r['truth'])
print('type-I',k,n,'CI',beta.ppf(.025,k,n-k+1).round(3),beta.ppf(.975,k+1,n-k).round(3),'type-II',w,'/',4*n,w/(4*n))
print(pd.DataFrame([[np.mean([not r['falsified'][c] for r in rot if r['truth']==t]) for c in C] for t in C],C,C))
# --- crater N=2000
class DS:
    def __init__(s,p):
        im=Image.open(p); s.a=np.array(im); t=im.tag_v2; sx,sy,_=t[33550]; tp=t[33922]
        s.transform=types.SimpleNamespace(a=sx,b=0.0,c=tp[3]-tp[0]*sx,d=0.0,e=-sy,f=tp[4]+tp[1]*sy); s.nodata=float(str(t[42113]).strip('\x00 ')) if 42113 in t else None
    def __enter__(s): return s
    def __exit__(s,*a): pass
    def read(s,i): return s.a
R=types.ModuleType('rasterio'); R.open=DS; sys.modules['rasterio']=R
S='/home/claude/src/cr/'
def load(f,cut):
    src=open(f).read().split(cut)[0].replace('/mnt/user-data/uploads/sketch2prior_falsification/',S); g={'__name__':'x'}; exec(compile(src,f,'exec'),g); return g
gt=load(S+'retest_v2.py','\nfig,ax='); gw=load(S+'retest_woodleigh_v2.py','\nfig,ax='); gd=load('/home/claude/src/repo/sketch2verdict-repo/cases/crater/code/woodleigh_diameter.py','\n# figure:')
np.random.seed(2000); M=2000; out=[]; keep={}
def blocks(g,P,o):
    v=g['sd_od'](P,o); b=[g['sd_od'](P[i:i+100],o) for i in range(0,M,100)]
    return dict(p_sd=v['p_sd'],p_od=v['p_od'],reject_share_N100=np.mean([min(x['p_sd'],x['p_od'])<.025 for x in b]))
for nm,g,P,o in [('Tookoonooka A',gt,gt['gen'](1,M),gt['prof']),('Tookoonooka B',gt,gt['gen'](2,M),gt['prof']),('Woodleigh uplift',gw,gw['gen'](2,M),gw['prof'])]:
    out.append(dict(case=nm,N=M,**blocks(g,P,o))); keep[nm]=P; print(out[-1],flush=True)
for f in gd['FAM']:
    P=gd['gen'](f,M)
    for rm in ('quad35','planar60'): out.append(dict(case=f'{f} {rm}',N=M,**blocks(gd,P,gd['results'][rm]['obs']))); print(out[-1],flush=True)
pd.DataFrame(out).to_csv('crater_pvalues_N2000.csv',index=False)
