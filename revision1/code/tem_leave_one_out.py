
from multiprocessing import get_context
def job(a):
    h,j=a; sc=build_scene_staged(h,40000+j); rf=SV.draw_res(np.random.default_rng(9000+j))
    return h,j,{ln:one(sc,rf,ln) for ln in LN}
NB=500; t=time.time(); ens={h:[None]*NB for h in HYPS}
with get_context('fork').Pool(2) as p:
    for h,j,r in p.imap_unordered(job,[(h,j) for h in HYPS for j in range(NB)],chunksize=20): ens[h][j]=r
print('sim',time.time()-t)
import pickle; pickle.dump((obs,ens),open(W+'/perline.pkl','wb'))
COMB={'all':['a','b','c'],'drop a':['b','c'],'drop b':['a','c'],'drop c':['a','b']}
SETS={'3ch (frozen)':[0,1,2],'base+window':[0,1],'base+counts':[0,2],'base only':[0]}
def pack(d,ls): return (np.concatenate([d[l][0] for l in ls]),np.concatenate([d[l][1] for l in ls]).astype(float),np.array([d[l][2] for l in ls],float))
def Dmats(items):
    n=len(items);D=np.zeros((3,n,n))
    for a in range(n):
        for b in range(a+1,n):
            A,B=items[a],items[b]; v=(BM.emd(A[0],B[0]),BM.emd(A[1],B[1]),np.abs(A[2]-B[2]).mean()); D[:,a,b]=v;D[:,b,a]=v
    return D
def dj(a):
    h,c=a; return h,c,Dmats([pack(e,COMB[c]) for e in ens[h]]+[pack(obs,COMB[c])])
def verdict(D,idx,chs):
    ii=np.r_[idx,D.shape[1]-1]; n=len(idx); J=np.zeros((n+1,n+1))
    for k in chs:
        d=D[k][np.ix_(ii,ii)]; J+=d/(np.median(d[:n,:n][np.triu_indices(n,1)])+1e-9)
    r=BM.sd_od_from_D(J,n); return r['p_sd'],r['p_od']
rows=[]; DD={}
with get_context('fork').Pool(2) as p:
    for h,c,D in p.imap_unordered(dj,[(h,c) for c in COMB for h in HYPS]):
        DD[h,c]=D
        for s,chs in SETS.items():
            rows.append((s,c,h,*verdict(D,np.arange(100),chs),*verdict(D,np.arange(NB),chs),
                         [min(verdict(D,np.arange(k*100,k*100+100),chs))<.025 for k in range(5)]))
print('dist',time.time()-t)
import pandas as pd
R=pd.DataFrame(rows,columns=['set','lines','hyp','psd100','pod100','psd500','pod500','rej5']); R['nrej']=R.rej5.map(sum)
fro=json.load(open(W+'/build/stage1_tem.json'))['results']
for h in HYPS:
    q=R[(R.set=='3ch (frozen)')&(R.lines=='all')&(R.hyp==h)].iloc[0]; print(h,'repro',round(q.psd100,4),round(q.pod100,4),'frozen',round(fro[h]['p_sd'],4),round(fro[h]['p_od'],4))
R.drop(columns='rej5').to_csv('tem_leave_one_section_out.csv',index=False)
for s in SETS:
    print('\n',s); q=R[R.set==s]
    print(q.assign(m=[f'{a:.3f}/{b:.3f} ({n}/5)' for a,b,n in zip(q.psd500,q.pod500,q.nrej)]).pivot(index='hyp',columns='lines',values='m').to_string())
