
import os,sys,time,numpy as np,pandas as pd,shutil,pickle
from multiprocessing import get_context
C=os.environ['CS_WORKDIR']; W=C+'/.cache/egeb'
shutil.move(C+'/bh_core.py',W+'/build/bh_core.py'); sys.path.insert(0,C); import bh_mod as M
B=M.B
def D3(items):
    n=len(items); D=np.zeros((3,n,n))
    for a in range(n):
        for b in range(a+1,n):
            A,X=items[a],items[b]; v=(np.abs(A['hit'].astype(float)-X['hit']).mean(),B.emd(A['dtb'],X['dtb']),B.emd(A['motif'].astype(float),X['motif'].astype(float))); D[:,a,b]=v; D[:,b,a]=v
    return D
def ver(D,ii):
    ii=np.r_[ii,D.shape[1]-1]; n=len(ii)-1; J=0
    for k in range(3):
        d=D[k][np.ix_(ii,ii)]; J=J+d/(np.median(d[:n,:n][np.triu_indices(n,1)])+1e-9)
    r=B.sd_od_from_D(J,n); return r['p_sd'],r['p_od']
if __name__=='__main__':
    NB=480; t=time.time(); M.go((.25,'H2',0)); print('one',time.time()-t,len(M.wells),M.deep.sum(),flush=True)
    E={(p,h):[None]*NB for p in (.15,.25,.40) for h in M.OFF}
    with get_context('spawn').Pool(2) as P:
        for p,h,j,c in P.imap_unordered(M.go,[(p,h,j) for p in (.25,.15,.40) for h in M.OFF for j in range(NB)],chunksize=10): E[p,h][j]=c
    print('sim',time.time()-t,flush=True); rows=[]
    for (p,h),L in E.items():
        D=D3(L+[M.OB]); f=ver(D,np.arange(120)); g=ver(D,np.arange(NB)); s=sum(min(ver(D,np.arange(k*120,k*120+120)))<.025 for k in range(4))
        rows.append((p,h,*f,*g,s)); print([round(x,3) if isinstance(x,float) else x for x in rows[-1]],flush=True)
    pd.DataFrame(rows,columns=['psand','hyp','psd120','pod120','psd480','pod480','n_reject_of4']).to_csv('borehole_stability.csv',index=False)
