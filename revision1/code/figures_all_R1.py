
import os
try:  # load Claude Science's figure helpers
    exec(open(os.environ["CS_PLUGINS"] + "/claude-science/skills/sci-core-figure-style/kernel.py", "rb").read())
except (KeyError, OSError):
    print("figure helpers not loaded")
    apply_figure_style = set_frame = panel_letter = goodness_arrow = check_figure = render_check = panel_crops = lambda *a, **k: {}
import sys,json,types,numpy as np,pandas as pd,matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle,FancyBboxPatch,Patch
from PIL import Image
SRC='/home/claude/src/'; W=6.5; FS=(11,10,9); os.makedirs('figures_rev',exist_ok=True)
INK='#1a1a1a';MUT='#5a5a5a';ACC='#8c4a2f';BLUE='#2c5f8a';LB='#b9cfe0';GRN='#3f6b4d';ORA='#a9762a'
SEQ=LinearSegmentedColormap.from_list('s',['#f4f7fa','#cfe0ec','#9dc0d8','#6699bd','#3b6f9b','#1d4666'])
def done(fig,n):
    p=f'figures_rev/{n}.pdf'; fig.savefig(p); print('##',n); check_figure(fig,p,final_width_in=6.5,min_pt=8,pictures=False)
    fig.savefig(os.environ['CS_WORKDIR']+f'/.cache/{n}.png',dpi=110); plt.close(fig)
apply_figure_style(sizes=FS)
def crop(p,b,pw=1120,ph=840):
    im=Image.open(p).convert('RGB'); sx,sy=im.width/pw,im.height/ph; return im.crop((int(b[0]*sx),int(b[1]*sy),int(b[2]*sx),int(b[3]*sy)))
def sk(n): return Image.open(SRC+'sketch_re/out/'+n+'.png').convert('RGB')
def show(ax,im): ax.imshow(np.asarray(im)); ax.set_xticks([]);ax.set_yticks([]); set_frame(ax,'boxed'); [s.set_edgecolor('#b9b9b9') for s in ax.spines.values()]
# real crater ensembles
class DS:
    def __init__(s,p):
        im=Image.open(p); s.a=np.array(im); t=im.tag_v2; sx,sy,_=t[33550]; tp=t[33922]
        s.transform=types.SimpleNamespace(a=sx,b=0.0,c=tp[3]-tp[0]*sx,d=0.0,e=-sy,f=tp[4]+tp[1]*sy); s.nodata=float(str(t[42113]).strip('\x00 '))
    def __enter__(s): return s
    def __exit__(s,*a): pass
    def read(s,i): return s.a
R=types.ModuleType('rasterio'); R.open=DS; sys.modules['rasterio']=R
S=SRC+'cr/'; src=open(S+'retest_v2.py').read().split('\nfig,ax=')[0].replace('/mnt/user-data/uploads/sketch2prior_falsification/',S)
g={'__name__':'x'}; exec(compile(src,'retest','exec'),g)
np.random.seed(2000); pA=g['gen'](1,300); pB=g['gen'](2,300); st=g['stations']; ob=g['prof']; vA=g['sd_od'](pA,ob); vB=g['sd_od'](pB,ob)
print('N=300 A',vA['p_sd'],vA['p_od'],'B',vB['p_sd'],vB['p_od'])
def cloud(ax,P,c,lab): 
    lo,m,hi=np.percentile(P,[2.5,50,97.5],0); ax.fill_between(st,lo,hi,color=c,alpha=.25,lw=0); ax.plot(st,m,color=c,lw=1.6,label=lab)
# --- Fig 1
fig=plt.figure(figsize=(W,8.6)); gs=fig.add_gridspec(5,2,height_ratios=[1,1,1,1,.55],hspace=.8,wspace=.3,left=.1,right=.985,top=.965,bottom=.012)
A=[fig.add_subplot(gs[i//2,i%2]) for i in range(8)]
T=['1. Sketch (Sec. 2.2)','2. Schema (Sec. 2.2)','3. Object prior (Sec. 2.3)','4. Gravity forward (Sec. 2.4)','5. Predictive ensembles (Sec. 2.5)','6. Stage 0: screen','7. Stage 1: falsify','8. Stage 2: certificate']
show(A[0],sk('crater_thumb').crop((10,8,1120,640)))
A[1].axis('off'); 
for i,(t,c) in enumerate([('objects: cover, target, basement,',INK),('  breccia ring, center',INK),('relation: contained-in',INK),('open question, central zone:',ACC),('  A uplift, 2.67 g/cm³, P = 0.5',ACC),('  B breccia, 2.32 g/cm³, P = 0.5',ACC),('geologist signs off',MUT)]): A[1].text(0,.99-.155*i,t,fontsize=9,color=c,va='top',transform=A[1].transAxes)
rg=np.random.default_rng(7)
for k in range(6): A[2].axvspan(*(lambda r:(r-5,r+5))(rg.uniform(25,33)),ymin=.42,ymax=.62,color=BLUE,alpha=.12,lw=0)
for k in range(6):
    ur=rg.uniform(10,14); ap=rg.uniform(1.2,2.2); bz=rg.normal(4.5,.3); A[2].plot([0,1,ur,45],[ap,ap,bz,bz],color=ACC,lw=1)
    c=rg.uniform(1,2); A[2].plot([0,45],[c,c],color=MUT,lw=.7)
A[2].set_ylim(6,0);A[2].set_xlim(0,45);A[2].set_xlabel('radius (km)');A[2].set_ylabel('depth (km)')
A[2].text(44,.85,'cover base',fontsize=9,color=MUT,ha='right'); A[2].text(9,3.3,'breccia ring',fontsize=9,color=BLUE); A[2].text(12,5.75,'basement, central zone',fontsize=9,color=ACC)
A[3].plot(st,pA[0],color=ACC,label='A uplift');A[3].plot(st,pB[0],'--',color=BLUE,label='B breccia');A[3].legend(loc='upper right');A[3].set_ylabel('mGal');A[3].set_xlabel('radius (km)')
cloud(A[4],pA,ACC,'A');cloud(A[4],pB,BLUE,'B');A[4].set_ylabel('mGal');A[4].set_xlabel('radius (km)');A[4].legend(loc='lower right',ncols=2)
f=lambda P:P[:,:3].mean(1)-P[:,10:16].mean(1); fa,fb=f(pA),f(pB); b=np.linspace(min(fa.min(),fb.min()),max(fa.max(),fb.max()),30)
A[5].hist(fb,b,color=BLUE,alpha=.75,label='B');A[5].hist(fa,b,color=ACC,alpha=.75,label='A',hatch='///',edgecolor='white',lw=0);A[5].legend();A[5].set_xlabel('center minus annulus (mGal)');A[5].set_ylabel('count')
auc=(fa[:,None]>fb[None]).mean(); print('AUC crater centre feature',max(auc,1-auc))
for v,c,m,l in ((vA,ACC,'o','A'),(vB,BLUE,'^','B')):
    A[6].scatter(v['SDp'],v['ODp'],s=7,color=c,alpha=.35,marker=m,lw=0,label=l); A[6].scatter([v['SDo']],[v['ODo']],marker='*',s=130,color=c,edgecolor=INK,zorder=5,label=f'data vs {l}')
A[6].set_xlabel('score distance');A[6].set_ylabel('orth. distance');A[6].legend(fontsize=9,ncols=2,loc='upper right',handletextpad=.1,columnspacing=.5,markerscale=.9,labelspacing=.2,borderpad=0);A[6].margins(.06);A[6].set_ylim(top=95)
show(A[7],sk('crater_pair').crop((60,85,1770,660)))
for a,t in zip(A,T): a.set_title(t,fontsize=11,fontweight='bold')
ax=fig.add_subplot(gs[4,:]);ax.axis('off');ax.set_xlim(0,3);ax.set_ylim(0,1)
for i,(n,c,fc,t) in enumerate([('Falsified',ACC,'#f4e3dc','A at Tookoonooka'),('Survives',GRN,'#e3eee6','B at Tookoonooka'),('Undecidable',ORA,'#f6ecd8','column versus lens')]):
    ax.add_patch(FancyBboxPatch((i+.06,.1),.88,.8,boxstyle='round,pad=0.02',fc=fc,ec=c,lw=1.3)); ax.text(i+.5,.66,n,ha='center',va='center',fontweight='bold',color=c,fontsize=11);ax.text(i+.5,.3,t,ha='center',va='center',fontsize=10)
done(fig,'fig01_workflow')
# --- Fig 2
fig,a=plt.subplots(2,1,figsize=(W,5.0),gridspec_kw=dict(height_ratios=[1.6,1],hspace=.16)); show(a[0],sk('crater_scene').crop((10,8,1792,705)));a[0].set_title('Sketch')
a[1].set_xticks([]);a[1].set_yticks([]);set_frame(a[1],'boxed');a[1].set_facecolor('#f7f7f7');a[1].set_title('Extracted schema')
for i,(k,t,c) in enumerate([('objects','cover, target, basement, breccia ring, center',INK),('relation','CONTAINED-IN (central zone, crater)',INK),('open','central zone = ELICITED ALTERNATIVE',ACC),('','A: uplift, density 2.67 g/cm³, probability 0.5',ACC),('','B: breccia, density 2.32 g/cm³, probability 0.5',ACC),('provenance','ring and rim annotated; center open',MUT)]):
    a[1].text(.02,.92-.155*i,k,transform=a[1].transAxes,va='top',fontsize=11,color=c,fontweight='bold');a[1].text(.24,.92-.155*i,t,transform=a[1].transAxes,va='top',fontsize=11,color=c)
done(fig,'fig02_sketch_to_schema')
# --- Fig 3
fig,a=plt.subplots(2,2,figsize=(W,5.2),gridspec_kw=dict(hspace=.3,wspace=.12,height_ratios=[1,.95]))
show(a[0,0],sk('crater_A').crop((10,8,1120,640)));show(a[0,1],sk('crater_B').crop((10,8,1120,640)))
a[0,0].set_title('  A: dense uplift');a[0,1].set_title('  B: breccia column')
for x,P,c in ((a[1,0],pA,ACC),(a[1,1],pB,BLUE)): 
    cloud(x,P,c,'prior median, 95% range');x.plot(st,ob,'o',ms=3.5,color=INK,label='observed');x.set_xlabel('radius (km)');x.set_ylim(-42,36);x.legend(loc='upper right');x.margins(x=.02)
a[1,0].set_ylabel('residual gravity\nanomaly (mGal)');a[1,1].set_yticklabels([])
for x,l in zip(a.ravel(),'abcd'): panel_letter(x,l,dx=-.06 if l in 'ac' else -.05)
done(fig,'fig03_crater_verdicts')
# --- Fig 4
fig,a=plt.subplots(1,2,figsize=(W,2.35),gridspec_kw=dict(width_ratios=[.4,1],wspace=.08));show(a[0],sk('crater_diam'));show(a[1],sk('crater_pair').crop((60,10,1770,660)));a[0].set_title('  Rim diameters');a[1].set_title('  Two models, one gravity anomaly')
panel_letter(a[0],'a',dx=-.1);panel_letter(a[1],'b',dx=-.04);done(fig,'fig04_diameter_certificate')
# --- Fig 5 setting
w=pd.read_csv(SRC+'dk/egebjerg_wells.csv',low_memory=False);t=pd.read_csv(SRC+'dk/skytem_pos.csv');print('wells',len(w),'tem rows',len(t),'unique',t['position'].nunique())
fig,ax=plt.subplots(figsize=(W,5.3));ax.scatter(t.xutm/1e3,t.yutm/1e3,s=1.2,c='#9fb7cb',lw=0,rasterized=True,label=f'SkyTEM soundings (n = {len(t):,})');ax.scatter(w.x/1e3,w.y/1e3,s=5,c=BLUE,marker='^',lw=0,rasterized=True,label=f'Jupiter boreholes (n = {len(w):,})')
for E,l in ((554.8,'a'),(555.6,'b'),(557.2,'c')): ax.plot([E,E],[6194,6204],color=ACC,lw=1.6);ax.text(E,6205.75,l,ha='center',color=ACC,fontweight='bold',bbox=dict(fc='white',ec='none',pad=1))
ax.plot([],[],color=ACC,lw=1.6,label='TEM sections a, b, c');ax.set_ylim(6191.3,6206.7);ax.set_aspect('equal');ax.set_xlabel('UTM easting (km)');ax.set_ylabel('UTM northing (km)');ax.legend(loc='upper center',bbox_to_anchor=(.5,-.13),ncols=2,markerscale=3);done(fig,'fig05_egebjerg_setting')
# --- drillhole
F={'till':('Clayey till','#a9865b',25,60),'sand':('Meltwater sand and gravel','#ecd67e',60,200),'mica':('Miocene mica clay','#5f8f86',8,30),'preq':('Palaeogene plastic clay','#5b6f93',6,16)}
L=[(0,3,'till'),(3,6,'sand'),(6,9,'till'),(9,15,'sand'),(15,18,'till'),(18,24,'sand'),(24,27,'till'),(27,33,'mica'),(33,120,'preq')]
fig,(a1,a2)=plt.subplots(1,2,figsize=(W,3.9),sharey=True,gridspec_kw=dict(wspace=.08,width_ratios=[.6,1]))
z,r=[],[]
for t0,b0,k in L:
    a1.add_patch(Rectangle((0,t0),1,b0-t0,fc=F[k][1],ec='white',lw=.4));a2.fill_betweenx([t0,b0],F[k][2],F[k][3],color=F[k][1],alpha=.6,lw=0);gm=(F[k][2]*F[k][3])**.5;z+=[t0,b0];r+=[gm,gm]
a1.set_xlim(0,1);a1.set_ylim(120,0);a1.set_xticks([]);a1.set_ylabel('depth below surface (m)');a1.set_title('Logged lithology');a2.plot(r,z,color=INK,lw=1.5);a2.set_xscale('log');a2.set_xlim(5,300);a2.set_xticks([10,30,100],['10','30','100']);a2.minorticks_off();a2.set_xlabel('resistivity (Ω m)');a2.set_title('Implied resistivity')
fig.legend(handles=[Patch(fc=v[1],label=v[0]) for v in F.values()],loc='lower center',ncols=2,bbox_to_anchor=(.5,-.15));done(fig,'fig_egebjerg_drillhole')
# --- Ni-Cu
sys.path.insert(0,SRC+'ni');import nicu_samplers as NS,nicu_forwards as NF
CL=['H1','H2','H3','H4','H5'];LB5=['H1 sill','H2 tube','H3 blade','H4 funnel','H5 staircase'];N=SRC+'ni/'
def mat(ax,M,lab,thr=None,fmt='{:.2f}',dark=.8,yl=True,vmin=.5):
    im=ax.imshow(M,vmin=vmin,vmax=1,cmap=SEQ);n=len(M);set_frame(ax,'boxed')
    for i in range(n):
        for j in range(n):
            if np.isnan(M[i,j]): ax.add_patch(Rectangle((j-.5,i-.5),1,1,fc='#ececec',lw=0));continue
            ax.text(j,i,fmt.format(M[i,j]),ha='center',va='center',fontsize=9,color='white' if M[i,j]>dark else INK)
            if thr and M[i,j]<thr: ax.add_patch(Rectangle((j-.47,i-.47),.94,.94,fill=False,ec=ACC,lw=1.6))
    ax.set_xticks(range(n),lab,rotation=40,ha='right');ax.set_yticks(range(n),lab if yl else ['']*n);ax.tick_params(length=0);return im
d=json.load(open(N+'nicu_stage0_auc.json'))['auc'];fig,a=plt.subplots(2,2,figsize=(W,6.6),layout='constrained')
for k,(x,s,n) in enumerate(zip(a.ravel(),['GRAV','MAG','EM','JOINT'],['Gravity','Magnetics','Electromagnetics','Joint'])):
    im=mat(x,np.array([[np.nan if v is None else v for v in r] for r in d[s]['matrix']],float),LB5,.7,yl=k%2==0);x.set_title(n)
    if k<2:x.set_xticklabels(['']*5)
    panel_letter(x,'abcd'[k],dx=-.1,dy=1.01)
fig.colorbar(im,ax=a,shrink=.5,label='cross-validated AUC');done(fig,'fig12_stage0_matrix')
v=json.load(open(N+'nicu_stage1_verdicts.json'))['verdicts'];rot=json.load(open(N+'nicu_rotation.json'))['runs']
fig,(x1,x2)=plt.subplots(1,2,figsize=(W,3.7),layout='constrained',gridspec_kw=dict(width_ratios=[1,1.15]));x=np.arange(5)
sd=[v[c]['p_sd'] for c in CL];od=[v[c]['p_od'] for c in CL];x1.plot(x-.12,sd,'o',color=BLUE,ms=7,label='score');x1.plot(x+.12,od,'^',color=ACC,ms=7,mfc='white',label='orthogonal');x1.axhline(.025,color=INK,ls='--',lw=1);x1.set_yscale('log');x1.set_ylim(.005,1.3);x1.set_yticks([.01,.025,.1,1],['0.01','0.025','0.1','1']);x1.minorticks_off();x1.set_xticks(x,LB5,rotation=40,ha='right');x1.set_ylabel('empirical p-value');x1.margins(x=.08);x1.legend(loc='lower center',bbox_to_anchor=(.5,1),ncols=2,handletextpad=.1)
M=np.array([[np.mean([not r['falsified'][c] for r in rot if r['truth']==t]) for c in CL] for t in CL]);im=mat(x2,M,LB5,fmt='{:.1f}',dark=.55,vmin=0)
for i in range(5):x2.add_patch(Rectangle((i-.47,i-.47),.94,.94,fill=False,ec=ACC,lw=1.8))
x2.set_xlabel('hypothesis tested');x2.set_ylabel('true class');fig.colorbar(im,ax=x2,shrink=.7,label='fraction surviving');panel_letter(x1,'a',dx=-.3);panel_letter(x2,'b',dx=-.35);done(fig,'fig13_stage1_rotation')
# Fig 11
s=NS.sample('H5',777,778,h=25.0);go,mo,eo=NF.add_noise(NF.grav(s),NF.tmi(s),NF.em(s),np.random.default_rng(90777))
fo=NF.features(go,mo,eo);X=np.load(N+'nicu_stage1_features.npz',allow_pickle=True)['X'];print('obs features',np.round(fo,2))
fig=plt.figure(figsize=(W,6.6));gs=fig.add_gridspec(3,4,width_ratios=[1.25,1,1,1],wspace=.45,hspace=.3,left=.03,right=.95,top=.93,bottom=.08);from mpl_toolkits.mplot3d import Axes3D
for r,(c,ci,nm) in enumerate([('H2',1,'H2 tube'),('H4',3,'H4 funnel'),('H5',4,'H5 staircase')]):
    s=NS.sample(c,70000+1000*ci,71000+1000*ci,h=50.0);gg,mm,ee=NF.add_noise(NF.grav(s),NF.tmi(s),NF.em(s),np.random.default_rng(72000+1000*ci))
    a3=fig.add_subplot(gs[r,0],projection='3d');o=s['sig']>1;q=np.random.default_rng(7);h=q.choice(np.flatnonzero(~o),min(900,(~o).sum()),False);oo=q.choice(np.flatnonzero(o),min(700,o.sum()),False)
    a3.scatter(s['x'][h]/1e3,s['y'][h]/1e3,s['z'][h]/1e3,s=3,c='#8fa6ba',alpha=.4,lw=0,rasterized=True);a3.scatter(s['x'][oo]/1e3,s['y'][oo]/1e3,s['z'][oo]/1e3,s=7,c=ACC,lw=0,rasterized=True)
    a3.set_xlim(0,4);a3.set_ylim(0,4);a3.set_zlim(1.5,0);a3.set_box_aspect((1,1,.6),zoom=1.12);a3.set_xticks([0,2,4],['']*3);a3.set_yticks([0,2,4],['']*3);a3.set_zticks([0,.75,1.5],['']*3);a3.view_init(22,-58);a3.grid(False);a3.set_title(nm,fontsize=11,fontweight='bold',y=1.0)
    for k,(Z,O,cm,u,tt) in enumerate([(gg,go,SEQ,'mGal','Gravity'),(mm,mo,'RdBu_r','nT','Magnetics'),(ee,eo,'PuOr_r','arb.','EM')]):
        ax=fig.add_subplot(gs[r,k+1]);vm=np.abs(Z).max();im=ax.imshow(Z.T,origin='lower',extent=[0,4,0,4],cmap=cm,**(dict(vmin=-vm,vmax=vm) if k else {}));ax.contour(np.linspace(0,4,O.shape[0]),np.linspace(0,4,O.shape[1]),O.T,levels=np.linspace(O.min(),O.max(),6)[2:-1],colors=INK,linewidths=.9,linestyles='--');set_frame(ax,'boxed');ax.set_xticks([0,2,4]);ax.set_yticks([0,2,4])
        if k:ax.set_yticklabels([])
        cb=fig.colorbar(im,ax=ax,orientation='horizontal',pad=.36,shrink=.95,aspect=12);cb.locator=plt.MaxNLocator(3);cb.update_ticks();cb.ax.set_title(u,fontsize=9,pad=1,loc='right') if False else cb.set_label(u,fontsize=9,labelpad=0)
        if r==0:ax.set_title(tt)
        
        if k==0:ax.set_ylabel('northing (km)',labelpad=1)
        ax.set_xlabel('easting (km)' if r==2 else '',labelpad=1)
done(fig,'fig11_priors_in_the_flesh')


# ================= new figures
# --- TEM comparison
W0=os.environ['CS_WORKDIR']+'/.cache/egeb'; os.environ['INFILL_PSAND']='0.25'; sys.path.insert(0,W0+'/build')
import tem_section_verdict as SV; from staged_sampler import build_scene_staged; from scipy.ndimage import gaussian_filter1d; from matplotlib.colors import LogNorm
from valley_sampler import _polyline_dist
fa=SV.FEAT['a'];nn=np.array(fa['north']);km=(nn-6194000)/1e3;ter=np.array(fa['terrain'],float);elo=np.array(fa['_elev'],float);rho=np.load(W0+'/build/sec_rho_a.npy');bo=np.array(fa['base'],float)
ze=np.arange(60,-262.5,-5.0)
def sec(j):
    sc=build_scene_staged('H2',40000+j);rf=SV.draw_res(np.random.default_rng(9000+j));G=np.full((len(ze),len(nn)),np.nan);B=np.full(len(nn),np.nan)
    for i,(n,zt) in enumerate(zip(nn,ter)):
        if not np.isfinite(zt): continue
        q=rf[sc.facies_column(554800.,n,zt,zt+300.,dz=5.)];q=10**gaussian_filter1d(np.log10(q),5.);e=zt-(np.arange(len(q))+.5)*5
        G[:,i]=np.interp(-ze,-e,q,left=np.nan,right=np.nan)
    n=nn;g=np.isfinite(ter);z=np.where(g,ter,np.nan)-sc.pqd(np.full(len(n),554800.),n);b=z.copy()
    for v in sc.valleys:
        d=_polyline_dist(np.full(len(n),554800.),n,v['pts']);b=np.where(d<=v['hw'],np.minimum(b,z-v['depth']),b)
    return G,b
def segs(b):
    inc=np.isfinite(b)&(b<-20);ml=max(int(300/(nn[1]-nn[0])),1);o=[];st0=None
    for i,q in enumerate(np.r_[inc,False]):
        if q and st0 is None: st0=i
        if not q and st0 is not None:
            if i-st0>=ml:o.append((st0,i-1))
            st0=None
    return o
fig,a=plt.subplots(4,1,figsize=(W,8.2),layout='constrained',gridspec_kw=dict(height_ratios=[1,1,1,.85]));cm=plt.get_cmap('Spectral_r').copy();cm.set_bad('#e9e9e9')
for x,(G,e,b,t) in zip(a,[(rho,elo,bo,'Observed, line a')]+[(*(lambda q:(q[0],ze,q[1]))(sec(j)),f'H2 prior, realization {j+1}') for j in (0,1)]):
    im=x.pcolormesh(km,e,G,cmap=cm,norm=LogNorm(3,300),shading='nearest',rasterized=True);p=segs(b);print(t,'valleys',len(p));x.plot(km,b,color=INK,lw=1.3)
    for i0,i1 in p: x.plot([km[i0],km[i1]],[-238,-238],color='#b0207a',lw=4,solid_capstyle='butt')
    x.axhline(0,color=INK,lw=.7,ls=':');x.set_ylim(-255,65);x.set_xlim(0,10);x.set_ylabel('elevation (m)');x.set_title('  '+t+f': {len(p)} valley'+'s'*(len(p)!=1)+' counted')
a[0].set_xticklabels([]);a[1].set_xticklabels([]);a[2].set_xlabel('distance north along the line (km)');fig.colorbar(im,ax=a[:3],shrink=.6,label='resistivity (Ω m)',ticks=[3,10,30,100,300],format='%d')
x=a[3]
for i,(k,v) in enumerate(F.items()):
    x.barh(i,v[3]-v[2],left=v[2],color=v[1],ec=INK,lw=.7,height=.6);x.text(v[3]*1.08,i,f'{v[2]} to {v[3]}',va='center',fontsize=9)
x.set_yticks(range(4),[v[0] for v in F.values()]);x.set_xscale('log');x.set_xlim(4,400);x.set_xticks([5,10,30,100,300],['5','10','30','100','300']);x.minorticks_off();x.invert_yaxis();x.set_xlabel('resistivity (Ω m)');x.set_title('  Prior resistivity range per facies')
for x,l in zip(a,'abcd'): panel_letter(x,l,dx=-.05,dy=1.03)
done(fig,'fig_egebjerg_tem_compare')
# --- borehole
B=pd.read_csv('borehole_stability.csv');fig,a=plt.subplots(1,4,figsize=(W,2.9),sharey=True,layout='constrained')
for x,h,t in zip(a,['H1','H2','H3','H4'],['one\ngeneration','four\ngenerations','SW segment\nabsent','junction\nterminates']):
    q=B[B.hyp==h];p1=q[['psd120','pod120']].min(axis=1);p2=q[['psd480','pod480']].min(axis=1);x.axhline(.025,color=INK,ls='--',lw=1);x.plot(range(3),p1,'o:',mfc='white',color=ACC,ms=7,lw=1,label='N = 120');x.plot(range(3),p2,'s-',color=BLUE,ms=6,lw=1.3,label='N = 480');x.set_yscale('log');x.set_ylim(.004,.4);x.set_yticks([.005,.01,.025,.1,.3],['0.005','0.01','0.025','0.1','0.3']);x.minorticks_off();x.set_xticks(range(3),['.15','.25','.40']);x.margins(x=.12);x.set_title(f'{h}: {t}',fontsize=10)
a[0].set_ylabel('smaller p-value');fig.supxlabel('sand fraction of the valley fill',fontsize=11);hd,lb=a[0].get_legend_handles_labels();fig.legend(hd,lb,loc='outside upper center',ncols=2);done(fig,'figX_egebjerg_falsification')
# --- staged
HY=['H1s','H1w','H2','H3','H4','H5'];HL=['H1 strict','H1 weak','H2','H3','H4','H5'];d=json.load(open(SRC+'dk/stage0_auc_main.json'))['auc'];C=json.load(open(SRC+'dk/stage2_certificate.json'))
fig=plt.figure(figsize=(W,6.3),layout='constrained');gs=fig.add_gridspec(2,2,height_ratios=[1.25,1]);
for k,(s,t) in enumerate((('B','Boreholes'),('T','Airborne TEM'))):
    x=fig.add_subplot(gs[0,k]);M=np.full((6,6),np.nan)
    for p,vv in d[s].items(): i,j=[HY.index(q) for q in p.split('|')];M[i,j]=M[j,i]=vv
    im=mat(x,M,HL,.7,yl=k==0);x.set_title(' '+t);panel_letter(x,'ab'[k],dx=-.07,dy=1.01)
    if k==0: x0=x
    else: fig.colorbar(im,ax=[x0,x],shrink=.75,label='cross-validated AUC')
x=fig.add_subplot(gs[1,:]);N1={'H1w|H2':'H1 weak, H2','H2|H3':'H2, H3','H3|H4':'H3, H4','H2|H5':'H2, H5','H1s|H2':'H1 strict, H2'}
for i,(p,n) in enumerate(N1.items()):
    for off,s,c,m,l in ((-.13,'boreholes',BLUE,'s','boreholes'),(.13,'tem',ACC,'o','airborne TEM')):
        q=C[p][s];x.plot(q[1:],[i+off]*2,color=c,lw=2);x.plot(q[0],i+off,m,color=c,ms=6,label=l if i==0 else None)
x.axvline(.7,color=INK,ls='--',lw=1);x.text(.703,-.62,'threshold 0.70',fontsize=9,va='center');x.set_yticks(range(5),N1.values());x.set_ylim(4.5,-.9);x.set_xlim(.48,.92);x.set_xlabel('cross-validated AUC, 95% interval');x.legend(loc='upper left',bbox_to_anchor=(.68,.62));x.set_title('  Stage 2 records');panel_letter(x,'c',dx=-.035);done(fig,'fig09_egebjerg_staged')
# --- leave one out
R=pd.read_csv('tem_leave_one_section_out.csv');R=R[R.set=='base+counts'];R['m']=R[['psd500','pod500']].min(axis=1);M=R.pivot(index='hyp',columns='lines',values='m').loc[HY,['all','drop a','drop b','drop c']].values
fig,x=plt.subplots(figsize=(W*.8,3.6),layout='constrained');im=x.imshow(np.log10(M),cmap=SEQ.reversed(),vmin=-2.8,vmax=-.8,aspect='auto');set_frame(x,'boxed')
for i in range(6):
    for j in range(4):
        x.text(j,i,f'{M[i,j]:.3f}',ha='center',va='center',fontsize=10,color='white' if np.log10(M[i,j])<-1.9 else INK)
        if M[i,j]<.025:x.add_patch(Rectangle((j-.47,i-.45),.94,.9,fill=False,ec=ACC,lw=2.2))
x.set_yticks(range(6),['H1 strict: one generation, one azimuth','H1 weak: one generation','H2: four generations','H3: SW segment absent','H4: junction terminates','H5: deep incision']);x.set_xticks(range(4),['a, b, c','b, c','a, c','a, b']);x.set_xlabel('TEM sections used');x.tick_params(length=0);cb=fig.colorbar(im,ax=x,ticks=np.log10([.002,.01,.025,.1]),label='smaller p-value');cb.ax.set_yticklabels(['0.002','0.01','0.025','0.1']);done(fig,'fig_leave_one_section_out')
