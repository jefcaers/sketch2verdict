# -*- coding: utf-8 -*-
"""Ni-Cu class samplers (H1-H5, per nicu_prior_objects.json / NICU_PREREGISTRATION.md).
Each sampler returns anomalous cells only: dict(x,y,z,V,drho,dk,sig) numpy arrays.
x,y,z = cell centres (m, z positive down); V = cell volume (m^3);
drho = density contrast vs country 2.70 (g/cc); dk = susceptibility contrast (SI); sig = conductivity (S/m).
Fidelity: h = voxel size (50 prior / 25 truth). Ore bodies carry explicit volumes (sheets/ellipsoids)."""
import numpy as np

RHO_C=2.70
P=dict(gabbro=(2.95,0.05),perid=(3.20,0.06),massive=(4.40,0.15),matrix=(3.55,0.15),diss=(3.10,0.08))
KAP=dict(gabbro=(5e-3,5e-2),perid=(2e-2,1e-1),massive=(5e-2,5e-1),matrix=(2e-2,2e-1),diss=(1e-2,1e-1))
SIG=dict(massive=(1e3,1e5),matrix=(1e1,1e3),diss=(1e-1,1e1))

def _draw(rng,unit):
    m,s=P[unit]; rho=rng.normal(m,s)
    k=np.exp(rng.uniform(np.log(KAP[unit][0]),np.log(KAP[unit][1])))
    sg=np.exp(rng.uniform(np.log(SIG[unit][0]),np.log(SIG[unit][1]))) if unit in SIG else 1e-3
    return rho-RHO_C,k,sg

def _rot(u,v,az):
    a=np.deg2rad(az); return u*np.cos(a)-v*np.sin(a), u*np.sin(a)+v*np.cos(a)

def _grid(cx,cy,z0,z1,Lu,Lv,h,az):
    """meshgrid of cell centres in local (u,v) box rotated to world."""
    us=np.arange(-Lu/2+h/2,Lu/2,h); vs=np.arange(-Lv/2+h/2,Lv/2,h); zs=np.arange(z0+h/2,z1,h)
    U,Vv,Z=np.meshgrid(us,vs,zs,indexing='ij')
    X,Y=_rot(U,Vv,az); return U,Vv,Z,X+cx,Y+cy

def _pack(parts):
    out={k:np.concatenate([p[k] for p in parts]) for k in ('x','y','z','V','drho','dk','sig')}
    return out

def _cells(X,Y,Z,mask,h,props):
    drho,dk,sg=props
    n=int(mask.sum())
    return dict(x=X[mask],y=Y[mask],z=Z[mask],V=np.full(n,h**3),
                drho=np.full(n,drho),dk=np.full(n,dk),sig=np.full(n,sg))

def _sheet(xc,yc,zc,a,b,az,t,h,props,rng):
    """horizontal elliptical sheet, explicit thickness t (ore)."""
    us=np.arange(-a+h/2,a,h); vs=np.arange(-b+h/2,b,h)
    U,Vv=np.meshgrid(us,vs,indexing='ij')
    m=(U/a)**2+(Vv/b)**2<1
    X,Y=_rot(U[m],Vv[m],az)
    n=int(m.sum()); drho,dk,sg=props
    return dict(x=X+xc,y=Y+yc,z=np.full(n,zc),V=np.full(n,h*h*t),
                drho=np.full(n,drho),dk=np.full(n,dk),sig=np.full(n,sg))

def _ellip(xc,yc,zc,a,b,c,az,h,props):
    us=np.arange(-a+h/2,a,h); vs=np.arange(-b+h/2,b,h); ws=np.arange(-c+h/2,c,h)
    U,Vv,Wc=np.meshgrid(us,vs,ws,indexing='ij')
    m=(U/a)**2+(Vv/b)**2+(Wc/c)**2<1
    X,Y=_rot(U[m],Vv[m],az)
    n=int(m.sum()); drho,dk,sg=props
    return dict(x=X+xc,y=Y+yc,z=Wc[m]+zc,V=np.full(n,h**3),
                drho=np.full(n,drho),dk=np.full(n,dk),sig=np.full(n,sg))

def sample(cls,scene_seed,petro_seed,h=50.0):
    rng=np.random.default_rng(scene_seed); rp=np.random.default_rng(petro_seed)
    cx,cy=rng.uniform(1300,2700,2); az=rng.uniform(0,180)
    gb=_draw(rp,'gabbro'); ms=_draw(rp,'massive'); mx=_draw(rp,'matrix'); ds=_draw(rp,'diss'); pd=_draw(rp,'perid')
    parts=[]
    if cls=='H1':  # A1: chonolith sill; gabbro dominant, ore subordinate and CONTAINED
        L=rng.uniform(1500,3000); Wd=rng.uniform(400,900); T=rng.uniform(100,250); zt=rng.uniform(250,600)
        U,Vv,Z,X,Y=_grid(cx,cy,zt,zt+T,L,Wd,h,az)
        m=((U/(L/2))**2+(Vv/(Wd/2))**2)<1
        parts.append(_cells(X,Y,Z,m,h,gb))
        # massive sheet at base: subordinate body inside the sill footprint (was 0.8 of footprint)
        t=rng.uniform(10,25); f=rng.uniform(0.35,0.6)
        parts.append(_sheet(cx,cy,zt+T-2,L/2*f,Wd/2*f,az,t,h,ms,rng))
        # disseminated lens: contained ellipsoid in the sill interior (was a 1-layer sheet)
        parts.append(_ellip(cx,cy,zt+T*0.45,L/2*0.35,Wd/2*0.35,T*0.30,az,h,ds))
    elif cls=='H2':  # A1: tubular chonolith ~ circular cylinder; ore body INSIDE at floor
        L=rng.uniform(1500,3000); a=rng.uniform(150,350); b=a*rng.uniform(0.75,1.0); zc=rng.uniform(350,700)
        U,Vv,Z,X,Y=_grid(cx,cy,zc-b,zc+b,L,2*a,h,az)
        m=((Vv/a)**2+((Z-zc)/b)**2)<1
        parts.append(_cells(X,Y,Z,m,h,gb))
        # mineralised body: elongate ellipsoid resting on the tube floor, contained in the tube
        parts.append(_ellip(cx,cy,zc+b*0.60,L/2*rng.uniform(0.20,0.35),a*0.35,b*0.22,az,min(h,25),ms))
    elif cls=='H3':  # blade dyke, keel ore
        Ls=rng.uniform(800,2000); T=rng.uniform(50,150); zt=rng.uniform(80,200); Hg=rng.uniform(500,1200)
        zb=min(zt+Hg,1450)
        U,Vv,Z,X,Y=_grid(cx,cy,zt,zb,Ls,T,h,az)
        parts.append(_cells(X,Y,Z,np.ones_like(Z,bool),h,gb))
        # peridotite bottom 15%
        U2,V2,Z2,X2,Y2=_grid(cx,cy,zb-0.15*(zb-zt),zb,Ls*0.9,T,h,az)
        parts.append(_cells(X2,Y2,Z2,np.ones_like(Z2,bool),h,pd))
        parts.append(_ellip(cx,cy,zb+20,max(Ls*0.10,60),max(T*0.9,40),rng.uniform(25,60),az,min(h,25),ms))
    elif cls=='H4':  # funnel, nested shells at throat
        rt=rng.uniform(300,700); rth=rng.uniform(60,150); zt=rng.uniform(100,220); D=rng.uniform(400,900)
        zb=min(zt+D,1400)
        zs=np.arange(zt+h/2,zb,h)
        for z in zs:
            r=rt-(rt-rth)*((z-zt)/(zb-zt))
            us=np.arange(-r+h/2,r,h); U,Vv=np.meshgrid(us,us,indexing='ij')
            m=(U**2+Vv**2)<r**2
            X,Y=U[m]+cx,Vv[m]+cy; n=int(m.sum())
            parts.append(dict(x=X,y=Y,z=np.full(n,z),V=np.full(n,h**3),
                              drho=np.full(n,gb[0]),dk=np.full(n,gb[1]),sig=np.full(n,gb[2])))
        # A1: nested shells centred in the lower funnel, radii capped to stay INSIDE the cone
        zo=zb-0.30*(zb-zt)
        r_c=rt-(rt-rth)*((zo-zt)/(zb-zt))
        a=min(rng.uniform(30,60),0.35*r_c)
        parts.append(_ellip(cx,cy,zo,a*2.4,a*2.4,a*2.0,az,h,ds))
        parts.append(_ellip(cx,cy,zo,a*1.6,a*1.6,a*1.3,az,min(h,25),mx))
        parts.append(_ellip(cx,cy,zo,a,a,a*0.8,az,min(h,25),ms))
    elif cls=='H5':  # staircase dyke, ore in widened jog (laterally offset)
        T=rng.uniform(30,80); seg=[]
        z0=rng.uniform(60,120); run=rng.uniform(200,500)  # lateral run of each jog
        zs=[z0, z0+rng.uniform(250,400)]; zs.append(zs[1]+rng.uniform(60,120))   # jog1 z-range
        zs.append(zs[2]+rng.uniform(250,400)); zs.append(zs[3]+rng.uniform(60,120)); zs.append(min(zs[4]+rng.uniform(250,400),1420))
        u_off=[0,0,run,run,2*run,2*run]
        Ls=rng.uniform(600,1200)  # strike length (into page)
        wid=rng.uniform(2,4)
        for i in range(5):
            za,zb_=zs[i],zs[i+1]
            steep=(i%2==0)
            uc=(u_off[i]+u_off[i+1])/2
            du=abs(u_off[i+1]-u_off[i])
            Lu=T if steep else du+T
            Th=T if steep else T*wid       # jogs widened
            if steep:
                U,Vv,Z,X,Y=_grid(cx,cy,za,zb_,Ls,T,h,az)  # v=thickness, u=strike
                X,Y=_rot(np.full_like(U,uc),Vv,az); X+=cx; Y+=cy  # place at lateral offset uc PERP to strike
                # rebuild: local coords: strike=U dir; offset uc along perp (v)
                U2,V2,Z2=np.meshgrid(np.arange(-Ls/2+h/2,Ls/2,h),np.arange(-T/2+h/2,T/2,h),np.arange(za+h/2,zb_,h),indexing='ij')
                Xw,Yw=_rot(U2,V2+uc,az)
                parts.append(_cells(Xw+cx,Yw+cy,Z2,np.ones_like(Z2,bool),h,gb))
            else:
                U2,V2,Z2=np.meshgrid(np.arange(-Ls/2+h/2,Ls/2,h),np.arange(uc-du/2-T,uc+du/2+T,h),np.arange(za+h/2,zb_,h),indexing='ij')
                m=np.abs(Z2-(za+ (V2-(uc-du/2))/(du+1e-9)*(zb_-za)))<T*wid/2
                Xw,Yw=_rot(U2,V2,az)
                parts.append(_cells(Xw+cx,Yw+cy,Z2,m,h,gb))
                if i==1:  # ore in FIRST jog
                    zj=(za+zb_)/2
                    xo,yo=_rot(np.array([0.0]),np.array([uc]),az)
                    parts.append(_ellip(cx+xo[0],cy+yo[0],zj,du*0.28+40,max(T*wid*0.40,25),max(T*wid*0.30,22),az,min(h,25),ms))
                    parts.append(_ellip(cx+xo[0],cy+yo[0],zj,du*0.40+55,max(T*wid*0.60,38),max(T*wid*0.45,32),az,min(h,25),mx))
    out=_pack(parts)
    keep=(out['z']>10)&(out['z']<1490)
    return {k:v[keep] for k,v in out.items()}

CLASSES=['H1','H2','H3','H4','H5']
if __name__=='__main__':
    for c in CLASSES:
        s=sample(c,60000,61000,h=50)
        print(c,'cells',len(s['x']),'| ore cells(sig>1)',int((s['sig']>1).sum()),
              '| mass Mt %.1f'%((s['drho']*1000*s['V']).sum()/1e9))
