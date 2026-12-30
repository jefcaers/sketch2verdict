# -*- coding: utf-8 -*-
"""Revised sketch pages (R1): same geometry and pen style as the submitted pages, larger labels,
labels placed clear of the drawing. Reuses the drawing functions of the three original scripts."""
import sys, numpy as np, subprocess, pathlib
SRC=pathlib.Path(sys.argv[1]); OUT=pathlib.Path(sys.argv[2])
sys.path.insert(0,str(SRC))
def load(f,stop):
    ns={}; t=(SRC/f).read_text(encoding='utf-8'); exec(compile(t[:t.index(stop)],f,'exec'),ns); return ns
def done(pg,name):
    p=OUT/f'{name}.svg'; pg.save(str(p))
    subprocess.run(['rsvg-convert','-f','pdf','-o',str(OUT/f'{name}.pdf'),str(p)],check=True)
    subprocess.run(['rsvg-convert','-f','png','-z','1.6','-o',str(OUT/f'{name}.png'),str(p)],check=True)
T=22   # label height in px on an 1120 px page: 9 pt at 6.5 in

# ------------------------------------------------------------------ Egebjerg
E=load('hand_sketches.py','# ================= H1 =================')
Page,M,PC,INK=E['Page'],E['M'],E['PENCIL'],E['INK']
E['MB'].update(x0=20,y0=78,x1=620,y1=578)
def ebase(title):
    pg=Page(1120,600); MB=E['MB']; pg.text(20,34,title,size=29,rot=0)
    pg.stroke([(MB['x0'],MB['y0']),(MB['x1'],MB['y0']),(MB['x1'],MB['y1']),(MB['x0'],MB['y1']),(MB['x0'],MB['y0'])],w=2.4)
    pg.text(MB['x0'],MB['y0']-12,"map",size=T,rot=0)
    E['SB']=dict(x0=745,y0=78,x1=1105,y1=390); return pg
def eframe(pg):
    MB=E['MB']; km=(MB['x1']-MB['x0'])/12
    pg.wash([(MB['x0']+6,MB['y1']-52),(MB['x0']+330,MB['y1']-52),(MB['x0']+330,MB['y1']-6),(MB['x0']+6,MB['y1']-6)],"#ffffff",opac=1,amp=0)
    sx,sy=MB['x0']+18,MB['y1']-20
    pg.stroke([(sx,sy),(sx+4*km,sy)],w=2.4)
    for k in (0,2,4): pg.stroke([(sx+k*km,sy-6),(sx+k*km,sy+6)],w=2,amp=.3)
    pg.text(sx+4*km+10,sy+8,"4 km",size=T,rot=0)
    pg.wash([(MB['x1']-58,MB['y0']+4),(MB['x1']-6,MB['y0']+4),(MB['x1']-6,MB['y0']+88),(MB['x1']-58,MB['y0']+88)],"#ffffff",opac=1,amp=0)
    pg.arrow(MB['x1']-32,MB['y0']+80,MB['x1']-32,MB['y0']+36); pg.text(MB['x1']-40,MB['y0']+30,"N",size=T,rot=0)
def corr(pg,cl,col,lab,at,hw=22,**k):
    E['corridor'](pg,cl,hw,PC[col],label=None,**k)
    if lab: labels.append((*M(*at),lab,PC[col]))
def flush(pg):
    for x,y,s,c in labels:
        pg.S.append(f'<circle cx="{x:.0f}" cy="{y-8:.0f}" r="17" fill="#fff"/>'); pg.text(x,y,s,size=T+2,anchor="middle",rot=0)
    labels.clear()
labels=[]
def esec(pg,vals,missing=None):
    SB=E['SB']; S2=E['S2']
    pg.stroke([(SB['x0'],SB['y0']),(SB['x1'],SB['y0']),(SB['x1'],SB['y1']),(SB['x0'],SB['y1']),(SB['x0'],SB['y0'])],w=2.2)
    pg.text(SB['x0'],SB['y0']-12,"cross-section, west to east",size=T,rot=0)
    for z in (0,-100,-200,-300):
        x,y=S2(0,z); pg.stroke([(x-6,y),(x,y)],w=1.6,amp=.3); pg.text(x-11,y+7,f"{z}",size=T-1,anchor="end",rot=0)
    pg.S.append(f'<g transform="translate({SB["x0"]-72},{(SB["y0"]+SB["y1"])/2+70}) rotate(-90)">'); pg.text(0,0,"elevation (m)",size=T,rot=0); pg.S.append('</g>')
    rng=E['rng']; ter=[(x,rng.uniform(30,42)) for x in np.linspace(0,12,25)]
    pg.stroke([S2(x,z) for x,z in ter],w=2.3); pg.stroke([S2(x,z-40) for x,z in ter],w=1.6,dash="8,6",opac=.8)
    for xc,hw,fl,col,lab in vals:
        if lab==missing:
            pg.stroke([S2(xc-hw,-12),S2(xc-hw*.5,fl),S2(xc+hw*.5,fl),S2(xc+hw,-12)],w=1.8,col=col,dash="6,6"); pg.text(*S2(xc,fl-45),"?",size=30,col=col,anchor="middle"); continue
        pg.stroke([S2(xc-hw,-10),S2(xc-hw*.55,fl*.9),S2(xc,fl),S2(xc+hw*.55,fl*.9),S2(xc+hw,-10)],w=2.2,col=col)
        pg.text(*S2(xc,fl-30),lab,size=T,anchor="middle",rot=0)
def enote(pg,lines):
    for i,l in enumerate(lines): pg.text(690,440+i*34,l,size=T+1,rot=0)
SW,G1,G2,G3,G4=[E[k] for k in ('SW','G1','G2','G3','G4')]
def net(pg,term=False,ghost=False):
    corr(pg,G1,'g1','g1',(2.62,8.2))
    if ghost:
        E['corridor'](pg,SW,22,PC['g1'],ghost=True)
        for x,y in ((1.35,2.85),(2.5,1.25)): pg.text(*M(x,y),"×",size=30,col=PC['g1'],anchor="middle")
    else: corr(pg,SW,'g1','g1',(2.35,1.45))
    corr(pg,G2,'g2','g2',(4.15,4.5))
    corr(pg,G3 if not term else [(11.5,7.6),(8.6,6.55),(6.6,5.95)],'g3','g3',(10.4,7.18))
    if term:
        ex,ey=M(6.6,5.95); pg.stroke([(ex-6,ey-22),(ex-1,ey),(ex+6,ey+24)],w=3.2)
        pg.text(*M(5.0,4.05),"g3 ends here",size=T,rot=0); pg.arrow(*M(6.3,4.5),*M(6.55,5.45))
    corr(pg,G4,'g4','g4',(8.55,3.4),hw=20)
    flush(pg); eframe(pg)
g=PC
SEC=[(3.1,.9,-120,g['g1'],"g1"),(5.6,.8,-70,g['g2'],"g2"),(8.2,.7,-95,g['g4'],"g4"),(10.6,.6,-55,g['g3'],"g3")]
DEEP=[(3.1,.9,-250,g['g1'],"g1"),(5.6,.8,-190,g['g2'],"g2"),(8.2,.7,-290,g['g4'],"g4"),(10.6,.6,-200,g['g3'],"g3")]
pg=ebase("H1: one generation")
for cl,at in (([(1.2,1.2),(5.2,4.6),(9.8,7.8)],(5.2,4.5)),([(2.8,.4),(6.8,3.6),(11.4,6.4)],(6.8,3.5)),([(.4,3.4),(4,6.4),(8.2,9.6)],(4,6.3))): corr(pg,cl,'g1','g1',at)
flush(pg); eframe(pg); esec(pg,[(2.6,.8,-90,g['g1'],"g1"),(5.9,.9,-120,g['g1'],"g1"),(9.3,.8,-75,g['g1'],"g1")])
enote(pg,["one erosional event","strict variant: one flow direction","weak variant: directions free"]); done(pg,'hyp_sketch_H1')
E['rng']=np.random.default_rng(21); pg=ebase("H2: four generations"); net(pg); esec(pg,SEC); enote(pg,["four events, g1 oldest, g4 youngest","a younger valley cuts an older fill"]); done(pg,'hyp_sketch_H2')
E['rng']=np.random.default_rng(22); pg=ebase("H3: southwestern segment absent"); net(pg,ghost=True); esec(pg,[(2.4,.7,-95,g['g1'],"sw")]+SEC[1:],missing="sw"); enote(pg,["same network as H2","mapped 'possible' segment (×) absent"]); done(pg,'hyp_sketch_H3')
E['rng']=np.random.default_rng(23); pg=ebase("H4: junction terminates"); net(pg,term=True); esec(pg,SEC); enote(pg,["same four generations as H2","g3 ends before it joins g2"]); done(pg,'hyp_sketch_H4')
E['rng']=np.random.default_rng(24); pg=ebase("H5: same network, deep incision"); net(pg); esec(pg,DEEP); enote(pg,["same map as H2","incision 180 to 320 m"]); done(pg,'hyp_sketch_H5')

# ------------------------------------------------------------------ Ni-Cu
t=(SRC/'nicu_sketches.py').read_text(encoding='utf-8').replace("sys.path.insert(0,'/tmp/denmark')","")
N={}; exec(compile(t[:t.index('# ---------- H1 chonolith')],'nicu','exec'),N)
st=N['st']; st.FONT_SCALE=1.0; K2,C,SB=N['K2'],N['C'],N['SB']; SB.update(x0=95,x1=1105,y0=78,y1=457)
GR,OR,PU='#2f5a3e',C['massive'],C['perid']
def nframe(seed,title):
    st.set_seed(seed); pg=st.Page(1120,570); pg.text(20,36,title,size=29,rot=0)
    for z0 in (150,490,830,1170): pg.stroke([K2(x,z0+4*x/1000) for x in np.linspace(0,4000,25)],w=1.1,col=C['country'],opac=.6)
    pg.stroke([(SB['x0'],SB['y0']),(SB['x1'],SB['y0']),(SB['x1'],SB['y1']),(SB['x0'],SB['y1']),(SB['x0'],SB['y0'])],w=2.3)
    for z in (0,500,1000,1500):
        x,y=K2(0,z); pg.stroke([(x-6,y),(x,y)],w=1.5,amp=.3); pg.text(x-10,y+7,f"{z}",size=T-1,anchor="end",rot=0)
    pg.text(4,66,"depth (m)",size=T-1,rot=0)
    pg.stroke([K2(100,1420),K2(600,1420)],w=2.4); pg.text(*K2(640,1445),"500 m",size=T,rot=0); return pg
def tx(pg,x,z,s,col,a="start"): 
    X,Y=K2(x,z); f=st._measure(T); w=f.getlength(s); x0=X if a=="start" else X-w/2 if a=="middle" else X-w
    pg.S.append(f'<rect x="{x0-4:.0f}" y="{Y-19:.0f}" width="{w+8:.0f}" height="26" fill="#fff"/>'); pg.text(X,Y,s,size=T,col=col,anchor=a,rot=0)
def rel(pg,*l):
    for i,s in enumerate(l): pg.text(95,496+i*32,s,size=T+1,rot=0)
def ell(cx,cz,rx,rz,n=40): return [K2(cx+rx*np.cos(q),cz+rz*np.sin(q)) for q in np.linspace(0,2*np.pi,n)]
def dots(pg,cx,cz,rx,rz,n,col):
    (a,b),(c,d)=K2(cx-rx,cz-rz),K2(cx+rx,cz+rz); pg.dots(lambda x,y:((x-(a+c)/2)/((c-a)/2))**2+((y-(b+d)/2)/((d-b)/2))**2<1,(a,c,b,d),n,col)
W="#ffffff"
pg=nframe(50,"H1: sill")
s=[K2(600,520),K2(1400,470),K2(2600,450),K2(3400,500),K2(3400,610),K2(2600,640),K2(1400,650),K2(600,640)]
pg.wash(s,W,opac=1); pg.stroke(s+[s[0]],w=2.6,col=C['gabbro']); pg.stroke(ell(2000,540,420,45),w=1.7,col=C['diss']); dots(pg,2000,540,420,45,70,C['diss'])
pg.stroke([K2(x,625+20*np.exp(-((x-2000)/450)**2)) for x in np.linspace(1400,2600,19)],w=4.5,col=OR)
tx(pg,700,400,"gabbro sill",GR); tx(pg,2100,340,"disseminated sulphide",C['diss']); pg.arrow(*K2(2300,360),*K2(2200,510),col=C['diss'])
tx(pg,2250,830,"massive sulphide sheet at the base",OR); pg.arrow(*K2(2350,755),*K2(2200,665),col=OR)
rel(pg,"sulphide ACCUMULATES-AT base; CONTAINED-IN sill","after Barnes et al. (2016), Fig. 5A"); done(pg,'nicu_sketch_H1')
pg=nframe(51,"H2: tube")
c=ell(1050,680,330,330); pg.wash(c,W,opac=1); pg.stroke(c,w=2.6,col=C['gabbro']); o=ell(1050,870,150,90); pg.stroke(o,w=2.6,col=OR)
b=[K2(1900,520),K2(3700,520),K2(3700,860),K2(1900,860)]; pg.wash(b,W,opac=1); pg.stroke(b+[b[0]],w=2.2,col=C['gabbro'],dash="8,6")
b=[K2(2300,760),K2(3300,760),K2(3300,830),K2(2300,830)]; pg.stroke(b+[b[0]],w=2.4,col=OR)
tx(pg,1050,280,"section across the tube",GR,"middle"); tx(pg,2800,430,"section along the tube",GR,"middle"); tx(pg,1050,1190,"massive sulphide on the floor",OR,"middle"); pg.arrow(*K2(1050,1105),*K2(1050,975),col=OR); tx(pg,2800,1010,"massive sulphide",OR,"middle")
rel(pg,"sulphide ACCUMULATES-AT floor; CONTAINED-IN tube","after Barnes et al. (2016), Fig. 5B"); done(pg,'nicu_sketch_H2')
pg=nframe(52,"H3: blade")
L=[K2(1900,80),K2(1870,500),K2(1885,900),K2(1920,1150)]; R=[K2(2040,80),K2(2065,500),K2(2050,900),K2(2010,1150)]
pg.wash(L+R[::-1],W,opac=1); pg.stroke(L,w=2.6,col=C['gabbro']); pg.stroke(R,w=2.6,col=C['gabbro'])
k=[K2(1920,1150),K2(1890,1270),K2(1965,1400),K2(2035,1270),K2(2010,1150)]; pg.wash(k,W,opac=1); pg.stroke(k+[k[0]],w=2.4,col=PU)
pg.stroke(ell(1965,1300,38,60),w=2.6,col=OR); pg.stroke(ell(1965,1300,15,25),w=3,col=OR)
tx(pg,2200,420,"thin gabbro blade",GR); tx(pg,2200,1130,"peridotite keel",PU); pg.arrow(*K2(2180,1110),*K2(2050,1190),col=PU); tx(pg,2200,1330,"massive sulphide in the keel",OR); pg.arrow(*K2(2180,1310),*K2(2020,1310),col=OR)
rel(pg,"sulphide ACCUMULATES-AT keel; CONTAINED-IN blade","after Barnes et al. (2016), Fig. 5C"); done(pg,'nicu_sketch_H3')
pg=nframe(53,"H4: funnel")
f=[K2(1300,180),K2(1650,700),K2(1800,1050),K2(2200,1050),K2(2350,700),K2(2700,180)]; pg.wash(f,W,opac=1); pg.stroke(f,w=2.6,col=C['gabbro'])
for rx,rz,col in ((205,130,C['diss']),(130,85,C['matrix']),(65,45,OR)): pg.stroke(ell(2000,860,rx,rz),w=2.2,col=col)
tx(pg,2720,330,"gabbro funnel",GR)
for z,s,col,x1 in ((700,"disseminated",C['diss'],2170),(860,"matrix",C['matrix'],2130),(1010,"massive sulphide",OR,2060)):
    tx(pg,2720,z,s,col); pg.arrow(*K2(2690,z-25),*K2(x1,820 if z==700 else 860 if z==860 else 885),col=col)
rel(pg,"sulphide ACCUMULATES-AT throat; shells CONTAINED-IN funnel","after Barnes et al. (2016), Fig. 5D, E"); done(pg,'nicu_sketch_H4')
pg=nframe(54,"H5: staircase")
for x0 in range(200,3500,330): pg.stroke([K2(x0,60),K2(x0+500,1380)],w=.8,col='#9a917d',opac=.45)
sg=[(1500,120),(1560,480),(2050,620),(2110,1000),(2600,1140),(2640,1400)]; polys=[]
for (xa,za),(xb,zb) in zip(sg,sg[1:]):
    A,B=np.array(K2(xa,za)),np.array(K2(xb,zb)); a=np.arctan2(*(B-A)[::-1]); n=np.array([-np.sin(a),np.cos(a)])*(7 if abs(zb-za)>abs(xb-xa)*.5 else 16)
    polys.append([tuple(A+n),tuple(B+n),tuple(B-n),tuple(A-n)])
for p in polys: pg.wash(p,W,opac=1); pg.stroke(p+[p[0]],w=2.2,col=C['gabbro'])
A,B=np.array(K2(1600,492)),np.array(K2(2010,608)); n=np.array([0,11]); q=[tuple(A-n),tuple(B-n),tuple(B+n),tuple(A+n)]; pg.wash(q,OR,opac=1); pg.stroke(q+[q[0]],w=3,col=OR)
tx(pg,1420,280,"thin steep segment",GR,"end"); tx(pg,1330,760,"massive sulphide in jog",OR,"end"); pg.arrow(*K2(1340,720),*K2(1690,570),col=OR); tx(pg,2350,860,"jog widened 2 to 4 times",GR); pg.arrow(*K2(2500,890),*K2(2400,1050),col=GR)
rel(pg,"sulphide ACCUMULATES-AT jog; CONTAINED-IN dyke","after Barnes et al. (2016), Fig. 4"); done(pg,'nicu_sketch_H5')

# ------------------------------------------------------------------ crater
X=load('crater_sketches.py','# ============ 1'); X['FONT_SCALE']=1.0
G,S,S2=X['GB'],X['SBx'],X['S2']; PB=X['PB']; COL=X['COL']
def cset(x0,x1,y0): G.update(x0=x0,x1=x1,y0=y0,y1=y0+55); S.update(x0=x0,x1=x1,y0=y0+75,y1=y0+345)
def lab(pg,x,z,s,col=INK,a="start",sz=T):
    X_,Y=S2(x,z); f=X['_measure'](sz); w=f.getlength(s); x0=X_ if a=="start" else X_-w/2 if a=="middle" else X_-w
    pg.S.append(f'<rect x="{x0-3:.0f}" y="{Y-sz+3:.0f}" width="{w+6:.0f}" height="{sz+4}" fill="#fff"/>'); pg.text(X_,Y,s,size=sz,col=col,anchor=a,rot=0)
def cstrata(pg):
    r=np.linspace(-60,60,25)
    pg.stroke([S2(x,1.5) for x in r],w=1.9); pg.stroke([S2(x,4.5) for x in r],w=1.9)
    for z in (2.3,3.1,3.9): pg.stroke([S2(x,z) for x in r],w=1.2,col=COL['target'],opac=.8)
    for _ in range(60):
        x=X['rng'].uniform(-58,58); z=X['rng'].uniform(4.75,5.85); px,py=S2(x,z)
        pg.stroke([(px-4,py),(px+4,py)],w=1,col=COL['base'],amp=.3,opac=.7); pg.stroke([(px,py-4),(px,py+4)],w=1,col=COL['base'],amp=.3,opac=.7)
def cframe(pg,ticks=True):
    pg.stroke([(S['x0'],S['y0']),(S['x1'],S['y0']),(S['x1'],S['y1']),(S['x0'],S['y1']),(S['x0'],S['y0'])],w=2.3)
    pg.stroke([(G['x0'],G['y1']),(G['x1'],G['y1'])],w=1.3,dash="7,6",opac=.7)
    if ticks:
        for z in (0,2,4,6):
            x,y=S2(-60,z); pg.stroke([(x-6,y),(x,y)],w=1.5,amp=.3); pg.text(x-10,y+7,f"{z}",size=T-1,anchor="end",rot=0)
def cplan(pg,cx,cy,k,rims):
    def circ(r,dash=None,col=INK,w=2.2): pg.stroke([(cx+r*k*np.cos(q),cy+r*k*np.sin(q)) for q in np.linspace(0,2*np.pi,72)],w=w,col=col,dash=dash)
    h=62*k; pg.stroke([(cx-h,cy-h),(cx+h,cy-h),(cx+h,cy+h),(cx-h,cy+h),(cx-h,cy-h)],w=2.3)
    for r,d,c in rims: circ(r,d,c)
    pg.stroke([(cx-h+14,cy+h-16),(cx-h+14+20*k,cy+h-16)],w=2.4); pg.text(cx-h+24+20*k,cy+h-9,"20 km",size=T if k<3.2 else 34,rot=0); return h
def bl(pg,x,y,s,col=INK,sz=T,a="middle"):
    f=X['_measure'](sz); w=f.getlength(s); x0=x if a=="start" else x-w/2 if a=="middle" else x-w
    pg.S.append(f'<rect x="{x0-3:.0f}" y="{y-sz+3:.0f}" width="{w+6:.0f}" height="{sz+4}" fill="#fff"/>'); pg.text(x,y,s,size=sz,col=col,anchor=a,rot=0)
def sect(pg,mode,curve=None,labels_=True):
    cstrata(pg); X['central_cone'](pg,mode); X['ring_lobes'](pg,label=False); cframe(pg)
    if labels_:
        lab(pg,-57,.95,"post-impact cover"); lab(pg,-57,3.45,"target"); lab(pg,29,2.15,"breccia ring",a="middle"); lab(pg,57,5.6,"crystalline basement",a="end")
# scene page
X['rng']=np.random.default_rng(30); pg=X['Page'](1120,470); cset(500,1105,45); sect(pg,'split')
X['gravity_curve'](pg,'high'); X['gravity_curve'](pg,'low',col="#8a5a3c")
pg.text(500,30,"gravity anomaly: two alternatives",size=T,rot=0); lab(pg,0,1.2,"A | B ?",a="middle",sz=T+2)
h=cplan(pg,225,235,3,[(12,None,INK),(24,None,INK),(34,None,INK),(41,"8,7",INK)])
pg.text(39,30,"map",size=T,rot=0); bl(pg,225,242,"center"); bl(pg,225,323,"breccia ring"); bl(pg,225,120,"rim")
pg.text(500,425,"section along the diameter: 120 km wide, 6 km deep",size=T,rot=0); done(pg,'crater_scene')
for nme,mode,kind in (('crater_A','A','high'),('crater_B','B','low'),('crater_thumb','split','high')):
    X['rng']=np.random.default_rng(31 if mode=='A' else 32); pg=X['Page'](700,440); cset(50,690,40); sect(pg,mode,labels_=False); X['gravity_curve'](pg,kind)
    if mode=='split': X['gravity_curve'](pg,'low',col='#8a5a3c')
    lab(pg,-57,.95,"cover",sz=30); lab(pg,-57,3.5,"target",sz=30); lab(pg,57,5.75,"basement",a="end",sz=30); lab(pg,33,2.1,"breccia ring",a="middle",sz=30)
    lab(pg,0,1.35,"dense uplift" if mode=='A' else "breccia column" if mode=='B' else "A or B?",a="middle",sz=30); pg.text(50,28,"gravity anomaly",size=30,rot=0); done(pg,nme)
X['rng']=np.random.default_rng(33); pg=X['Page'](470,470); B="#8a5a3c"; Gn="#3f6d4e"
cplan(pg,235,235,3.55,[(12,None,INK),(20,"7,5",B),(35,None,Gn),(60,"7,5",B)])
bl(pg,235,246,"center",sz=34); bl(pg,235,172,"40 km",B,34); bl(pg,235,121,"70 km",Gn,34); bl(pg,235,44,"120 km",B,34); done(pg,'crater_diam')
X['rng']=np.random.default_rng(34); pg=X['Page'](1120,470)
for x0,mode,ti in ((50,'t',"breccia column"),(610,'l',"low-density lens")):
    cset(x0,x0+495,70); cstrata(pg); X['central_cone'](pg,'A')
    if mode=='t':
        p=[S2(-4,1.5),S2(-3.4,4.4),S2(3.4,4.4),S2(4,1.5)]; pg.wash(p,"#fff",opac=1); pg.stroke(p+[p[0]],w=2); X['stipple'](pg,lambda x,y:abs(x-S2(0,0)[0])<13 and S2(0,1.6)[1]<y<S2(0,4.3)[1],90,COL['brec'])
    else:
        l=[S2(-11,1.5),S2(-8,2.4),S2(0,2.7),S2(8,2.4),S2(11,1.5)]; pg.wash(l,"#fff",opac=1); pg.stroke(l,w=2); X['stipple'](pg,lambda x,y:abs(x-S2(0,0)[0])<30 and S2(0,1.6)[1]<y<S2(0,2.5)[1],70,COL['brec'])
    X['ring_lobes'](pg,label=False); cframe(pg,ticks=False)
    xs=np.linspace(-60,60,80); gg=-6*np.exp(-(xs/26)**2)-5*np.exp(-((abs(xs)-29)/7)**2)+3*np.exp(-(xs/9)**2)
    pg.stroke([(G['x0']+(x+60)/120*(G['x1']-G['x0']),G['y1']-v*1.8-14) for x,v in zip(xs,gg)],w=2.4,col=COL['grav'])
    pg.text(x0,42,ti,size=38,rot=0); 
done(pg,'crater_pair')
