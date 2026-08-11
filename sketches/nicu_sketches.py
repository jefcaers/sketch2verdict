# -*- coding: utf-8 -*-
"""Ni-Cu synthetic case — five intrusion-class hypothesis pages in sketching-style.
Classes from Barnes, Cruden, Arndt & Saumur (2016) Fig. 5A-E + Fig. 4."""
import numpy as np, sys
sys.path.insert(0,'/tmp/denmark')
import sketching_style as st
from sketching_style import Page, INK, RED, ASSUME
st.FONT_SCALE = 1.5   # larger, legible annotations

C=dict(country='#8a8272',gabbro='#487256',perid='#6a5a8f',massive='#a33434',
       matrix='#c96f5a',diss='#b0563c',cover='#c9b98a')

SB=dict(x0=250,x1=1010,y0=150,y1=600)   # section: x 0..4000 m, z 0..1500 m
def K2(x,z): return (SB['x0']+x/4000*(SB['x1']-SB['x0']), SB['y0']+z/1500*(SB['y1']-SB['y0']))
BB=(SB['x0'],SB['x1'],SB['y0'],SB['y1'])

def frame(pg,title,subtitle,src):
    pg.text(56,54,title,size=25,rot=-0.8)
    pg.text(56,84,subtitle,size=14.5,col="#6a5f4c",rot=-0.4)
    fr=[(SB['x0'],SB['y0']),(SB['x1'],SB['y0']),(SB['x1'],SB['y1']),(SB['x0'],SB['y1']),(SB['x0'],SB['y0'])]
    pg.stroke(fr,w=2.3)
    pg.text(SB['x0'],SB['y0']-10,"cross-section (synthetic domain 4 km × 1.5 km deep)",size=14,col="#6a5f4c")
    for z in (0,500,1000,1500):
        x,y=K2(0,z); pg.stroke([(x-5,y),(x,y)],w=1.5,amp=0.3); pg.text(x-9,y+4,f"{z}",size=11.5,anchor="end")
    pg.text(SB['x0']-11,SB['y0']-8,"m",size=12,anchor="end")
    pg.stroke([K2(120,1430),K2(620,1430)],w=2.2); pg.text(*K2(660,1440),"500 m",size=13)
    pg.text(SB['x1'],SB['y1']+20,f"after {src}",size=13,anchor="end",col="#6a5f4c")

def country(pg,dip=4):
    for z0 in (150,320,490,660,830,1000,1170,1340):
        pg.stroke([K2(x,z0+dip*(x/1000)) for x in np.linspace(0,4000,25)],w=1.1,col=C['country'],opac=0.6)
    pg.wash([K2(0,0),K2(4000,0),K2(4000,60),K2(0,60)],C['cover'],opac=0.25)
    pg.text(*K2(60,45),"cover",size=12,col='#8a7a4e')
    pg.text(*K2(3050,1300),"layered country rock",size=12.5,col=C['country'])

def shells(pg,cx,cz,scales,note_xy=None):
    """nested ore shells: (rx,rz) massive < matrix < disseminated, px radii."""
    th=np.linspace(0,2*np.pi,36)
    for (rx,rz),col,fill in ((scales[2],C['diss'],'dots'),(scales[1],C['matrix'],'wash'),(scales[0],C['massive'],'wash')):
        pts=[(cx+rx*np.cos(t),cz+rz*np.sin(t)) for t in th]
        if fill=='wash': pg.wash(pts,col,opac=0.5 if col==C['massive'] else 0.32)
        pg.stroke(pts+[pts[0]],w=1.8,col=col)
        if fill=='dots':
            pg.dots(lambda x,y,rx=rx,rz=rz:((x-cx)/rx)**2+((y-cz)/rz)**2<1,(cx-rx,cx+rx,cz-rz,cz+rz),60,col)
    if note_xy:
        pg.text(*note_xy,"massive ⊂ matrix ⊂ disseminated",size=12,col=C['massive'])

def sig(pg,lines):
    pg.text(56,660,"expected signatures (the Stage-0 question):",size=14.5,col='#3f5d8a')
    for i,ln in enumerate(lines): pg.text(70,688+i*24,ln,size=13.5,col='#3f5d8a')

def rel(pg,text_lines,y=150):
    pg.text(56,y,"the RELATION:",size=14.5)
    for i,ln in enumerate(text_lines): pg.text(56,y+26+i*22,ln,size=13.5)

# ---------- H1 chonolith sill (rev. A1: ore subordinate + contained) ----------
st.set_seed(50); pg=Page()
frame(pg,"H1 — chonolith SILL (Noril'sk / Nkomati type)","GABBRO SILL is the main body; subordinate massive sheet CONFORMABLE at its base","Barnes et al. 2016, Fig. 5A")
country(pg)
sill=[K2(600,520),K2(1400,470),K2(2600,450),K2(3400,500)]
sillb=[K2(3400,610),K2(2600,590),K2(1400,600),K2(600,640)]
pg.wash(sill+sillb,C['gabbro'],opac=0.38); pg.stroke(sill+sillb+[sill[0]],w=2.4,col=C['gabbro'])
pg.text(*K2(1200,510),"gabbro–norite sill (the dominant mass)",size=13,col='#2f5a3e')
# A1: massive sheet subordinate — central 0.35-0.6 of the footprint only
base=[K2(x,596+26*np.exp(-((x-2000)/450)**2)) for x in np.linspace(1400,2600,19)]
pg.wash(base+[K2(2600,592),K2(1400,596)],C['massive'],opac=0.55)
pg.stroke(base,w=2.4,col=C['massive'])
pg.text(*K2(1650,690),"massive sheet at BASE — subordinate, contained",size=13,col=C['massive'])
pg.arrow(*K2(1900,672),*K2(1980,612),col=C['massive'])
# A1: disseminated zone as a contained lens (not a full-width layer)
th=np.linspace(0,2*np.pi,32)
lensx,lensz=K2(2000,530); lrx,lrz=(2600-1400)/2*0.19*0.85,17
lens=[(lensx+lrx*np.cos(t),lensz+lrz*np.sin(t)) for t in th]
pg.stroke(lens+[lens[0]],w=1.6,col=C['diss'])
pg.dots(lambda x,y:((x-lensx)/lrx)**2+((y-lensz)/lrz)**2<1,(lensx-lrx,lensx+lrx,lensz-lrz,lensz+lrz),55,C['diss'])
pg.text(*K2(2680,470),"disseminated lens inside the sill",size=12,col=C['diss'])
rel(pg,["sulphide ACCUMULATES-AT sill BASE,","CONFORMABLE, CONTAINED-IN the sill"],150)
sig(pg,["gravity: elongate high, low relief · mag: ribbon","EM: flat plate conductor, smaller than the sill footprint"])
pg.text(56,620,"rev. A1 (2026-07-28): ore subordinate + contained",size=11,col=ASSUME)
pg.save("/tmp/denmark/nicu_sketch_H1.svg")

# ---------- H2 tubular chonolith (rev. A1: circular cylinder, ore body inside) ----------
st.set_seed(51); pg=Page()
frame(pg,"H2 — TUBULAR chonolith (Nebo–Babel / Limoeiro type)","tube ~ CIRCULAR CYLINDER; elongate massive ore body INSIDE, resting on the floor","Barnes et al. 2016, Fig. 5B")
country(pg)
th=np.linspace(0,2*np.pi,40)
cx,cz=K2(1500,650); rx,rz=120,104   # A1: near-circular cross-section
tube=[(cx+rx*np.cos(t),cz+rz*np.sin(t)) for t in th]
pg.wash(tube,C['gabbro'],opac=0.32); pg.stroke(tube+[tube[0]],w=2.3,col=C['gabbro'])
# A1: contained ore body at the floor (ellipse inside the circle)
ocx,ocz=cx,cz+rz*0.55; orx,orz=rx*0.42,rz*0.26
ore=[(ocx+orx*np.cos(t),ocz+orz*np.sin(t)) for t in th]
pg.wash(ore,C['massive'],opac=0.55); pg.stroke(ore+[ore[0]],w=2.2,col=C['massive'])
pg.text(cx,cz+rz+22,"massive ore body ON the floor, INSIDE the tube",size=12.5,col=C['massive'],anchor="middle")
pg.text(cx,cz-rz-12,"tube cross-section (~ circular)",size=12.5,col='#2f5a3e',anchor="middle")
# long view: cylinder with elongate ore body inside
lt=[K2(2100,600),K2(2800,580),K2(3500,615)]
lb=[K2(3500,755),K2(2800,745),K2(2100,750)]
pg.wash(lt+lb,C['gabbro'],opac=0.22); pg.stroke(lt+lb+[lt[0]],w=1.8,col=C['gabbro'],dash="7,5")
lore_t=[K2(x,712-8*np.exp(-((x-2650)/450)**2)) for x in np.linspace(2350,2950,11)]
lore_b=[K2(x,742) for x in np.linspace(2950,2350,11)]
pg.wash(lore_t+lore_b,C['massive'],opac=0.45); pg.stroke(lore_t+lore_b+[lore_t[0]],w=1.8,col=C['massive'])
pg.text(*K2(2450,530),"...continuous along strike, ore elongate within",size=12,col='#2f5a3e')
rel(pg,["sulphide ACCUMULATES-AT tube FLOOR;","an elongate body CONTAINED-IN the tube"],150)
sig(pg,["gravity: narrow LINEAR high · mag: pipe-like linear","EM: compact-to-ribbon conductor inside the tube trace"])
pg.text(56,620,"rev. A1 (2026-07-28): circular section, ore contained",size=11,col=ASSUME)
pg.save("/tmp/denmark/nicu_sketch_H2.svg")

# ---------- H3 blade dyke ----------
st.set_seed(52); pg=Page()
frame(pg,"H3 — BLADE-shaped dyke (Expo-Savannah type)","subvertical blade; ultramafic cumulates + massive sulphide in the basal KEEL","Barnes et al. 2016, Fig. 5C")
country(pg)
L=[K2(1900,80),K2(1870,500),K2(1885,900),K2(1920,1150)]
R=[K2(2040,80),K2(2065,500),K2(2050,900),K2(2010,1150)]
pg.wash(L+R[::-1],C['gabbro'],opac=0.30)
pg.stroke(L,w=2.3,col=C['gabbro']); pg.stroke(R,w=2.3,col=C['gabbro'])
pg.text(*K2(2110,300),"gabbro blade (thin!)",size=13,col='#2f5a3e')
keel=[K2(1920,1150),K2(1900,1290),K2(1965,1360),K2(2020,1280),K2(2010,1150)]
pg.wash(keel,C['perid'],opac=0.35); pg.stroke(keel+[keel[0]],w=2.0,col=C['perid'])
pg.text(*K2(2110,1240),"peridotite keel",size=12.5,col=C['perid'])
sk=[K2(1930,1300),K2(1920,1372),K2(1975,1408),K2(2010,1350),K2(2000,1295)]
pg.wash(sk,C['massive'],opac=0.6); pg.stroke(sk+[sk[0]],w=2.2,col=C['massive'])
pg.text(*K2(2110,1400),"massive sulphide + breccia in the KEEL",size=12.5,col=C['massive'])
rel(pg,["sulphide ACCUMULATES-AT the basal KEEL","of the blade — deep and small"],150)
sig(pg,["gravity: sharp narrow high, steep gradients · mag: strong linear","EM: DEEP small conductor — the depth-of-detection test"])
pg.save("/tmp/denmark/nicu_sketch_H3.svg")

# ---------- H4 tube-funnel ----------
st.set_seed(53); pg=Page()
frame(pg,"H4 — tube/FUNNEL transition (Eagle / Kalatongke type)","funnel widening upward; nested ore shells in the THROAT","Barnes et al. 2016, Fig. 5D,E")
country(pg)
fun=[K2(1300,180),K2(1650,700),K2(1800,1050),K2(2200,1050),K2(2350,700),K2(2700,180)]
pg.wash(fun,C['gabbro'],opac=0.32)
pg.stroke(fun[:3],w=2.3,col=C['gabbro']); pg.stroke(fun[3:],w=2.3,col=C['gabbro'])
pg.stroke([K2(1800,1050),K2(2200,1050)],w=2.3,col=C['gabbro'])
pg.text(*K2(2450,350),"funnel (gabbro–norite), widening upward",size=13,col='#2f5a3e')
# A1: nested shells in the LOWER FUNNEL, sized to stay inside the cone
cx,cz=K2(2000,850)
shells(pg,cx,cz,[(16,13),(27,22),(41,34)],note_xy=K2(2280,900))
pg.text(*K2(1300,1120),"nested ore shells CONTAINED-IN the lower funnel",size=12.5,col=C['massive'])
pg.arrow(*K2(1650,1100),*K2(1940,890),col=C['massive'])
rel(pg,["sulphide ACCUMULATES-AT the lower funnel;","shells massive ⊂ matrix ⊂ disseminated,","CONTAINED-IN the intrusion"],150)
sig(pg,["gravity: compact sub-circular high · mag: bullseye","EM: compact conductor inside the funnel outline"])
pg.text(56,614,"rev. A1 (2026-07-28): shells inside the cone",size=11,col=ASSUME)
pg.save("/tmp/denmark/nicu_sketch_H4.svg")

# ---------- H5 staircase dyke ----------
st.set_seed(54); pg=Page()
frame(pg,"H5 — STAIRCASE dyke (Voisey's Bay, Discovery Hill type)","dyke refracted through fractures/foliation; sulphide in the WIDENED gently-dipping JOG","Barnes et al. 2016, Fig. 4 (after Saumur et al. 2015)")
country(pg)
# foliation fabric (dipping fine lines)
for x0 in range(200,3900,240):
    pg.stroke([K2(x0,120),K2(x0+520,1450)],w=0.8,col='#9a917d',opac=0.5)
# staircase dyke: steep-jog-steep-jog
seg=[(1500,120),(1560,480),(2050,620),(2110,1000),(2600,1140),(2650,1450)]
for i in range(len(seg)-1):
    (xa,za),(xb,zb)=seg[i],seg[i+1]
    steep=abs(zb-za)>abs(xb-xa)*0.5
    wpx=7 if steep else 16
    a=np.arctan2(K2(xb,zb)[1]-K2(xa,za)[1],K2(xb,zb)[0]-K2(xa,za)[0])
    nx,ny=-np.sin(a),np.cos(a)
    A,Bp=K2(xa,za),K2(xb,zb)
    poly=[(A[0]+nx*wpx,A[1]+ny*wpx),(Bp[0]+nx*wpx,Bp[1]+ny*wpx),(Bp[0]-nx*wpx,Bp[1]-ny*wpx),(A[0]-nx*wpx,A[1]-ny*wpx)]
    pg.wash(poly,C['gabbro'],opac=0.35); pg.stroke(poly+[poly[0]],w=1.9,col=C['gabbro'])
pg.text(*K2(1250,300),"steep segments: thin",size=12.5,col='#2f5a3e')
# sulphide in the widened first jog
jx,jz=K2(1800,555)
jog=[(jx-70,jz-14),(jx+70,jz+8),(jx+64,jz+30),(jx-64,jz+10)]
pg.wash(jog,C['massive'],opac=0.55); pg.stroke(jog+[jog[0]],w=2.2,col=C['massive'])
for _ in range(14):
    x=jx+st.rng.uniform(-60,60); y=jz+st.rng.uniform(-8,24)
    pg.stroke([(x-3,y),(x+3,y-3)],w=1.0,col='#5a2a20',amp=0.3,opac=0.8)
pg.text(*K2(900,700),"massive sulphide + breccia",size=12.5,col=C['massive'])
pg.text(*K2(900,745),"in the WIDENED JOG",size=12.5,col=C['massive'])
pg.arrow(*K2(1350,690),*K2(1720,570),col=C['massive'])
pg.text(*K2(2700,900),"jogs widened 2–4× by",size=12,col=ASSUME)
pg.text(*K2(2700,940),"thermo-mechanical erosion",size=12,col=ASSUME)
rel(pg,["sulphide sits in the JOG — DECOUPLED","from the dyke trace at surface:","'drill the anomaly center' fails here"],150)
sig(pg,["gravity: compact high OFFSET from the dyke trace · mag: kinked linear","EM: offset compact conductor — the decoupling test"])
pg.save("/tmp/denmark/nicu_sketch_H5.svg")
print("5 Ni-Cu sketches written")
