import re
from lib import *
s=pd.read_pickle(os.path.join(HERE,"sga_small.pkl"))
rows=[]
for l in open(os.path.join(GIV,"SPARC_Lelli2016c.mrt")):
    p=l.split()
    if len(p)>=18 and re.match(r'^[A-Z]',p[0]) and p[1].isdigit(): rows.append((p[0],float(p[2]),float(p[5]),float(p[7]),int(p[17])))
sp=pd.DataFrame(rows,columns=['galaxy','D','inc','L36','Q'])
names=set(s.galaxy)
miss=[g for g in sp.galaxy if g not in names]; print(miss)
nn={re.sub(r'[^A-Z0-9]','',str(g).upper()):g for g in s.galaxy}
def norm(g):
    g=g.upper(); g=re.sub(r'-G','-',g); g=re.sub(r'[^A-Z0-9]','',g); return g
al={}
for g in miss:
    k=norm(g)
    if k in nn: al[g]=nn[k]
    elif g.startswith('ESO') and k.replace('G','') in nn: al[g]=nn[k.replace('G','')]
print(al)
sp['g2']=sp.galaxy.replace(al)
m=sp.merge(s,left_on='g2',right_on='galaxy'); print(len(m))
def fit(cor,clip,sub=None,p=True):
    rm=m.r_mag_sb26.where(m.r_mag_sb26>0)-2.165*m.ebv*cor; gm=m.g_mag_sb26.where(m.g_mag_sb26>0)-3.214*m.ebv*cor
    y=np.log10(m.L36*1e9/m.D**2)-0.4*(22.5-rm); x=gm-rm-0.6
    ok=np.isfinite(y)&np.isfinite(x)
    n0=ok.sum()
    for i in range(30):
        A=np.c_[np.ones(ok.sum()),x[ok]]; c=np.linalg.lstsq(A,y[ok],rcond=None)[0]; r=y-c[0]-c[1]*x; sd=r[ok].std(); n=(r.abs()<clip*sd)
        if (n==ok).all(): break
        ok=n
    print(cor,clip,f"c0 {c[0]:.4f} c1 {c[1]:.4f} sd {sd:.4f} used {ok.sum()} of {n0}")
for cor in(0,1):
    for clip in (2.5,3): fit(cor,clip)
print('MAD clips')
from itertools import product
def fit2(cor,clip,kr,kg,mode):
    rm=m.r_mag_sb26.where(m.r_mag_sb26>0)-kr*m.ebv*cor; gm=m.g_mag_sb26.where(m.g_mag_sb26>0)-kg*m.ebv*cor
    if mode=='mix':
        rm=rm.fillna(22.5-2.5*np.log10(m.flux_r)-kr*m.ebv*cor); gm=gm.fillna(22.5-2.5*np.log10(m.flux_g)-kg*m.ebv*cor)
    y=np.log10(m.L36*1e9/m.D**2)-0.4*(22.5-rm); x=gm-rm-0.6
    ok=np.isfinite(y)&np.isfinite(x); fin=ok.copy(); n0=ok.sum()
    for i in range(50):
        A=np.c_[np.ones(ok.sum()),x[ok]]; c=np.linalg.lstsq(A,y[ok],rcond=None)[0]; r=y-c[0]-c[1]*x
        sd=1.4826*np.median(np.abs(r[ok]-np.median(r[ok]))); sd0=r[ok].std(); n=fin&(r.abs()<clip*sd)
        if (n==ok).all(): break
        ok=n
    print(mode,cor,clip,kr,f"c0 {c[0]:.4f} c1 {c[1]:.4f} mad {sd:.4f} sd {sd0:.4f} used {ok.sum()} of {n0}")
for mode,cor,clip in product(('sb','mix'),(0,1),(3,3.5,4)): fit2(cor,clip,2.165,3.214,mode)
fit2(1,3,2.285,3.303,'sb')
fit2(1,3.5,2.285,3.303,'sb')
b=m[~((m.g_mag_sb26>0)&(m.r_mag_sb26>0))][['galaxy_x','galaxy_y','D','ebv','flux_r','r_mag_sb26','g_mag_sb26','d26']]; print(b.to_string())
