from core import *

import glob,os
from scipy.special import ellipk,ellipe,i0e,i1e,k0e,k1e
from scipy.spatial import cKDTree
c=299792.458
# ------- SPARC
rows=[]
with open(GIV+'SPARC_Lelli2016c.mrt') as fh:
    L=fh.readlines(); st=[i for i,l in enumerate(L) if l.startswith('----')][-1]+1
    for l in L[st:]:
        t=l.split()
        if len(t)<18: continue
        rows.append(dict(name=t[0],T=int(t[1]),D=float(t[2]),fD=int(t[4]),inc=float(t[5]),einc=float(t[6]),L=float(t[7]),MHI=float(t[13]),RHI=float(t[14]),Q=int(t[17])))
sp=pd.DataFrame(rows); print('SPARC rows',len(sp))
o=[]
for _,g in sp.iterrows():
    p=GIV+'sparc_data/%s_rotmod.dat'%g['name']
    if not os.path.exists(p): continue
    d=np.atleast_2d(np.loadtxt(p)); R=d[:,0]; e=d[-1]
    Lb=np.trapz(d[:,7]*2*np.pi*R*1e6,R)/1e9 if len(R)>1 else 0; Lb=min(Lb,g.L)
    ms=np.log10((.5*(g.L-Lb)+.7*Lb)*1e9); mg=np.log10(1.33*g.MHI*1e9)
    vs=.5*e[4]*abs(e[4])+.7*e[5]*abs(e[5]); vg=e[3]*abs(e[3])
    o.append(dict(name=g['name'],set='S',ms=ms,mg=mg,r=e[0],v=e[1],ev=e[2],vs=vs,vg=vg,inc=g.inc,Q=g.Q,D=g.D))
S=pd.DataFrame(o); S=S[(S.Q<=2)&(S.inc>=40)&(S.inc<=80)]; print('SPARC kept',len(S))
# ------- Apertif
def rd(f):
    l=[x.rstrip('\n').split('\t') for x in open(GIV+f) if not x.startswith('#') and x.strip()]
    d=pd.DataFrame(l[3:],columns=l[0]).apply(lambda q:q.str.strip()); 
    for k in d:
        if k not in('AWES','AName1','AName2','overview'): d[k]=pd.to_numeric(d[k],errors='coerce')
    return d
ga,ki,de=rd('galaxies.tsv'),rd('kinem.tsv'),rd('density.tsv'); print('Apertif',len(ga))
s=pd.read_pickle('sga.pkl'); s=s[(s.g_mag_sb26>0)&(s.r_mag_sb26>0)].reset_index(drop=True)
g0=s.g_mag_sb26-3.214*s.ebv; r0=s.r_mag_sb26-2.165*s.ebv; gr=g0-r0; s['lr']=3.4215195257945465+(22.5-r0)/2.5+.7547362145700331*(gr-.6); s['gr']=gr
def xyz(ra,dec):
    r,d=np.radians(ra),np.radians(dec); return np.c_[np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)]
T=cKDTree(xyz(s.ra,s.dec))
def expdisc_v2(M,Rd,R):
    y=R/2/Rd; return 2*G*M/Rd*y*y*(i0e(y)*k0e(y)-i1e(y)*k1e(y))
def thin_v2(rad,sig,R,h=.3):
    # rings from linear interpolation of the profile; field in the plane at distance h from it (softened)
    a=np.linspace(0,rad[-1]*1.0,1500)[1:]; da=a[1]-a[0]; sg=np.interp(a,rad,sig)
    M=2*np.pi*a*da*sg*1e6; k2=4*a*R/((a+R)**2+h*h); k2=np.clip(k2,0,1-1e-12)
    K=ellipk(k2);E=ellipe(k2)
    # dPhi/dR of a ring
    pre=G*M/(np.pi*R)/np.sqrt((a+R)**2+h*h)
    F=pre*(K+(R*R-a*a-h*h)/((a-R)**2+h*h)*E)
    return R*F.sum()
A=[]
for _,g in ga.iterrows():
    if g.AccepFlag not in(1,2) or g.Inter==1: continue
    k=ki[ki.AWES==g.AWES]; d=de[de.AWES==g.AWES]
    if len(k)<3 or not np.isfinite(g['Dcf4-1']) : continue
    D=[g['Dcf4-1'],g['Dcf4-2'],g['Dcf4-3']]; 
    if any(np.isfinite(q) and abs(np.log10(q/D[0]))>.1 for q in D[1:]): continue
    p=xyz(np.array([g.RAJ2000]),np.array([g.DEJ2000]))[0]; j=np.array(T.query_ball_point(p,np.radians(6/60.)),int)
    if len(j)==0: continue
    sep=np.degrees(np.sqrt(((T.data[j]-p)**2).sum(1)))*60; ok=(sep<np.maximum(20/60.,s.d26.values[j]/4)); zz=s.z_leda.values[j]
    ok&=(np.abs(zz*c-g.Vsyskin)<600)
    if not ok.any(): continue
    j=j[ok][np.argmin(sep[ok])]; a=s.iloc[j]
    e=k.iloc[-1]; R=e['rad-kpc']; ms=a.lr+2*np.log10(D[0])+np.log10(.5); mhi=g.MHI*1e9
    Rd=.5324*a.r_sma50*D[0]*1e3/206265.
    rr=d['rad-kpc'].values; sg=np.clip(d.SigmaHI.values,0,None)
    if len(rr)<2: continue
    # total of the profile put on the listed mass; profile carried on by its last slope to 1.5 of its last ring
    rr2=np.r_[0,rr,rr[-1]+(rr[-1]-rr[-2])]; sg2=np.r_[sg[0],sg,0]
    aa=np.linspace(0,rr2[-1],2000); Mp=np.trapz(2*np.pi*aa*np.interp(aa,rr2,sg2)*1e6,aa)
    vg=thin_v2(rr2,sg2*1.33,R)
    q=.2; inop=np.degrees(np.arccos(np.sqrt(np.clip((a.ba**2-q*q)/(1-q*q),0,1))))
    A.append(dict(name=g.AWES,set='A',ms=ms,mg=np.log10(1.33*mhi),r=R,v=e.Vcirc,ev=e.e_Vcirc,vs=expdisc_v2(10**ms,Rd,R),vg=vg,inc=g.IncKin,inop=inop,D=D[0],eD=g['e_Dcf4-1'],Mp=np.log10(Mp/mhi),flag=g.AccepFlag,RHI=g.DHI/2,nr=len(k),ra=g.RAJ2000,dec=g.DEJ2000,cz=g.Vsyskin))
A=pd.DataFrame(A); print('Apertif usable',len(A),'tilt 40-80',((A.inc>=40)&(A.inc<=80)).sum()); B=A[(A.inc>=50)&(A.inc<=75)&(np.abs(A.inc-A.inop)<=10)]; print('Apertif cut (DSC1 77)',len(B))
A1=A[(A.inc>=40)&(A.inc<=80)]
for nme,d in(('S',S),('A40-80',A1),('A77',B)):
    pg=G*10**d.mg/d.r; ps=G*10**d.ms/d.r
    print(nme,'gas V2 over point',np.median(d.vg/pg),'stars',np.median(d.vs/ps),'ring/RHI',np.median(d.r/rhi(d.mg-L3)), 'profile/total', np.median(d.Mp) if 'Mp' in d else '')
A.to_pickle('apertif.pkl'); S.to_pickle('sparc.pkl')
def resid(d,ft,ds=0,dg=0): 
    b=np.maximum(d.vs*10**ds+d.vg*10**dg,.05*G*(10**d.ms+10**d.mg)/d.r); return np.log10(d.v)-.5*np.log10(law_v2(b.values,d.r.values,ft))
def shrink(d,es,eg):
    X=np.c_[d.ms,d.mg]; C=np.cov(X.T); E=np.diag([es**2,eg**2]); mu=X.mean(0); return X-(X-mu)@np.linalg.inv(C)@E
def rbeta(d,ft,es=0.,eg=.0,ds=0,dg=0,edges=np.arange(7.5,11.76,.25),perset=False,drop=None):
    out=[]
    M=np.concatenate([shrink(q,es,eg) for _,q in d.groupby('set')]) ; dd=pd.concat([q for _,q in d.groupby('set')])
    d2=dd.copy(); d2['vs']=dd.vs*10**(M[:,0]-dd.ms); d2['vg']=dd.vg*10**(M[:,1]-dd.mg); d2['ms']=M[:,0]; d2['mg']=M[:,1]
    y=resid(d2,ft,ds,dg).values; ms=M[:,0]+ds; mg=M[:,1]+dg; mt=np.log10(10**ms+10**mg); x=mg-ms-usual(np.clip(mt,8,None))
    D,k=design(mt,x,edges)
    if perset: D=np.c_[(dd.set=='S').values.astype(float),D]
    return D,y,mt,x
def fit(D,y,n=400,seed=3):
    b,r,w,sc=huber(D,y); rg=np.random.default_rng(seed); o=[]
    for _ in range(n):
        i=rg.integers(0,len(y),len(y)); Di=D[i]; q=Di.sum(0)!=0
        try: o.append(huber(Di[:,q],y[i],it=15)[0][-1])
        except Exception: pass
    return b[-1],np.std(o),sc
if __name__=='__main__':
    J=pd.concat([S,B]); J2=pd.concat([S,A1])
    for ft in A0:
        for nme,d in(('SPARC+A77',J),('SPARC+A all tilts',J2),('SPARC',S),('A77',B),('A40-80',A1)):
            r=[]
            for lab,kw in(('raw',{}),('err .12/.06',dict(es=.12,eg=.06)),):
                for ps in((0,1) if '+' in nme else (0,)):
                    b,e,sc=fit(*rbeta(d,ft,perset=ps,**kw)[:2]); r.append('%s%s %.3f+-%.3f'%(lab,' own level' if ps else '',b,e))
            print(ft,nme,len(d),' | '.join(r),'scatter %.3f'%sc,flush=True)
        d=J[(np.log10(10**J.ms+10**J.mg)>9)]; b,e,sc=fit(*rbeta(d,ft,es=.12,eg=.06)[:2]); print(ft,'above 1e9 only',len(d),'%.3f+-%.3f'%(b,e))
        base=dict(es=.12,eg=.06)
        f=lambda **k: huber(*rbeta(J,ft,**{**base,**k})[:2])[0][-1]
        print(ft,'syst: star scale',(f(ds=.1)-f(ds=-.1))/2,'gas',(f(dg=.06)-f(dg=-.06))/2,'star err',(f(es=.16)-f(es=.08))/2)
