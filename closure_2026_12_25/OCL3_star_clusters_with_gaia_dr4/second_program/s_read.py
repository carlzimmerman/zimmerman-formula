"""The reading. Lines fixed beforehand in LINES.txt."""
from s_common import *
import json
CO=np.c_[1.]
def prepare(c,mask=None,nmin=20,recipe='main',einf=1.,part='across',s=None,free=None):
    if s is None: s=stars(c,True)
    if mask is not None: s=s[mask(s)]
    n=s.groupby('id').size(); c=c[c.id.map(n).fillna(0)>=nmin].reset_index(drop=True); s=s[s.id.isin(c.id)].reset_index(drop=True)
    K=kernels(s,c,recipe); L=[]; Z=[]; info=[]
    G=dict(tuple(s.groupby('id')))
    for x in c.itertuples():
        t=G[x.id]; f=T.K*x.d; va,vd=f*t.pmra.values,f*t.pmdec.values; ev=t.ev.values*einf
        q=t.radial_velocity_error<5; rv,erv=0.,40.
        if q.any():
            R,E=t.radial_velocity[q].values,t.radial_velocity_error[q].values
            for _ in range(5):
                m=np.median(R); k=abs(R-m)<3*np.hypot(max(1.4826*np.median(abs(R-m)),.5),E); R,E=R[k],E[k]
            rv=np.average(R,weights=1/(E**2+1)); erv=max(np.sqrt(1/np.sum(1/(E**2+1))),.3) if len(R)>1 else 5.
        ea,ed,er=T.basis(t.ra.values,t.dec.values); r0=T.basis(np.array([x.ra]),np.array([x.dec]))[2][0]
        ac,al,ca,cd=T.across(ea,ed,r0,va,vd,ev,rv,erv)
        # quoted error of the part read, with the correlation of the two parts
        a,d,o=t.pmra_error.values*f*einf,t.pmdec_error.values*f*einf,t.pmra_pmdec_corr.values
        ex=np.sqrt((a*cd)**2+(d*ca)**2-2*o*a*d*ca*cd); ey=np.sqrt((a*ca)**2+(d*cd)**2+2*o*a*d*ca*cd)
        v,e=(ac,ex) if part=='across' else (al,ey); L.append(T.like(v,e,*K[kbin(x.d)])); Z.append((v,e)); info.append((erv,rv))
    return c,s,T.Joint(L),Z
def fitA(c,J,a,kind='plummer',fm=1.,fr=1.,p0=None):
    N,D=pred(c,a,kind,fm,fr); return J.fit(D[:,None],N,p0=p0),N,D
def boots(c,J,a,p,n,seed=3):
    N,D=pred(c,a); return J.boot(D[:,None],N,p,n,np.random.default_rng(seed))[:,0].std()
def slopes(c,J,n,seed=4):
    X=design(c); o=np.zeros(len(c)); S=J.fit(X,o,p0=np.r_[-.5,.3,-.2,0,-2,-.5]); b=J.boot(X,o,S,n,np.random.default_rng(seed)) if n else None
    return S,(b[:,1:4].std(0) if n else None),J.widths(X,o,S)
def shp(c,Z,lw):
    z=np.concatenate([q[0]/np.hypot(10**w,q[1]) for w,q in zip(lw,Z)]); cl=np.repeat(np.arange(len(c)),[len(q[0]) for q in Z])
    return T.shape(z),T.shape_err(z,cl,100,np.random.default_rng(5))
def full(c0,name,n=200):
    c,s,J,Z=prepare(c0); print(f'== {name}: {len(c)} clusters, {len(s)} stars; nearer than 0.6 kpc {(c.d<.6).sum()}',flush=True)
    S,eS,lw=slopes(c,J,n//2); h,eh=shp(c,Z,lw)
    print(f'  typical width {10**S[0]:.3f} km/s; shape {h:.2f} +- {eh:.2f}; slopes mass {S[1]:+.3f} +- {eS[0]:.3f}, size {S[2]:+.3f} +- {eS[1]:.3f}, distance {S[3]:+.3f} +- {eS[2]:.3f}',flush=True)
    J13=prepare(c0,einf=1.3)[2]; Jo=prepare(c0,recipe='other')[2]; res={}
    for a in T.A0:
        p,N,D=fitA(c,J,a); A=p[0]; f=lambda **k:fitA(c,J,a,p0=p,**k)[0][0]
        b=boots(c,J,a,p,n); m=[f(fm=10**q) for q in(-.1,.1)]; q=[f(fr=10**q) for q in(-.1,.1)]
        i=fitA(c,J13,a,p0=p)[0][0]-A; o=fitA(c,Jo,a,p0=p)[0][0]-A; ki=f(kind='king')
        e=np.sqrt(b**2+((m[0]-m[1])/2)**2+((q[0]-q[1])/2)**2+i**2+o**2)
        print(f'  {a:9s} A {A:.3f} e {e:.3f} | drawn again {b:.3f}, mass -/+0.1 dex {m[0]:.3f} {m[1]:.3f}, size {q[0]:.3f} {q[1]:.3f}, errors x1.3 {i:+.3f}, other doubles {o:+.3f} | other layout {ki:.3f} | scatter {np.exp(p[1]):.3f} doubles {share(p):.2f} | 0.95 - A = {(.95-A)/e:.1f} e, A/e {A/e:.1f}, (0.7 - A)/e {(.7-A)/e:.1f} | median log Newton {np.median(N):.3f} gap {np.median(D):.3f}',flush=True)
        res[a]=(A,e,p)
    return c,s,J,Z,res
if __name__=='__main__':
    full(clusters(),'FRESH small'); full(clusters(seen=True),'SEEN small')
