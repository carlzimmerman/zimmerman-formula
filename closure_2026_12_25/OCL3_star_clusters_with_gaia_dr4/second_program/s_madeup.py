"""Made-up clusters on the real places, errors, masses, sizes. The real motions are not loaded."""
from s_common import *
import time
c=clusters(); s=stars(c); K=kernels(s,c); G=dict(tuple(s.groupby('id'))); des=design(c); one=np.ones((len(c),1))
preds={a:pred(c,a) for a in T.A0}
def run(kind,seed,fast=None,recipe='main',fbin=.45,fstray=.03,a='canonical',einf=1.,quiet=False):
    g=np.random.default_rng(seed); L=[]; zz=[]
    for i,x in enumerate(c.itertuples()):
        t=G[x.id]; n=len(t); a0=T.A0[a]; rr,sN=T.jeans(x.MassJ,x.r50Jpc,None); sL=T.jeans(x.MassJ,x.r50Jpc,a0)[1]
        A={'newton':0,'half':.5,'law':1}[kind]; sr=sN**(1-A)*sL**A; b=x.r50Jpc
        # depth given place on the sky, Plummer: tan of t-like variable
        q=np.sqrt(t.Rpc.values**2+b*b); 
        z=q*g.standard_t(4,n)/2.; s0=np.interp(np.hypot(t.Rpc.values,z),rr,sr)   # (q^2+z^2)^-2.5 = t with 4 d.o.f., scale q/2
        w=10**(preds[a][0][i]+A*preds[a][1][i]); 
        def draw(m,sx):
            v=g.normal(0,1,(2,m))*sx; return v
        v=draw(n,s0)
        if fast:
            how,unit,val=fast; lim=val*(w if unit=='own' else 1 if unit=='kms' else T.K*x.d)
            for _ in range(400):
                sp=np.hypot(*v); bad=(sp>lim) if how=='sharp' else None
                if how=='soft': break
                if not bad.any(): break
                v[:,bad]=draw(bad.sum(),s0[bad])
            if how=='soft': v*=1/np.sqrt(1+(s0/lim)**2)     # Gaussian times Gaussian loss = narrower Gaussian
        mag=t.phot_g_mean_mag.values; isb=g.random(n)<fbin; todo=np.where(isb)[0]
        if len(todo):
            m=len(todo)*4; j=np.tile(todo,4); b1,b2,k=T.doubles(m,mag[j],np.full(m,x.d),g,recipe); k=k.reshape(4,-1); B1=b1.reshape(4,-1);B2=b2.reshape(4,-1)
            f=k.argmax(0); o=np.arange(len(todo)); v[0,todo]+=B1[f,o]*k.any(0); v[1,todo]+=B2[f,o]*k.any(0)
        st=g.random(n)<fstray; v[:,st]=g.normal(0,2.,(2,st.sum()))
        ev=t.ev.values; v+=g.normal(0,1,(2,n))*ev*einf
        ea,ed,er=T.basis(t.ra.values,t.dec.values); r0=T.basis(np.array([x.ra]),np.array([x.dec]))[2][0]
        V=g.normal(0,22,3); erv=max(.3,2/np.sqrt(max((t.phot_g_mean_mag<15).sum(),.05)))
        ac,al,_,_=T.across(ea,ed,r0,ea@V+v[0],ed@V+v[1],ev,r0@V+g.normal(0,erv),erv)
        L.append(T.like(ac,ev,*K[kbin(x.d)])); zz.append((ac,ev))
    J=T.Joint(L); out={}
    N,D_=preds[a]; p=J.fit(D_[:,None],N); lw=J.widths(D_[:,None],N,p)
    S=J.fit(des,0*N,p0=np.r_[-.5,.3,-.2,0,-2,-.5]); lwS=J.widths(des,0*N,S)
    z=np.concatenate([q[0]/np.hypot(10**w,q[1]) for w,q in zip(lwS,zz)]); cl=np.repeat(np.arange(len(c)),[len(q[0]) for q in zz])
    print(f"{kind:7s}{str(fast):26s}{recipe:6s} fb {fbin} einf {einf} {a:9s}| A {p[0]:6.3f} scatter {np.exp(p[1]):.3f} doubles {share(p):.2f} | shape {T.shape(z):.2f} +- {T.shape_err(z,cl,40,g):.2f} | slopes mass {S[1]:+.2f} size {S[2]:+.2f} dist {S[3]:+.2f} | width {10**S[0]:.3f}",flush=True)
    return p,S,J
if __name__=='__main__':
    for k in('newton','half','law'):
        for sd in(1,2,3): run(k,sd)
        run(k,4,recipe='other'); run(k,5,fbin=.7); run(k,6,einf=1.3); run(k,7,a='alt')
    for f in(('sharp','own',2.5),('sharp','own',1.5),('sharp','own',.6),('sharp','kms',1.),('sharp','kms',.5),
             ('soft','own',2.),('soft','own',1.),('soft','own',.33),('soft','kms',.5),('soft','kms',.22),('soft','mas',.1),('soft','mas',.04)):
        run('law',8,fast=f)
    p,S,J=run('newton',11); g=np.random.default_rng(0); b=J.boot(preds['canonical'][1][:,None],preds['canonical'][0],p,20,g); print('Newton: error of A from clusters drawn again',b[:,0].std())
    b=J.boot(des,0*preds['canonical'][0],S,20,g); print('   of the slopes mass, size, dist',b[:,1:4].std(0).round(3))
    p,S,J=run('law',11); b=J.boot(preds['canonical'][1][:,None],preds['canonical'][0],p,20,g); print('law: error of A',b[:,0].std())
