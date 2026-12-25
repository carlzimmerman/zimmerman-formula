"""Law clusters that lost stars by the speed the catalogue SEES (doubles, errors and strays included).
Real motions not loaded."""
from s_madeup import *
g0=np.random.default_rng(77); B={}
dd=s.id.map(c.set_index('id').d).values; mg=s.phot_g_mean_mag.values
for b in(0,1,2):
    i=g0.choice(np.where([kbin(x)==b for x in dd])[0],20000); q=T.doubles(20000,mg[i],dd[i],g0); B[b]=(q[0][q[2]],q[1][q[2]])
def run2(fast,seed=1,A=1,fbin=.45,fstray=.03):
    g=np.random.default_rng(seed); how,unit,val=fast; a='canonical'; L=[]; zz=[]; lost=[]
    for i,x in enumerate(c.itertuples()):
        t=G[x.id]; n=len(t); a0=T.A0[a]; rr,sN=T.jeans(x.MassJ,x.r50Jpc,None); sr=sN**(1-A)*T.jeans(x.MassJ,x.r50Jpc,a0)[1]**A
        q=np.sqrt(t.Rpc.values**2+x.r50Jpc**2); ev=t.ev.values; b=B[kbin(x.d)]
        w=10**(preds[a][0][i]+A*preds[a][1][i]); lim=val*(w if unit=='own' else 1 if unit=='kms' else T.K*x.d)
        v=np.zeros((2,n)); todo=np.arange(n); tries=0
        while len(todo) and tries<3000:
            m=len(todo); tries+=1
            s0=np.interp(np.hypot(t.Rpc.values[todo],q[todo]*g.standard_t(4,m)/2),rr,sr); y=g.normal(0,1,(2,m))*s0
            k=g.random(m)<fbin; j=g.integers(0,len(b[0]),m); y[0]+=k*b[0][j]; y[1]+=k*b[1][j]
            st=g.random(m)<fstray; y[:,st]=g.normal(0,2,(2,st.sum())); y+=g.normal(0,1,(2,m))*ev[todo]
            sp=np.hypot(*y); ok=sp<lim if how=='sharp' else g.random(m)<np.exp(-.5*(sp/lim)**2)
            if tries==1: lost.append(1-ok.mean())
            v[:,todo[ok]]=y[:,ok]; todo=todo[~ok]
        ea,ed,er=T.basis(t.ra.values,t.dec.values); r0=T.basis(np.array([x.ra]),np.array([x.dec]))[2][0]; V=g.normal(0,22,3)
        ac=T.across(ea,ed,r0,ea@V+v[0],ed@V+v[1],ev,r0@V+g.normal(0,1),1.)[0]
        L.append(T.like(ac,ev,*K[kbin(x.d)])); zz.append((ac,ev))
    J=T.Joint(L); N,D_=preds[a]; p=J.fit(D_[:,None],N); S=J.fit(des,0*N,p0=np.r_[-.5,.3,-.2,0,-2,-.5]); lwS=J.widths(des,0*N,S)
    z=np.concatenate([q[0]/np.hypot(10**w,q[1]) for w,q in zip(lwS,zz)])
    print(f"A true {A} {str(fast):24s} lost {np.mean(lost):.2f} | A {p[0]:6.3f} scatter {np.exp(p[1]):.3f} doubles {share(p):.2f} | shape {T.shape(z):.2f} | slopes mass {S[1]:+.2f} size {S[2]:+.2f} dist {S[3]:+.2f}",flush=True)
for f in(('sharp','own',99),('sharp','own',2.5),('sharp','own',1.5),('sharp','own',.8),('sharp','kms',1.),('sharp','kms',.6),('sharp','mas',.15),('soft','own',2.),('soft','own',1.),('soft','own',.5),('soft','kms',.5),('soft','kms',.3),('soft','mas',.06)): run2(f)
run2(('soft','kms',1.),A=0); run2(('sharp','kms',1.),A=0)
