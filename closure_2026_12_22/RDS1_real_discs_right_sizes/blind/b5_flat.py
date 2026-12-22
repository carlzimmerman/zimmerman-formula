"""Check of the live halo without taking the disc as round: the halo settles as rho = F(Phi) in the pull of the
real flat disc (2-D, self-consistent), then answers to the lifted rings.  Here a shift of disc + halo costs exactly nothing,
so the outcome must not depend on how the shift is pinned.  A few discs, spread over the sample."""
import sys,time; from b3_bend import *; import b2_disc as b2, scipy.sparse as sp
from scipy.sparse.linalg import splu
import b3_bend; b3_bend.CORE=.1
mesh=int(sys.argv[1]) if len(sys.argv)>1 else 2; nd=int(sys.argv[2]) if len(sys.argv)>2 else 10
t0=time.time(); g=Geo(); d=data(); Rd,M2,R2,rs,au=prep(d); eta=au/A0['canonical']
D=b2.Disc(mesh,1,1500.); ok=np.where((M2<40))[0]; o=ok[np.argsort(R2[ok])]; pick=o[(np.linspace(.03,.97,nd)*len(o)).astype(int)]
A=(D.GR.T@sp.diags(D.w)@D.GR+D.GZ.T@sp.diags(D.w)@D.GZ).tocsc(); nn=A.shape[0]; ob=np.setdiff1d(np.arange(nn),D.fe)
er,ez=b2.edges(mesh,1500.); Rn=b2.q2(er)[4]; zn=b2.q2(ez)[4]; Rq=b2.q2(er)[0]; zq=b2.q2(ez)[0]
rn=np.hypot(Rn[:,None],zn).ravel(); rn[0]=1e-6; rq=np.hypot(Rq[:,None],zq).ravel(); zz=np.repeat(zn[None],len(Rn),0).ravel()
round_=solve(g,eta[pick],M2[pick],R2[pick],rs[pick],gauge='strict'); cen=solve(g,eta[pick],M2[pick],R2[pick],rs[pick],gauge='centre')
print('disc: R200/Rd, rs/Rd, M200/Mb, eta | flat halo: frame/a_sys, live/rigid with two pins | round recipe: strict, centre')
res=[]
for c,i in enumerate(pick):
    H=halo_tables(g,M2[[i]],R2[[i]],rs[[i]]); y=H['y']; cm=H['cm'][0]; Mc=H['Mc'][0]; nor=H['rho'][0,0]/rho_fn(g.xq.ravel()[:1],M2[i],R2[i],rs[i])[0][0]
    Mbr=np.interp(np.log(y),np.log(g.r),g.Mb); Mbr[y<g.r[0]]=g.Mb[0]*(y[y<g.r[0]]/g.r[0])**3
    ly=np.log(y); dl=ly[1]-ly[0]
    def pot(m): f=m/y; return -(np.concatenate([np.cumsum(((f[1:]+f[:-1])/2*dl)[::-1])[::-1],[0]])+m[-1]/y[-1])
    ph=pot(cm); pt=ph+pot(Mbr); rh=nor*rho_fn(y,M2[i],R2[i],rs[i])[0]; F=CubicSpline(pt,np.log(rh)); lo,hi=pt[0],pt[-1]
    def fF(P): Q=np.clip(P,lo,hi); s=F(Q,1); lr=F(Q)+np.where(P<lo,(P-lo)*s,0); r=np.exp(lr); return r,r*s*(P<=hi)
    p=np.interp(np.log(np.clip(rn,y[0],y[-1])),ly,ph); p[ob]=-Mc/rn[ob]
    pdq=D.N@D.p0
    fe=D.fe
    def resid(p): r,dr=fF(D.N@p+pdq); return (A@p+4*np.pi*(D.N.T@(D.w*r)))[fe],dr
    for it in range(40):
        R_,dr=resid(p); J=A+4*np.pi*(D.N.T@sp.diags(D.w*dr)@D.N)
        dp=splu(J.tocsc()[fe][:,fe]).solve(-R_); s=1.; n0=np.linalg.norm(R_)
        while s>1e-3:
            q=p.copy(); q[fe]+=s*dp
            if np.linalg.norm(resid(q)[0])<n0*(1-.2*s): break
            s/=2
        p[fe]+=s*dp
        if np.abs(dp).max()<1e-8*np.abs(p).max(): break
    r,dr=fF(D.N@p+pdq); Q=4*np.pi*(D.N.T@sp.diags(D.w*dr)@D.N); fo=D.fo; mh=2*(D.w*r).sum()
    lu=splu((A+Q).tocsc()[fo][:,fo]); V=np.zeros((nn,D.nb)); V[fo]=-lu.solve((Q@D.dp)[fo]); va=np.zeros(nn); va[fo]=-lu.solve((Q@zz)[fo])
    KD=g.KN+g.spl(np.log(eta[i])); S=D.second(p); C=2*D.M.T; asy=1/(1+mh); f=D.mring*(1-asy)
    xr=np.linalg.solve(KD+S,f); n=D.nb; out=[]
    for pin in (D.mring,np.eye(n)[0]):
        B=np.zeros((n+1,n+1)); B[:n,:n]=KD+S+C@V; B[:n,n]=C@va; B[n,:n]=pin
        x=np.linalg.solve(B,np.append(f,0)); out.append((x[n]/asy,(g.w@x[:n])/(g.w@xr)))
    sh=np.abs((KD+S+C@V).sum(1)).max()/np.abs(S.sum(1)).max()
    print('%6.1f %5.1f %5.1f %7.2f | %.4f %.4f  %.4f %.4f | %.4f %.4f | shift cost %.1e, rigid flat/round %.4f, M %.3f %.3f its %d %.0fs'%(R2[i],rs[i],M2[i],eta[i],*out[0],*out[1],round_['live'][c]/round_['rigid'][c],cen['live'][c]/cen['rigid'][c],sh,(g.w@xr)/round_['rigid'][c],mh,Mc,it,time.time()-t0),flush=True)
