"""second round: (i) the law's own function re-chosen so that a point mass keeps mu = x/(1+x) exactly although l = c r ("matched"); (ii) a constant outside potential added to the one that sets the length;
(iii) a length without an absolute potential: l = c |g_N| / |middle eigenvalue of the tide| = c R in a disc's plane, c r round a point mass"""
import e3_core as E, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl; S=E.S; vol=E.vol
def nu1c(c):
    """nu - 1 of the matched law for l = c r: extra mass f(x) - c^2 x^2 f''(x), f = -1/2 + sqrt(1/4 + x^2), x = r/r_M = y^-1/2"""
    def f(y): x2=1/np.maximum(y,1e-300); return -.5+np.sqrt(.25+x2)-c*c*x2*.25/(.25+x2)**1.5
    return f
def law(g,psi,a0,n1): a,b=g.grads(psi.reshape(g.nr,g.nt)); return (g.op(n1(a/a0),n1(b/a0))@psi)/vol(g)
def mid(c,g,P,a0):
    D,G,gg,t,w,tt=E.size(g,P); m=(t[0]+t[1])/2; h=np.sqrt(((t[0]-t[1])/2)**2+t[3]**2)+1e-30; ev=np.array([m+h,m-h,t[2]]); o=np.argsort(abs(ev),axis=0)[1]; i=np.arange(len(P)); lam=ev[o,i]; z=(t[0]-t[1])/2/h; q=t[3]/h
    co=[np.where(o==0,(1+z)/2,np.where(o==1,(1-z)/2,0)),np.where(o==0,(1-z)/2,np.where(o==1,(1+z)/2,0)),np.where(o==2,1.,0.),np.where(o==0,q,np.where(o==1,-q,0))]
    L=c*c*gg**2/lam**2; return L,lambda v:sum(D[k].T@(2*v*L/gg*u/gg) for k,u in zip(("gr","gt"),G))-sum(D[k].T@(2*v*L/lam*u) for k,u in zip(("rr","tt","pp","rt"),co))
def ext(kind,c,P0):
    """the outside potential enters the length only: psi - l^2 lap psi = phi does not see a constant otherwise"""
    def f(_,g,P,a0): return E.length(kind,c,g,P-P0,a0)      # diffs are one-sided at both ends, so a constant leaves gradient and tide unchanged up to round-off
    return f
def local(lf,c,matched=True,vary=True,get=None):
    n1=nu1c(c) if matched else E.nu1
    def eq(g,M,a0):
        V=vol(g); P=g.newton(M).ravel(); L,J=lf(c,g,P,a0) if callable(lf) else E.length(lf,c,g,P,a0); L=np.minimum(L,1e8); lu=sl.splu(sp.csc_matrix(sp.diags(V)-sp.diags(L)@g.L)); psi=lu.solve(V*P); lam=lu.solve(V*law(g,psi,a0,n1),trans="T"); src=V*lam
        if vary: src=src+J(lam*(g.L@psi))
        if get is not None: get.update(L=L,lam=lam,psi=psi,P=P)
        return (P+g.lu.solve(src)).reshape(g.nr,g.nt)
    return eq
if __name__=="__main__":
    import s39_ideal as I; A0=I.A0
    Mt=1e10; h=S.Grid(1e-3,3e4,400,24); p=np.zeros((400,24)); p[0]=h.dc/h.dc.sum()*Mt/2; r=np.array([.3,1,2,3,5,10,20,40,100.]); N=S.G*Mt/r**2; ex=S.nu_s(N/A0)*N
    print("point mass 1e10, extra pull over the law's at r (kpc)",r)
    for n,e in [("pot .3 plain",E.local("pot",.3)),("pot .3 matched",local("pot",.3)),("mix .3 matched",local("mix",.3)),("mid .3 matched",local(mid,.3))]+[(f"pot .3 matched, outside {v} km/s squared",local(ext("pot",.3,v*v),.3)) for v in (100,300,600)]: print(f"{n:42s}",np.round((h.gplane(e(h,p,A0),r)-N)/(ex-N),3))
    Rd=3.; print("ideal discs, D = ln V - ln V_round\n"+" "*30+" ".join(f"{q:6.2f}" for q in I.RR))
    for y in (.03,.3,3.):
        g,m=I.disc("exp",Rd,.1*Rd,y*A0*Rd**2/S.G); R=I.RR*Rd; N=g.gplane(g.newton(m),R); rd=S.nu_s(N/A0)*N; print("GM/Rd2a0",y,"own GM/Rd as speed squared: (km/s)",round(float(np.sqrt(y*A0*Rd))))
        for n,e in [(f"{k} c={c} matched",local(mid if k=="mid" else k,c)) for k in ("pot","mix","mid") for c in (.1,.2,.3,.45)]+[(f"pot .3 matched outside {v}",local(ext("pot",.3,v*v),.3)) for v in (30,100,300)]+[("pot .3 matched, no variation of l",local("pot",.3,vary=False)),("mid .3 matched, no var. of l",local(mid,.3,vary=False))]:
            with np.errstate(all="ignore"): print(f"{n:30s}"+" ".join(f"{q:+.3f}" for q in .5*np.log(g.gplane(e(g,m,A0),R)/rd)),flush=True)
