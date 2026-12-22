"""wider members: F = Q + sig u.C.u, C = 1 + c n n (n = direction of a, c > -1 constant), u = grad chi - beta a, p = 3/4, q = 0.
chi: div(C u) = 0; V = nu a - sig J C u + sig c (n.u) (u - n(n.u))/|a|. Short-wave response: T = nu sin^2 + (nu a)' cos^2 + sig (a beta')^2 s(1-s)(1+c)/(1+c s), s = cos^2.
For each c the largest negative weight with a positive response, and ln V/V_round there. Run: python3 e1_aniso.py"""
from e1_lib import *; import s39_ideal as I
Rd=3.; RR=I.RR; bf=beta(.75,0.)
def div(g,fr,ft):
    cr=2*np.pi*g.rf[1:,None]**2*g.dc*fr; ct=2*np.pi*np.sin(g.tf[1:-1])*g.ar[:,None]*g.rc[:,None]*ft; o=cr.copy(); o[1:]-=cr[:-1]; o[:,:-1]+=ct; o[:,1:]-=ct; return o
def extra_c(g,PN,a0,c,tol=1e-9,it=4000,ret=False):
    s=PN/a0; A=faces(g,s); a=[np.maximum(np.hypot(*f),1e-12) for f in A]; n=[(f[0]/x,f[1]/x) for f,x in zip(A,a)]; b=[bf[0](x) for x in a]; ab=[bf[1](x) for x in a]
    chi=g.lu.solve(g.op(*b)@s.ravel()).reshape(s.shape); r0=None; tau=1/(1+max(c,0)/2) if c>0 else 1/(1+c/2); z0=None
    def U(chi): return [(x[0]-q*f[0],x[1]-q*f[1]) for x,q,f in zip(faces(g,chi),b,A)]
    def res(chi):
        u=U(chi); w=[k[0]*v[0]+k[1]*v[1] for k,v in zip(n,u)]; return g.lu.solve(div(g,u[0][0]+c*w[0]*n[0][0],u[1][1]+c*w[1]*n[1][1]).ravel()).reshape(s.shape)
    X=[];F=[]
    for i in range(it):
        z=-tau*res(chi); e=np.abs(z).max(); r0=r0 or max(e,1e-300)
        if e<tol*np.abs(chi).max(): break
        X.append(chi.ravel()); F.append(z.ravel()); X,F=X[-8:],F[-8:]
        if len(F)>1: dF=np.array([F[j+1]-F[j] for j in range(len(F)-1)]).T; dX=np.array([X[j+1]-X[j] for j in range(len(X)-1)]).T; q=np.linalg.lstsq(dF,F[-1],rcond=None)[0]; chi=(X[-1]+F[-1]-(dX+dF)@q).reshape(s.shape)
        else: chi=chi+z
    u=U(chi); V=[]
    for v,k,x,q,h in zip(u,n,a,b,ab):
        w=k[0]*v[0]+k[1]*v[1]; Cu=(v[0]+c*w*k[0],v[1]+c*w*k[1]); m=(1+c)*w; V.append([-(q*Cu[j]+h*m*k[j])+c*w*(v[j]-w*k[j])/x for j in (0,1)])
    P=a0*g.lu.solve(div(g,V[0][0],V[1][1]).ravel()).reshape(s.shape); e=e/np.abs(chi).max(); return (P,i,e,chi) if ret else (P,i,e)
if __name__=="__main__":
    sg=np.linspace(1e-4,1-1e-4,4001); print("limit for c = 0, exact 16(3/2+sqrt 2) =",round(16*(1.5+2**.5),3)); print("R/Rd                                   "+" ".join(f"{q:6.2f}" for q in RR))
    for hz in (.1,.2):
      for y in (.003,.3,3.):
        M=y*A0*Rd**2/S.G; g,m=I.disc("exp",Rd,hz*Rd,M); PN=g.newton(m); R=RR*Rd; gN=g.gplane(PN,R); rd=S.nu_s(gN/A0)*gN; Q=g.gplane(g.qumond(m,A0),R)/rd; print(f"hz {hz} y0 {y:<6g} quasi-linear                "+" ".join(f"{v:+.3f}" for v in .5*np.log(Q)))
        for c in (-.9,-.5,0.,2.,8.,30.):
            K=16*((1-sg/2)*(1+c*sg)/(sg*(1-sg)*(1+c))).min()*.99; P,i,e=extra_c(g,PN,A0,c); v=Q-K*g.gplane(P,R)/rd; print(f"  c {c:5.1f} sK {-K:7.2f} it {i:3d} res {e:.0e}      "+" ".join(f"{x:+.3f}" for x in .5*np.log(np.maximum(v,1e-9))),flush=True)
