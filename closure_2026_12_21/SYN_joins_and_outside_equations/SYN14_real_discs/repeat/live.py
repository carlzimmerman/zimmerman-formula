"""Live halo: l = 1 linear response of a cold halo whose density is a function of the potential it sits in.
Frame: disc at the origin, falling with a_sys along +z. U = dPhi_halo + a_sys z = r w(r) cos(theta) obeys
   lap U = 4 pi G (rho0'/Phi0') U,   i.e.  w_tt + 3 w_t = r^2 Q w,  t = ln r,  Q = 4 pi G rho0'/Phi0',
Phi0' = G [M_halo(<r) + M_disc(<r)]/r^2 (disc taken round); regular at the centre, w -> a_sys + B/r^3 outside.
Halo's pull on the ring at R: -(w(R) - a_sys). Source of the bend: S(R) = dA - w(R).
Main route: (K + nu^2) z = S. Second route: the halo also answers to the rings' own displacements."""
import sys; from bend import *; from scipy.linalg import solve_banded
NT=1400
class Halo:
    """density r^-g (1+r/rs)^(g-3), M200 inside R200, times a smooth end 1/(1+exp((r-R200)/(width R200)))"""
    def __init__(s,i,g,width=.1,nodisc=1.):
        s.t=np.linspace(np.log(2e-4*Rd[i]),np.log(6*R200[i]),NT); s.dt=s.t[1]-s.t[0]; r=s.r=np.exp(s.t); x=r/rs[i]
        e=np.clip((r-R200[i])/(width*R200[i]),-60,60); T=1/(1+np.exp(e)); rho=x**-g*(1+x)**(g-3)
        c=lambda f,p:np.concatenate([[0],np.cumsum(.5*(f[1:]+f[:-1])*s.dt)])+f[0]/p       # integral in ln r, power-law start
        n=M200[i]/np.interp(R200[i],r,c(rho*r**3,3-g)); s.Mh=n*c(rho*T*r**3,3-g); s.Mt=s.Mh[-1]
        dl=-g-(3-g)*x/(1+x)-r/(width*R200[i])*(1-T)                      # dln rho/dln r
        y=r/Rd[i]; s.md=Mbar[i]*np.where(y<1e-3,y*y/2-y**3/3,1-np.exp(-y)*(1+y)); s.y=y
        s.q=n*rho*T*r**3*dl/(s.Mh+nodisc*s.md)                          # r^2 Q
        s.nu2=GM*s.Mh/r**3; s.i=i
    def solve(s,rhs,out):
        """w_tt+3w_t-q w = rhs; inner regular power, outer w_t = -3 w + out"""
        d=s.dt; n=NT; A=np.zeros((3,n)); b=np.array(rhs,float); lam=(-3+np.sqrt(9+4*s.q[0]))/2 if s.q[0]>-2.25 else -1.5
        A[1]=-2/d**2-s.q; A[0,1:]=1/d**2+1.5/d; A[2,:-1]=1/d**2-1.5/d                # upper couples j to j+1
        lo=1/d**2-1.5/d; up=1/d**2+1.5/d                                # ghost points: w_-1 = w_1-2d lam w_0 ; w_n = w_n-2 + 2d(-3w+out)
        A[1,0]+=-2*d*lam*lo; A[0,1]+=lo; A[1,-1]+=-6*d*up; A[2,-2]+=up; b[-1]-=2*d*up*out
        return solve_banded((1,1),A,b)
    def push(s):
        """w for dA = 1; and the two means over the disc: round shells (exact balance) and rings"""
        fb=Mbar[s.i]/(Mbar[s.i]+s.Mt); w=s.solve(np.zeros(NT),3*fb); wt=np.gradient(w,s.dt); dm=np.gradient(s.md)
        return w,fb,((w+wt/3)*dm).sum()/dm.sum(),(w*dm).sum()/dm.sum()
_n=1500; _r=(np.arange(_n)+.5)*14/_n; _w=_r*np.exp(-_r); _w/=_w.sum(); _T=np.array([np.interp(_r,NODE,e) for e in np.eye(len(NODE))]); _m=_T@_w
def disc_K(i,foot,Q):
    g=GM*Mbar[i]/Rd[i]**2; ly=np.clip(np.log10(g/A0[foot]),Q["ly"][0],Q["ly"][-1]); j=min(int(np.searchsorted(Q["ly"],ly,side="right"))-1,len(Q["ly"])-2); t=(ly-Q["ly"][j])/(Q["ly"][j+1]-Q["ly"][j])
    K=g*(Q["KN"][0]+(1-t)*Q["KL"][j]+t*Q["KL"][j+1]); K=(K+K.T)/2
    return K-np.diag(K.sum(1))                      # a shift of the whole disc costs exactly nothing
def bends(i,g,foot,Q,P,second=True,width=.1):
    """w1 per m/s^2 of dA: rigid, live, shift-only halo through the live route, live with rings polarising the halo; checks"""
    H=Halo(i,g,width); K=disc_K(i,foot,Q); f=lambda v:np.interp(_r,H.y,v); nu=f(H.nu2)
    MM=(_T*_w*nu*Rd[i])@_T.T; w,fb,c1,c2=H.push(); A=K+MM
    rig=P@np.linalg.solve(A,_m*(1-fb)); liv=P@np.linalg.solve(A,_T@(_w*(1-f(w))))
    d=(1-fb)/(_w*nu).sum(); shf=P@np.linalg.solve(A,_T@(_w*(1-fb-nu*d)))
    o=[rig,liv,shf,np.nan,c1,c2,fb,np.nan,np.nan]
    if second:
        T=np.array([np.interp(H.y,NODE,e) for e in np.eye(len(NODE))]); dm=np.gradient(H.md); I=np.cumsum(T*dm,1)-.5*T*dm
        q=np.array([H.solve(-GM*I[k]/H.r**3*H.q,0.) for k in range(len(NODE))])
        L=(_T*_w)@np.array([f(v) for v in q]).T*Rd[i]
        B=A+L; n=len(NODE); X=np.zeros((n+1,n+1)); X[:n,:n]=B; X[:n,n]=_m; X[n,:n]=_m
        z=np.linalg.solve(X,np.append(_T@(_w*(1-f(w))),0)); o[3]=P@z[:n]; o[7]=np.abs((MM+L).sum(1)).max()/np.abs(MM.sum(1)).max(); o[8]=z[n]
    return o
if __name__=="__main__":
    foot=sys.argv[1]; Q=dict(np.load(os.environ["SYN14R_OUT"]+"/stiff.npz")); P=project(1.)[0]; step=int(sys.argv[2]) if len(sys.argv)>2 else 1
    ix=np.arange(0,len(own),step); pc=lambda a:"%.4g / %.4g / %.4g"%tuple(np.percentile(a,[16,50,84])); mm=lambda a:"min %.5f max %.5f"%(a.min(),a.max()); save={}
    print("==",foot,"live halo,",len(ix),"discs; 16th / 50th / 84th percentile")
    for g in (.5,1.):
        a=np.array([bends(i,g,foot,Q,P) for i in ix]); save["g%g"%g]=a
        print("slope",g); print("  balance, mean halo pull on the disc over (dA - a_sys): round shells",pc((a[:,4]-a[:,6])/(1-a[:,6])),mm((a[:,4]-a[:,6])/(1-a[:,6]))," flat rings",pc((a[:,5]-a[:,6])/(1-a[:,6])),mm((a[:,5]-a[:,6])/(1-a[:,6])))
        print("  shift-only halo through the live route / rigid:",mm(a[:,2]/a[:,0])); r=a[:,1]/a[:,0]; r2=a[:,3]/a[:,0]
        print("  live/rigid:",pc(r),mm(r),"; larger than rigid in",(r>1).sum(),"; negative in",(r<0).sum())
        print("  second route live/rigid:",pc(r2),mm(r2),"; larger in",(r2>1).sum(),"; negative in",(r2<0).sum(),"; a common shift costs (share of nu^2)",pc(a[:,7]),"; force left over / dA",pc(a[:,8]))
        if step>1:
            for w in (.03,.3): b=np.array([bends(i,g,foot,Q,P,False,w)[1] for i in ix]); print("  halo end width %.2f R200 instead of 0.10: live bend times"%w,pc(b/a[:,1]))
        print("  rigid w1 per 1e-12 m/s^2:",pc(a[:,0]*1e-12),"; live",pc(a[:,1]*1e-12))
        s0=np.log10(Mbar[ix]/np.array([Mcold(i,3*Re[i]) for i in ix])); 
        for lo,hi in ((-9,-.3),(-.3,0),(0,.3),(.3,9)): k=(s0>lo)&(s0<=hi); print("    lg M_b/M_cold(<3R_e) %.1f to %.1f: n %d live/rigid %.3f, second route %.3f"%(lo,hi,k.sum(),np.median(r[k]),np.median(r2[k])))
    if step==1: np.savez(os.environ["SYN14R_OUT"]+"/live_%s.npz"%foot,**save)
