"""ideal exponential and Kuzmin-like discs, no galaxy data: D = ln V - ln V_round in the plane for theories sharing the spherical law mu = x/(1+x).
beta family: Phi = beta phi_N + chi, div[mu_b(|grad chi|) grad chi] = 4 pi G rho; beta = 0 AQUAL, beta = 1 Newton plus scalar, beta -> -inf QUMOND."""
import sys,os,time
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","SHO23_disc_field_kappa"))
import numpy as np, scipy.sparse.linalg as sl, sho23_solver as S
from multiprocessing import Pool
A0=9.3603e-11/S.ACC
trap=lambda y,x:float(((y[1:]+y[:-1])*np.diff(x)).sum()/2)
def yof(s,b): B=1+s*(1-2*b); return 2*s*s/(B+np.sqrt(np.maximum(1+2*s*(1-2*b)+s*s,1e-300)))
def w(y,b): return y*(.5-b)+np.sqrt(y*y/4+y)
def mub(s,b): return yof(s,b)/s
def emu(s,b): y=np.maximum(yof(s,b),1e-300); return s/(y*((.5-b)+(y/2+1)/(2*np.sqrt(y*y/4+y))))-1
def solve(g,M,a0,b,tol=1e-6,maxit=300,m=6):
    """relaxed fixed point with coefficient mu(1+e/2), Anderson mixing; start = quasi-linear solution"""
    rhs=4*np.pi*S.G*M.ravel(); nb=np.linalg.norm(rhs); PN=g.newton(M); a,c=g.grads(PN); ya,yc=np.maximum(a/a0,1e-12),np.maximum(c/a0,1e-12)
    P=g.lu.solve(g.op(w(ya,b)/ya,w(yc,b)/yc)@PN.ravel()); X=[];F=[]; top=.9999999 if b==1 else 1e30; best=(9,P)
    for it in range(maxit):
        a,c=g.grads(P.reshape(PN.shape)); sa,sc=np.clip(a/a0,1e-12,top),np.clip(c/a0,1e-12,top); A=g.op(mub(sa,b),mub(sc,b)); r=A@P-rhs; res=np.linalg.norm(r)/nb
        if res<best[0]: best=(res,P)
        if res<tol: break
        K=g.op(mub(sa,b)*(1+emu(sa,b)/2),mub(sc,b)*(1+emu(sc,b)/2)); f=-sl.spsolve(K,r); X.append(P); F.append(f); X,F=X[-m:],F[-m:]
        if len(F)>1 and res<.05: dF=np.array([F[i+1]-F[i] for i in range(len(F)-1)]).T; dX=np.array([X[i+1]-X[i] for i in range(len(X)-1)]).T; q=np.linalg.lstsq(dF,f,rcond=None)[0]; P=P+f-(dX+dF)@q
        else: P=P+f
    return best[1].reshape(PN.shape)+b*PN,best[0],it
def disc(kind,Rd,hz,M,nr=200,nt=64):
    g=S.Grid(.01*Rd,400*Rd,nr,nt)
    if kind=="exp": rho=lambda R,z:M/(4*np.pi*Rd**2*hz)*np.exp(-R/Rd-z/hz)
    else:                         # Miyamoto-Nagai, close to a Kuzmin disc for small hz
        a,b=Rd,hz; rho=lambda R,z:b*b*M/4/np.pi*(a*R*R+(a+3*np.sqrt(z*z+b*b))*(a+np.sqrt(z*z+b*b))**2)/(R*R+(a+np.sqrt(z*z+b*b))**2)**2.5/(z*z+b*b)**1.5
    return g,g.mass(rho)
RR=np.array([.25,.5,.75,1,1.25,1.5,2,2.5,3,4,5,6,8])
def job(a):
    kind,y0,hz,name=a; Rd=3.; M=y0*A0*Rd**2/S.G; g,m=disc(kind,Rd,hz*Rd,M); R=RR*Rd; gN=g.gplane(g.newton(m),R); rd=S.nu_s(gN/A0)*gN; nz=S.nu_s; Sz=2*np.pi*S.G*M*(np.exp(-RR)/(2*np.pi*Rd**2) if kind=="exp" else 1/(2*np.pi*Rd**2*(1+RR**2)**1.5))
    if name in ("BM","MI"): yt=np.sqrt(gN**2+Sz**2*(1 if name=="BM" else 1/3))/A0; return a,.5*np.log(nz(yt)/nz(gN/A0)),0,0,(0,0),1
    if name=="Q": P=g.qumond(m,A0); info=(0,0)
    else: P,*info=solve(g,m,A0,float(name))
    f=g.gplane(P,R); r=np.geomspace(.02,60,3000)*Rd; Sg=np.interp(r,g.rc,np.zeros(len(g.rc))) # placeholder
    gg=g.gplane(P,r); gr=g.gplane(g.newton(m),r); gr=S.nu_s(gr/A0)*gr
    dm=2*np.pi*r*(np.exp(-r/Rd)/(2*np.pi*Rd**2) if kind=="exp" else Rd/(2*np.pi*(r*r+Rd*Rd)**1.5)); W=np.sqrt(S.G*M*A0)
    Q=trap(dm*gg*r,r)/trap(dm,r)/W; Qr=trap(dm*gr*r,r)/trap(dm,r)/W
    return a,.5*np.log(f/rd),Q,Qr,info,(m.sum()*2/M)
if __name__=="__main__":
    J=[(k,y,h,n) for k in ("exp","kuz") for y in (.003,.3,3.) for h in ((.1,) if k=="exp" else (.05,)) for n in ("Q","-3","0","0.7","1","BM","MI")]; t=time.time()
    with Pool(8) as p: O=p.map(job,J,chunksize=1)
    print("R/Rd".ljust(26)+" ".join(f"{q:6.2f}" for q in RR)+"   <V2>/sqrt(GMa0)  round")
    for a,D,Q,Qr,i,mr in O: print(f"{a[0]} GM/Rd2a0={a[1]:<6g} {a[3]:>4s}   "+" ".join(f"{q:+.3f}" for q in D)+f"   {Q:.4f} {Qr:.4f}  it {i[1]} res {i[0]:.0e} mass {mr:.4f}")
    print(f"{time.time()-t:.0f} s")
