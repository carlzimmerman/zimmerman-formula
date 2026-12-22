"""R7: pull of shells tipped into a belt, at any (R, z), from one scale-free table. Shell of radius r, opening s: matter even in sin(latitude) between -s and s, same distance from the centre.
Table f(ln R/r, z/R; s) = pull x R^2 / G per unit mass (inward, down). Softened by 0.02 r, as r7_mw.py. Kern(r, dM, s)(R, z) -> inward, down.   r7_kern.py = self-check"""
import os,sys,numpy as np; H=os.path.dirname(os.path.abspath(__file__)); sys.dont_write_bytecode=True
from scipy.special import ellipk,ellipe
D=.0125; X=np.arange(-400,401)*D; TT=np.array([0,.01,.02,.035,.05,.075,.1,.15,.2,.3,.45,.7,1.,1.5]); SG=np.array([.02,.05,.1,.15,.2,.3,.4,.5,.6,.7,.8,.9,1.]); F_=os.path.join(H,"..","cache","r7_kern.npz")
def rR(R,a,z): d=(R+a)**2+z*z; m=np.minimum(4*R*a/d,1-1e-15); return 1/(np.pi*R*np.sqrt(d))*(ellipk(m)+(R*R-a*a-z*z)/((R-a)**2+z*z)*ellipe(m))
def rz(R,a,z): d=(R+a)**2+z*z; m=np.minimum(4*R*a/d,1-1e-15); return 2/np.pi*z*ellipe(m)/(np.sqrt(d)*((R-a)**2+z*z))
def build(nb=96):
    b=(np.arange(nb)+.5)/nb; f=np.zeros((2,len(SG),len(TT),len(X))); R=1.; r=np.exp(-X)[:,None]; e=.02*r
    for i,s in enumerate(SG):
        a=r*np.sqrt(1-(s*b)**2)[None]; h=r*(s*b)[None]
        for j,t in enumerate(TT):
            for sg in (-1,1): Z=t+sg*h; Q=np.sqrt(Z*Z+e*e); f[0,i,j]+=.5*rR(R,a,Q).mean(1); f[1,i,j]+=.5*(rz(R,a,Q)*Z/Q).mean(1)
    np.savez(F_+".tmp.npz",f=f); os.replace(F_+".tmp.npz",F_); return f
_f=None
def table():
    global _f
    if _f is None: _f=np.load(F_)["f"] if os.path.exists(F_) else build()
    return _f
class Kern:
    """r must be a log grid of step D (shell centres), dM masses, s openings"""
    def __init__(s,r,dM,op,G,M0=0.):
        f=table(); s.lr=np.log(r); s.G=G; s.M0=M0; op=np.clip(np.broadcast_to(op,r.shape),SG[0],1); k=np.clip(np.searchsorted(SG,op)-1,0,len(SG)-2); t=(op-SG[k])/(SG[k+1]-SG[k]); n=len(r); s.P=np.zeros((2,len(TT),n)); m=len(X)//2
        for i in range(len(SG)):
            w=dM*((k==i)*(1-t)+(k+1==i)*t)
            if not w.any(): continue
            cum=np.concatenate([[0],np.cumsum(w)]); far=cum[np.clip(np.arange(n)-m,0,n)]                         # shells more than e^5 times smaller act as a point
            for c in (0,1):
                for j,tt in enumerate(TT): s.P[c,j]+=np.convolve(w,f[c,i,j])[m:m+n]+far*((1 if c==0 else tt)/(1+tt*tt)**1.5)
    def __call__(s,R,z):
        R=np.asarray(R,float); z=np.abs(np.asarray(z,float)); R,z=np.broadcast_arrays(R,z); u=np.clip((np.log(R)-s.lr[0])/D,0,len(s.lr)-1.001); i=u.astype(int); u=u-i; t=np.clip(z/R,0,TT[-1]); j=np.clip(np.searchsorted(TT,t,side="right")-1,0,len(TT)-2); v=(t-TT[j])/(TT[j+1]-TT[j])
        o=[(1-u)*((1-v)*P[j,i]+v*P[j+1,i])+u*((1-v)*P[j,i+1]+v*P[j+1,i+1]) for P in s.P]; q=(1+t*t)**1.5; return s.G/R**2*(o[0]+s.M0/q),s.G/R**2*(o[1]+s.M0*t/q)
def cloud(Mb,a0,G,r0,r1,x0=.02,form="sq",rounded=False,H0=67.4e-3):
    """Kern of the tipped cloud from the enclosed baryon mass Mb(r) (function), a0 in (km/s)^2/kpc, radii in kpc"""
    n=int(np.log(r1/r0)/D); r=r0*np.exp(D*np.arange(n)); e=r0*np.exp(D*(np.arange(n+1)-.5)); nu=lambda y:.5+np.sqrt(.25+1/np.maximum(y,1e-300)); M=np.maximum(Mb(e),1e-9); Mc=np.maximum.accumulate((nu(G*M/e**2/a0)-1)*M); m=np.maximum(Mb(r),1e-9); gs=G*m/r**2; V=np.sqrt(nu(gs/a0)*gs*r); u=2*np.pi*r/V*H0/x0
    s=1. if rounded else (np.exp(-0*u)-(1/(1+u*u) if form=="sq" else -np.expm1(-1/np.maximum(u,1e-9)))); k=Kern(r,np.diff(Mc),s,G,Mc[0]); k.r=r; k.s=np.broadcast_to(s,r.shape); return k
if __name__=="__main__":
    import time; t0=time.time(); build(); print(f"table {time.time()-t0:.0f} s"); G=4.30091e-6; a0=9.3603e-11/3.2408e-14*1.; a0=9.3603e-11*3.0857e19/1e6
    Mb=lambda r:5e10*(1-(1+r/2.6)*np.exp(-r/2.6)); r0,r1=.02,2000.
    c=cloud(Mb,a0,G,r0,r1,rounded=True); R=np.array([1.,3.,8.,20.]); g=G*Mb(R)/R**2; nu=lambda y:.5+np.sqrt(.25+1/y); print("round: pull over the exact round cloud's",np.round(c(R,0*R)[0]/((nu(g/a0)-1)*g),4)); rr=np.hypot(R,1.1); g=G*Mb(rr)/rr**2; print("   1.1 kpc up, inward and down over exact",np.round(c(R,0*R+1.1)[0]/((nu(g/a0)-1)*g*R/rr),4),np.round(c(R,0*R+1.1)[1]/((nu(g/a0)-1)*g*1.1/rr),4))
    sys.argv=[""]; import r7_mw as W
    class m: pass
    m.rs=np.geomspace(.02,2000,4000); m.Mb=Mb(m.rs); m.a0=a0; b=W.Belt(m,rs=np.geomspace(.05,2000,4000),nb=160); import r7_core as K; o=np.clip(1-K.FORM["sq"](K.uvar("orb",.02,b.r,b.V,b.fd,b.torb)),.02,1); c=cloud(Mb,a0,G,r0,r1)
    for z in (0.,.3,1.1): print("tipped, z",z,"table over direct sum: in",np.round([c(np.array([x]),z)[0][0]/b.pull(o,x,z)[0]*W.G/W.G for x in R],3),"down",np.round([c(np.array([x]),z)[1][0]/max(b.pull(o,x,z)[1],1e-9) for x in R],3) if z else "")
