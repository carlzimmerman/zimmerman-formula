"""a_galaxy.py : attack. A round galaxy (smooth ordinary matter + compact clumps, homogenised) at redshift z: solve the static equation of phi
in full (range term, law, clumps, live key) and ask (1) is the reduced operator positive at the answer, (2) do different starts give different answers.
Reduced functional in units of a0^2: L[u] = Int dV { 4 (div u - s)^2/V + 2 W_Q(u) + n e(l^2(X) + a^2, u) }, u = phi', s = 4 pi G rho_b/a0, X = |C u|.
Every term is >= 0, so an answer always exists; only its number is in question. Lengths in pc."""
import sys, numpy as np
from scipy.interpolate import RectBivariateSpline
import warnings; warnings.filterwarnings("ignore"); import a_homog as Hm
from a_homog import W, Wp, Wpp, W3, key, PC, G, MS, A0, LO, XI, H, HI
def e_fast(l,X,rM2,ur=np.linspace(np.log(3e-3),np.log(3e4),361),gl=np.polynomial.legendre.leggauss(40)):
    mu,wm=gl; from scipy.special import erf
    wr=ur[1]-ur[0]; r=np.exp(ur)*l; t=r/l; m=np.where(t<0.02,np.sqrt(2/np.pi)*(t**3/3-t**5/10),erf(t/np.sqrt(2))-np.sqrt(2/np.pi)*t*np.exp(-t*t/2)); g=(rM2/r**2*m)[:,None]; c=mu[None]
    T=np.sqrt(np.maximum(X*X-2*X*g*c+g*g,1e-300)); d=(g*g-2*X*g*c)/(T+X); big=2*(W(T)-W(X)+Wp(X)*g*c); small=2*(Wp(X)*(g*g+g*c*d)/(T+X)+0.5*Wpp(X)*d*d+W3(X)/6*d**3)
    return 2*np.pi*wr*np.sum((r**3)[:,None]*np.where(np.abs(d)<3e-3*X,small,big)*wm[None])
class Tab:
    def __init__(s,M,a,foot):
        s.M=M; s.a2=a*a; s.lo=LO[foot]; s.foot=foot; rM2=G*M*MS/A0[foot]/PC**2
        Xs=np.geomspace(1e-4,100.,90); ls=np.geomspace(np.sqrt(s.lo**2+a*a)*0.97,np.sqrt(HI**2+a*a)*1.03,40)
        E=np.array([[e_fast(l,X,rM2) for l in ls] for X in Xs]); s.t=RectBivariateSpline(np.log(Xs),np.log(ls**2),np.log(E),s=0)
    def all(s,u,X):
        """e and its derivatives in u and X (through the key)"""
        u=np.clip(u,1.1e-4,99.); q,q1,q2=key(X,s.lo); Q=q+s.a2; x,y=np.log(u),np.log(Q); t=s.t; f=np.exp(t(x,y,grid=False)); fx=t(x,y,1,0,grid=False); fy=t(x,y,0,1,grid=False); fxx=t(x,y,2,0,grid=False); fyy=t(x,y,0,2,grid=False); fxy=t(x,y,1,1,grid=False)
        eu=f*fx/u; eQ=f*fy/Q; euu=f*(fxx+fx**2-fx)/u**2; eQQ=f*(fyy+fy**2-fy)/Q**2; euQ=f*(fxy+fx*fy)/u/Q
        return f,eu,eQ*q1,euu,eQQ*q1**2+eQ*q2,euQ*q1
class Gal:
    def __init__(s,Mb,h,fcl,tab,foot,n,z,Lc=1000.,Rmax=None,N=360,zE=None,shape="exp"):
        Rmax=Rmax or max(12*h,8000.); s.f=np.linspace(0,Rmax,N+1)[1:]; s.dr=s.f[0]; s.c=s.f-0.5*s.dr; s.Vc=4*np.pi/3*(s.f**3-np.concatenate([[0],s.f[:-1]])**3); s.Af=4*np.pi*s.f**2; s.Vf=s.Af*s.dr
        rho=np.exp(-s.c/h) if shape=="exp" else (1+(s.c/h)**2)**-2.5; rho*=Mb/np.sum(rho*s.Vc); s.rho=rho; s.tab=tab; rf=np.interp(s.f,s.c,rho); s.n=fcl*rf/tab.M
        s.s=4*np.pi*G*rho*MS/PC**3*PC/A0[foot]
        E=np.sqrt(.315*(1+z)**3+9.2e-5*(1+z)**4+.685); s.V=9*XI[foot,n]*H*H*E**n
        s.Div=(np.diag(s.Af)-np.diag(s.Af[:-1],-1))/s.Vc[:,None]
        r,q=s.f[:,None],s.f[None]; kap=r*q/Lc**2; ek=lambda: None
        K=(2*np.pi*Lc**2)**-1.5*2*np.pi*q**2*np.exp(-(r-q)**2/(2*Lc**2))*((1+np.exp(-2*kap))/kap-(1-np.exp(-2*kap))/kap**2); s.K=K*s.dr
        s.uN=np.linalg.solve(s.Div,s.s)
    def parts(s,u,mode="live"):
        X=s.K@u; Xk={"live":X,"on":0*X+1e-9,"off":0*X+10.}[mode]; rM2=G*s.tab.M*MS/A0[s.tab.foot]/PC**2; ur=2.6*(s.n**(2/3))*rM2; ue=np.sqrt(u*u+ur*ur)
        e,fu,eX,fuu,eXX,fuX=s.tab.all(ue,np.abs(Xk)); r1=np.abs(u)/ue; eu=fu*r1; euu=fuu*r1**2+fu*ur**2/ue**3; euX=fuX*r1; sg=np.sign(u); s.euo=fu/ue; sX=np.sign(Xk) if mode=="live" else 0*X; y=np.maximum(np.abs(u),1e-12)
        d=s.Div@u-s.s; E=np.sum(s.Vc*4*d*d/s.V)+np.sum(s.Vf*(2*W(y)+s.n*e))
        gr=s.Div.T@(8*s.Vc*d/s.V)+s.Vf*(2*Wp(y)+s.n*eu)*sg+s.K.T@(s.Vf*s.n*eX*sX)
        A=s.K.T*(s.Vf*s.n*euX*sg*sX)[None]
        Hs=s.Div.T@((8*s.Vc/s.V)[:,None]*s.Div)+np.diag(s.Vf*(2*Wpp(y)+s.n*euu))+A+A.T+s.K.T@((s.Vf*s.n*eXX*(sX!=0))[:,None]*s.K)
        s.keep=(X,sX,e,eu,eX,euu,eXX,euX,y); return E,gr,Hs,X
    def solve(s,u,mode="live",it=200):
        E,g,Hs,X=s.parts(u,mode); D=np.sqrt(s.Vf); reg=0.
        for i in range(it):
            Hh=Hs/D[:,None]/D[None]; w,Q=np.linalg.eigh(0.5*(Hh+Hh.T)); w=np.maximum(np.abs(w),1e-9*w.max()+1e-6); st=-(Q@((Q.T@(g/D))/w))/D; t=1.
            while t>1e-10:
                un=u+t*st; En,gn,Hn,Xn=s.parts(un,mode)
                if np.isfinite(En) and En<=E+1e-4*t*(g@st): break
                t/=2
            dec=-(g@st)
            if t<=1e-10: break
            u,E,g,Hs,X=un,En,gn,Hn,Xn
            if dec<1e-11*abs(E): break
        D=np.sqrt(s.Vf); Hh=Hs/D[:,None]/D[None]/4; w,Q=np.linalg.eigh(0.5*(Hh+Hh.T)); return u,E,w[0],X,Q[:,0]/D,i,dec/abs(E)
    def answers(s):
        on=s.solve(s.uN.copy(),"on")[0]; off=s.solve(s.uN.copy(),"off")[0]; o=[]
        for nm,u0 in (("Newton",s.uN),("key long",on),("key short",off),("weak",0.02*s.uN)):
            u,E,w,X,q,i,dc=s.solve(u0.copy()); o.append((nm,u,E,w,X,i,dc))
        return o
    def dipole(s,u):
        """lowest (lambda + 2 k^2/V) among waves a(r) cos(theta) on the round answer u; same normalisation as solve()"""
        s.parts(u); X,sX,e,eu,eX,euu,eXX,euX,y=s.keep; N=len(s.f); r=s.f; dr=s.dr; Lc=1000.
        # a on faces r_f; derivative on faces by central differences, a(0)=0
        Dm=(np.diag(np.ones(N-1),1)-np.diag(np.ones(N-1),-1))/(2*dr); Dm[-1]=0; Dm[-1,-1]=1/dr; Dm[-1,-2]=-1/dr
        L2=(np.diag(np.ones(N-1),1)+np.diag(np.ones(N-1),-1)-2*np.eye(N))/dr**2+(2/r)[:,None]*Dm-np.diag(2/r**2)
        rr,qq=r[:,None],r[None]; kap=rr*qq/Lc**2; i1=((1+np.exp(-2*kap))/kap-(1-np.exp(-2*kap))/kap**2)/2          # exp(-kap) i_1(kap)
        C1=(2*np.pi*Lc**2)**-1.5*4*np.pi*qq**2*np.exp(-(rr-qq)**2/(2*Lc**2))*i1*dr
        P=Dm; T=np.diag(1/r); PC1=Dm@C1; TC1=T@C1; w=s.Vf; n=s.n; q3=lambda A,c,B: A.T@((w*c)[:,None]*B)
        Ax=np.maximum(np.abs(X),1e-9)
        cr=2*Wpp(y)+n*euu; ct=2*Wp(y)/y+n*s.euo                                                                # radial (cos^2 -> 1/3), transverse (sin^2 -> 2/3)
        Hs=(1/3)*(q3(L2,8/s.V*np.ones(N),L2)+q3(P,cr,P)+q3(PC1,n*eXX,PC1)+q3(P,n*euX*np.sign(u)*sX,PC1)+q3(PC1,n*euX*np.sign(u)*sX,P))+(2/3)*(q3(T,ct,T)+q3(TC1,n*eX/Ax,TC1))
        M=(1/3)*q3(P,np.ones(N),P)+(2/3)*q3(T,np.ones(N),T)
        from scipy.linalg import eigh
        return float(eigh(0.5*(Hs+Hs.T)/4,0.5*(M+M.T),eigvals_only=True,subset_by_index=[0,0])[0])
