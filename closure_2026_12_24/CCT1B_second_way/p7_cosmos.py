"""Question 4: scalar ripples of an expanding universe with the push off. Cold matter 0.315, Lambda 0.685, H0 = 67.4, no radiation.
Unitary gauge h_ij = a^2 (1+2 zeta), N = 1+al, N_i = d_i beta, dust u_i = d_i s. kk = k^2/a^2, R = 4 pi G rho, c1 = 1+3 lam/2:
  X = c1 dK = 3 R s + kk beta
  zeta' = H al + R s - lam dK/2 ; s' = -al ; delta' = -dK - 3 H al + kk s ; beta' = -H beta - al - zeta
  H X + kk zeta + (c_a/2) kk al = R delta         (energy)       ;  3 H^2 c1 = 2 R + Lambda
The time derivative of the energy equation gives, without approximation (checked below by algebra),
  al' = -H al + lam X/(c_a c1) ;  X' = -3 H X - (3R+kk) al - kk zeta
so for every length the extra ripple swings with w^2 = lam (kk+3R)/(c_a c1) > 0.
c_a = 0: X = 0, kk zeta = R delta, al = -R delta/(kk+3R).
Reported: D = delta - 3 H s, the density ripple on the matter's own slices."""
import numpy as np, sympy as sp
from scipy.integrate import solve_ivp
PRE=4.0      # the runs with c_a > 0 start PRE e-folds before z = 1000 on the slaved growing solution, D is read at z = 1000 and at 0
Om=0.315; OL=0.685; c=299792.458; H0=67.4/c       # 1/Mpc
def bg(a,lam):
    # same matter and Lambda; H is lower by sqrt(1/c1)
    c1=1+1.5*lam; H=H0*np.sqrt((Om/a**3+OL)/c1); return H,1.5*H0**2*Om/a**3,c1
def algebra():
    H,R,kk,al,ze,s,X,la,ca,Rd=sp.symbols('H R kk al zeta s X lam c_a Rd'); c1=1+3*la/2
    beta=(X-3*R*s)/kk; dK=X/c1; delta=(H*X+kk*ze+ca*kk*al/2)/R
    Hd=-R/c1; Rdot=-3*H*R; kd=-2*H*kk
    zd=H*al+R*s-la*dK/2; sd=-al; dd=-dK-3*H*al+kk*s; bd=-H*beta-al-ze
    Xd=3*Rdot*s+3*R*sd+kd*beta+kk*bd
    ad=sp.solve(sp.expand(Hd*X+H*Xd+kd*ze+kk*zd+ca/2*(kd*al)+ca/2*kk*sp.Symbol('ad')-Rdot*delta-R*dd),sp.Symbol('ad'))[0]
    return sp.simplify(ad-(-H*al+la*X/(ca*c1))),sp.simplify(Xd-(-3*H*X-(3*R+kk)*al-kk*ze))
def rhs0(x,v,k,lam):
    a=np.exp(x); H,R,c1=bg(a,lam); kk=(k/a)**2; d,s=v; al=-R*d/(kk+3*R); return [(-3*H*al+kk*s)/H,-al/H]
def D0f(v,a,lam): return v[0]-3*bg(a,lam)[0]*v[1]
def grow0(k,lam,a0=1/1001.):
    x0=np.log(a0); xs=x0-14
    sol=solve_ivp(rhs0,[xs,0],[1.0,0.0],args=(k,lam),rtol=1e-12,atol=1e-30,method='DOP853',dense_output=True)
    v0=sol.sol(x0); v1=sol.sol(0.0); n=D0f(v0,a0,lam); return sol.sol(x0-PRE)/n, D0f(v1,1.,lam)/n
def mat(x,k,lam,ca):
    """state al, X, zeta, s ; per e-fold"""
    a=np.exp(x); H,R,c1=bg(a,lam); kk=(k/a)**2
    return np.array([[-H,lam/(ca*c1),0,0],[-(3*R+kk),-3*H,-kk,0],[H,-lam/(2*c1),0,R],[-1,0,0,0]])/H
def scal(k,lam,ca): return np.array([1,k*np.sqrt(ca/lam),1,1/k])
def fundamental(k,lam,ca,n,x0,hist=False):
    from scipy.linalg import expm
    xs=np.linspace(x0,0,n+1); d=xs[1]-xs[0]; U=np.eye(4); S=scal(k,lam,ca); g=np.sqrt(3)/6; out=[]
    for i in range(n):
        m=0.5*(xs[i]+xs[i+1]); A=mat(m-g*d,k,lam,ca)*S/S[:,None]; B=mat(m+g*d,k,lam,ca)*S/S[:,None]
        U=expm(0.5*d*(A+B)+np.sqrt(3)/12*d*d*(B@A-A@B))@U
        if hist and i%hist==0: out.append((xs[i+1],U.copy()))
    return U,S,out
def Dend(e,k,lam,ca,a=1.):
    H,R,c1=bg(a,lam); kk=(k/a)**2; return (H*e[1]+kk*e[2]+ca/2*kk*e[0])/R-3*H*e[3]
def start(k,lam,ca,v0,a0):
    """c_a=0 growing solution, X put to its slaved value (no ringing to first order)"""
    f=lambda a,v: -bg(a,lam)[1]*v[0]/((k/a)**2+3*bg(a,lam)[1])
    H,R,c1=bg(a0,lam); al=f(a0,v0); h=1e-4; r=rhs0(np.log(a0),v0,k,lam); v1=np.array(v0)+h*np.array(r); dal=(f(a0*np.exp(h),v1)-al)/h*H
    return np.array([al,ca*c1/lam*(dal+H*al),R*v0[0]/(k/a0)**2,v0[1]])
if __name__=='__main__':
    lam=1e-3; a0=1/1001.; x0=np.log(a0); xS=x0-PRE; aS=np.exp(xS); NT=4400; NP=int(round(NT*PRE/(-xS)))
    x0=xS*(1-NP/NT); a0=np.exp(x0)      # z=1000 moved to the nearest step
    print("algebra, both must be 0:",algebra())
    print("check: lam=0 growth from z=1000 of ordinary cold matter + Lambda against the closed form")
    from scipy.special import hyp2f1
    g=lambda a: a*hyp2f1(1/3,1,11/6,-OL/Om*a**3); print("   ",grow0(2*np.pi/100,0.0,a0)[1], g(1.)/g(a0))
    print("\nlam=1e-3. growth D(0)/D(z=1000), and [relative difference made by c_a]/c_a")
    print("  length/Mpc  lam=0,c_a=0   c_a=0     c_a: 1e-2     1e-3     1e-4     1e-5 | extra ripple alone started with al=1 (c_a=1e-2, 1e-4, 1e-5): size of al at z=0; a^-1.5 would be %.1e, a^-1 %.1e"%(a0**1.5,a0))
    for L in (1,3,10,30,100,300,1000):
        k=2*np.pi/L; g0=grow0(k,0.0,a0)[1]; v0,gr=grow0(k,lam,a0); row=[]; ext=[]
        for ca in (1e-2,1e-3,1e-4,1e-5):
            U,S,h=fundamental(k,lam,ca,NT,xS,hist=1); st=start(k,lam,ca,v0,aS)/S; e=S*(U@st); b=S*(h[NP-1][1]@st); row.append((Dend(e,k,lam,ca)/Dend(b,k,lam,ca,np.exp(h[NP-1][0]))/gr-1)/ca)
            if ca in (1e-2,1e-4,1e-5):
                w=np.linalg.solve(h[NP-1][1],np.array([1.,0,0,0])); h=h[NP-1:]; q=np.array([[(u@w)[0],(u@w)[1]] for _,u in h]); p=np.abs(q[:,0]); ext.append((p[-300:].max(),p.max()))
        print(f"  {L:6d}     {g0:10.4f}  {gr:10.4f}     "+" ".join(f"{x:8.4f}" for x in row)+"  | "+" ; ".join(f"{e[0]:.1e} (max ever {e[1]:.2f})" for e in ext))
    print("\nconvergence and a second integrator, relative difference to c_a=0:")
    for L,ca in ((100,1e-2),(100,1e-4),(1000,1e-3),(1000,1e-5),(10,1e-3)):
        k=2*np.pi/L; v0,gr=grow0(k,lam,a0); S=scal(k,lam,ca); st=start(k,lam,ca,v0,aS)/S; o=[]
        for m in (1,2):
            U,_,h=fundamental(k,lam,ca,m*NT,xS,hist=1); o.append(Dend(S*(U@st),k,lam,ca)/Dend(S*(h[m*NP-1][1]@st),k,lam,ca,np.exp(h[m*NP-1][0]))/gr-1)
        r=solve_ivp(lambda x,v:(mat(x,k,lam,ca)*S/S[:,None])@v,[xS,0],st,rtol=1e-10,atol=1e-18,method='DOP853',t_eval=[x0,0])
        print(f"   L={L} c_a={ca:.0e}: Magnus {o[0]:.6e} {o[1]:.6e}; direct {Dend(r.y[:,1]*S,k,lam,ca)/Dend(r.y[:,0]*S,k,lam,ca,a0)/gr-1:.6e}  ({r.nfev} calls)")
    print("\na trap: rates of the first-order system in (zeta,s,delta,beta) with its coefficients frozen, L = 1000 Mpc, z = 1000, c_a = 1e-9:")
    k=2*np.pi/1000; a=a0; H,R,c1=bg(a,lam); kk=(k/a)**2; ca=1e-9
    print(f"   frozen in those variables: rate^2/H^2 = {(2*R-lam*kk)/ca/H**2:.3e} (false growth, the time change of H and rho is of the same order); true: w^2/H^2 = {lam*(kk+3*R)/ca/c1/H**2:.3e} > 0, size falls")
