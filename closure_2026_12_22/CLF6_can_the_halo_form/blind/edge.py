"""Edge of the static halo by CLF3's definition: law inside R, no charge outside, u = u1(S) at R, flux and Xi
continuous, Xi to 0 far away. Outside, solve for the decaying branch by shooting inward from a far point (stable
that way) and match. Also the height of the potential and the energies of the law's halo (hand argument)."""
import numpy as np, sys
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
G=4.49850e-12
def eta0(u1,th):
    c=u1*u1/(1+u1)
    if u1<1e-3: return th*(2/3*u1**3-0.75*u1**4)
    return th*(c-np.log1p(c)+c*(u1-c)-((u1*u1/2-u1+np.log1p(u1))-(c*c/2-c+np.log1p(c))))
lu=np.linspace(-25,8,8000); 
def make(th):
    lS=np.array([0.5*np.log(2*eta0(np.exp(x),th)) for x in lu]); return lambda S: np.exp(np.interp(np.log(S),lS,lu)), lambda u: np.exp(np.interp(np.log(u),lu,lS))
def uofF(F,S,th,U1):
    u1=U1(S); c=u1*u1/(1+u1)
    if F<=(1-th)*c/(1+c): x=F/(1-th); return x/(1-x),1.0
    if F>=u1/(1+u1): return F/(1-F),0.0
    # u/(1+u) - th c + th u^2/(1+u) = F  -> th u^2 + u(1-A) - A = 0, A=F+th c
    A=F+th*c; u=(-(1-A)+np.sqrt((1-A)**2+4*th*A))/(2*th); return u,(u1-u)/(u1-c)
def outside(R,mu,th,U1,amp):
    """integrate inward from R+14 lengths; y = chi, F"""
    r1=R+14/mu; k=mu   # far out u1 ~ S^(2/3) >> u ~ S >> u1^2, so F = u and the length is 1/mu
    chi1=amp*np.exp(-14)*R/r1; F1=chi1*(k+1/r1)
    def f(r,y):
        S=mu*max(y[0],1e-300); u,W=uofF(max(y[1],0),S,th,U1); return [-u,-mu*S*W-2*y[1]/r]
    s=solve_ivp(f,(r1,R),[chi1,F1],rtol=1e-7,atol=1e-14); return s.y[:,-1]
def Mbr(r,Mb,Rd,body=0): x=r/Rd; return Mb*(1-(1+x+(x*x/2 if body else 0))*np.exp(-x))
def edge(Mb,mu,a0,th,body=0):
    U1,SU=make(th); Rd=3.2*(Mb/1e10)**.35
    def mis(R):
        gb=G*Mbr(R,Mb,Rd,body)/R**2; g=(gb+np.sqrt(gb*gb+4*a0*gb))/2; u=g/a0; S=SU(u); chi=S/mu; F=u/(1+u)
        # find amplitude giving chi(R)
        h=lambda la: np.log(outside(R,mu,th,U1,np.exp(la))[0]/chi)
        la=brentq(h,np.log(chi)-4,np.log(chi)+5,xtol=1e-6); return outside(R,mu,th,U1,np.exp(la))[1]-F
    Rs=np.geomspace(2*Rd,600,24); v=[]
    for R in Rs:
        try: v.append(mis(R))
        except Exception: v.append(np.nan)
    v=np.array(v); roots=[brentq(mis,Rs[i],Rs[i+1]) for i in range(23) if v[i]*v[i+1]<0]
    return roots
if __name__=="__main__":
    for nm,a in (("canonical",9.3603e-11),("alt",1.1312e-10)):
        for mu in (6.3,10):
            for th in (.8,.5):
                a0=a*3.227358e7; Mb=2e10; ro=edge(Mb,mu*1e-3,a0,th); R=ro[-1] if ro else float('nan'); Rd=3.2*2**.35
                gb=G*Mbr(R,Mb,Rd)/R**2; g=(gb+np.sqrt(gb*gb+4*a0*gb))/2; q=(g-gb)*R*R/G
                print(nm,mu,th,"roots",np.round(ro,2),"charge/Mb %.2f"%(q/Mb),flush=True)
