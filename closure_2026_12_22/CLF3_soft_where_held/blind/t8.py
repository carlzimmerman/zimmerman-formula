from core import *
from t1b import fam
from scipy.integrate import quad
import warnings;warnings.filterwarnings('ignore')
th,mu,ft=.8,.01,'can';k=Key(th);a0=A0[ft]
def Hu(u,S,k=k):return Jp(u)+k.all(u,S)[0]
def uinv(q,S,k=k):return brentq(lambda u:Hu(u,S,k)-q,0,q+sqrt(q)*2+1,xtol=1e-15) if q>0 else 0.
def etaS(u,S,k=k):return k.all(u,S)[3]
print('--- (d) overfull halos: held charge beyond Rmax (u<u1), M=1e10')
def over(lnA,R2,tol=1e-9):
    s=outer(k,mu,lnA,rtol=1e-8);
    if R2<=s.t[-1]:return None
    S,u=np.exp(s.sol(R2))
    # held inward: Y=r^2 Hu, dY/dr=mu r^2 etaS
    def f(r,y):
        u=uinv(y[1]/r**2,y[0]);return[-mu*u,mu*r*r*etaS(u,y[0])]
    def ev(r,y):return uinv(y[1]/r**2,y[0])-k.u1(y[0])*(1-1e-9)
    ev.terminal=True
    z=solve_ivp(f,[R2,R2/50],[S,R2**2*Hu(u,S)],rtol=1e-6,atol=1e-10,events=ev,dense_output=True)
    # charge density at the edge and minimum
    def FF(r):
        S,Y=z.sol(r);return r*r*uinv(Y/r**2,S)
    mn=min((FF(r*1.0001)-FF(r*.9999))/(2e-4*r)/r**2 for r in np.linspace(z.t[-1]*1.001,R2*.999,40)) # total charge source = d(r^2 u - Y)/dr + ... see report
    return z.t[-1],z.y[1,-1],mn,u,S,R2**2*u

H=halo(th,mu,1e10,ft)
for fR in(1.05,1.3,2):
    R2=fR*H['R'];p=None
    for a in np.linspace(H['lnA']-.6,H['lnA']+1.2,19):
        try:q=over(a,R2)
        except Exception:q=None
        if q is None or q[1]<=0:p=None;continue
        v=log(q[1]/H['x0'])
        if p and p[1]*v<=0:
            try:
                a=brentq(lambda a:log(over(a,R2)[1]/H['x0']),p[0],a,xtol=1e-4);q=over(a,R2)
                print('R2/R %.2f law kept to %.2f kpc, u,S at edge %.4f %.4f, Mtot/Mb %.2f, min charge density %.2e, lnA shift %.3f'%(fR,q[0],q[3],q[4],q[5]/H['x0'],q[2],a-H['lnA']));break
            except Exception as e:print(fR,repr(e))
        p=(a,v)
    else:print(fR,'none found')
