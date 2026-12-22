# method 2: energy quadrature only (no ODE solver)
from core import *
from numpy.polynomial.legendre import leggauss
X,W=leggauss(200); X=(X+1)/2; W=W/2
def phi(d,GM,K,mu,L,on):
    p=-GM/d-LAM*d*d/2+L*L/(2*d*d)
    if on: p=p+GM*K*np.exp(-mu*d)/d
    return p
class Leg:
    def __init__(s,d,v,GM,K,mu,L,on):
        s.p=(GM,K,mu,L,on); s.E=v*v/2+phi(d,*s.p)
        s.w=lambda r: 2*(s.E-phi(r,*s.p))
        s.d=d; s.v=v
        # turning points: bracket from d with a fine log grid
        lo=d*np.geomspace(1,1e-7,6000)[1:]; hi=d*np.geomspace(1,30,6000)[1:]
        def first(gr):
            q=s.w(gr); i=np.where(q<0)[0]
            if not len(i): return None
            i=i[0]; a=d if i==0 else gr[i-1]
            if i==0 and s.w(d)<=0: return d
            return brentq(s.w,gr[i],a,xtol=1e-13*d,rtol=1e-14)
        s.per=(first(lo) if L>0 else 0.0); s.apo=first(hi)
    def tm(s,a,b,ta=False,tb=False):
        """time a->b; ta/tb flag that end is a turning point (or r=0)"""
        if b<=a: return 0.
        if ta and tb:
            th=X*np.pi/2; r=a+(b-a)*np.sin(th)**2; dr=(b-a)*2*np.sin(th)*np.cos(th)*np.pi/2
        elif ta: r=a+(b-a)*X**2; dr=(b-a)*2*X
        elif tb: r=b-(b-a)*X**2; dr=(b-a)*2*X
        else:
            r=a+(b-a)*X; dr=(b-a)*np.ones_like(X)
        q=s.w(r); q=np.where(q>0,q,1e-300)
        return float(np.sum(W*dr/np.sqrt(q)))
    def tseg(s,a,b):
        # robust: split near turning points
        if b<=a: return 0.
        m=np.sqrt(a*b) if a>0 else .3*b
        ta=(s.per is not None) and abs(a-s.per)<=1e-12*max(b,1); tb=(s.apo is not None) and abs(b-s.apo)<=1e-12*b
        pr=s.per if s.per is not None else 0.
        def F(r): # time from reference periapsis/zero to r
            return 0
        # use substitution anchored at per (sqrt) and apo (sqrt) always
        t=0.
        # lower half anchored at per
        ua,ub=np.sqrt(max(a-pr,0)),np.sqrt(m-pr); u=ua+(ub-ua)*X; r=pr+u*u
        q=s.w(r); t+=np.sum(W*(ub-ua)*2*u/np.sqrt(np.where(q>0,q,1e300)))
        if s.apo is not None:
            ua,ub=np.sqrt(max(s.apo-b,0)),np.sqrt(s.apo-m); u=ua+(ub-ua)*X; r=s.apo-u*u
        else:
            ua,ub=np.sqrt(m),np.sqrt(b); u=ua+(ub-ua)*X; r=u*u
        q=s.w(r); t+=np.sum(W*(ub-ua)*2*u/np.sqrt(np.where(q>0,q,1e300)))
        return float(t)
    def toper(s):  # time since last periapsis
        if s.per is None: return np.inf
        if s.v>=0: return s.tseg(s.per,s.d)
        if s.apo is None: return np.inf
        return s.tseg(s.per,s.apo)+s.tseg(s.d,s.apo)
    def goback(s,tau):
        if s.v>=0:
            if s.toper()<tau: return None
            x=brentq(lambda r:s.tseg(r,s.d)-tau,max(s.per,1e-9),s.d,xtol=1e-10); return x,np.sqrt(max(s.w(x),0))
        top=s.apo if s.apo is not None else s.d*30
        ta=s.tseg(s.d,top)
        if ta>=tau:
            x=brentq(lambda r:s.tseg(s.d,r)-tau,s.d,top,xtol=1e-10); return x,-np.sqrt(max(s.w(x),0))
        if s.apo is None: return None
        tau-=ta
        if s.tseg(s.per,s.apo)<tau: return None
        x=brentq(lambda r:s.tseg(r,s.apo)-tau,max(s.per,1e-9),s.apo,xtol=1e-10); return x,np.sqrt(max(s.w(x),0))
def tper(d,v,GM,K,mu,L,lbon):
    if lbon==0: return Leg(d,v,GM,K,mu,L,False).toper()
    a=Leg(d,v,GM,K,mu,L,True)
    if lbon>1e6: return a.toper()
    g=a.goback(lbon)
    if g is None: return a.toper()
    return lbon+Leg(g[0],g[1],GM,K,mu,L,False).toper()
def sroot(f,x0,rel=.02):
    a,b=sorted((x0*(1-rel),x0*(1+rel))); return brentq(lambda x:min(f(x),1e4)-T0,a,b,xtol=1e-10)
