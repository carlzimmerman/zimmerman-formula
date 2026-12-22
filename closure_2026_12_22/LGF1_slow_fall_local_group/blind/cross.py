# bracket (variational upper/lower bound) of the clock interaction energy of two settled lumps, mu=0
from core import *
from numpy.polynomial.legendre import leggauss
A0=1.2e-10*1e-3*KPC   # (km/s)^2/kpc  ASSUMED, not given
print('a0 assumed 1.2e-10 m/s2 =',A0,'(km/s)^2/kpc')
def prof(b,Q,rs=3.):
    gb=lambda r:G*b*r/(r*r+rs*rs)**1.5
    x=lambda r:(-gb(r)+np.sqrt(gb(r)**2+4*gb(r)*A0))/2
    ro=brentq(lambda r:x(r)*r*r/G-Q,.1,1e4)
    return (lambda r:np.where(r<ro,x(r),G*Q/r**2)),ro
def H(D): return -A0*D-A0**2*np.log1p(-D/A0)
def Wf(g): return A0*g-A0**2*np.log1p(g/A0)
xu,wu=leggauss(48); xr,wr=leggauss(24)
def half(Da,Db,d):
    """integrate over half space nearer to a (a at origin, b at z=d)"""
    ed=np.geomspace(.02,60*d,90); up=lo=li=0.
    for i in range(len(ed)-1):
        r=(ed[i]+ed[i+1])/2+(ed[i+1]-ed[i])/2*xr; w=(ed[i+1]-ed[i])/2*wr
        for rr,ww in zip(r,w):
            cm=min(1.,d/2/rr); c=(cm-1)/2+(cm+1)/2*xu; wc=(cm+1)/2*wu
            z=rr*c; R=rr*np.sqrt(1-c*c); rb=np.sqrt(R*R+(z-d)**2)
            da=Da(np.full_like(c,rr)); db=Db(rb)
            ax,az=da*R/rr,da*z/rr; bx,bz=db*R/rb,db*(z-d)/rb
            ga=1/(1-da/A0); gb=1/(1-db/A0)
            S=np.sqrt((ax+bx)**2+(az+bz)**2); gx,gz=ax*ga+bx*gb,az*ga+bz*gb; g=np.hypot(gx,gz)
            sf=H(da)+H(db)
            up+=ww*rr*rr*2*np.pi*np.sum(wc*(H(S)-sf))
            lo+=ww*rr*rr*2*np.pi*np.sum(wc*((ax+bx)*gx+(az+bz)*gz-Wf(g)-sf))
            li+=ww*rr*rr*2*np.pi*np.sum(wc*(ax*bx+az*bz))
    return np.array([up,lo,li])/(4*np.pi*G)
for s in 'AB':
    Q1,Q2=SETS[s]; p1,r1=prof(b1,Q1); p2,r2=prof(b2,Q2)
    print(s,'settled outer radii kpc',round(r1,1),round(r2,1),' sum',round(r1+r2,1))
    for d in (300.,500.,770.,1000.):
        E=[half(p1,p2,x)+half(p2,p1,x) for x in (d*.98,d*1.02)]
        Em=half(p1,p2,d)+half(p2,p1,d); L0=G*Q1*Q2/d
        F=(E[0]-E[1])/(.04*d); 
        print('  d=%4d  E/(GQ1Q2/d): upper %.4f lower %.4f linear-check %.4f | F/(GQ1Q2/d2) up %.4f lo %.4f lin %.4f'%(d,*(Em/L0),*(F/(L0/d))),flush=True)
    # charge that each galaxy can hold against the other's clock push  G Q2/d^2 < G b1/r^2
    for d in (300.,770.,1000.):
        rh1=d*np.sqrt(b1/Q2); rh2=d*np.sqrt(b2/Q1)
        print('  d=%d hold radius g1 %.0f (edge %.0f)  g2 %.0f (edge %.0f)'%(d,rh1,r1,rh2,r2))
