"""ECS2R check D: Theorem 1 on round clouds of cold dust (units G = c = M = 1), a program of my own.
Cloud: R(r,0) = r, edge r = b, 2m(r) = (2 + 6/n) x^3 (1 - 3 x^n/(n+3)), x = r/b (density falls like 1 - x^n); n = 0 here means: even ball.
Even slices through the centre at the centre's proper time t_c - e, followed outward as they are (no time stepping):
  dt/dr = R' tanh X ,  dX/dr = - Rdot' - 2 (R'/R)(Rdot + tanh X) ,  X = lean against the dust.   Outside: Schwarzschild in falling time.
Far time T(e) is the static time at infinity. Light from the centre at the same moment: Bondi time u(e).
Theorem 1 asks: last light exists (u bounded)  ==>  T(e) bounded. F3 fails (u without bound): it says nothing."""
import sys, numpy as np
from scipy.integrate import solve_ivp, quad
def cloud(n,b):
    q = 1.0 if n==0 else (n+3.0)/n; tc = (2/3)*b**1.5/np.sqrt(2*q)
    def sh(r):
        x = r/b
        if n==0: return 2*x**3, 6*x**3/r, 0.0, 0.0
        U = 3*x**n/(n+3); F = 2*q*x**3*(1-U); dF = F*(3/r - n*U/r/(1-U))
        return F, dF, tc*np.expm1(-0.5*np.log1p(-U)), tc*0.5*n*U/r*(1-U)**-1.5
    def geo(r,d):                     # d = t - t_c
        F,dF,ds,dds = sh(r); D = ds-d
        R = (1.5*np.sqrt(F)*D)**(2/3); v = np.sqrt(F/R); Rp = R*dF/(3*F) + v*dds
        return F,R,v,Rp,-0.5*np.sqrt(R/F)*(dF/R - F*Rp/R**2)
    return tc,sh,geo
off = lambda R: 2*np.sqrt(2*R) + 2*np.log((np.sqrt(R)-np.sqrt(2))/(np.sqrt(R)+np.sqrt(2)))     # falling time minus static time
def start(n,b,tc,sh,e):
    a = (e/tc)**(2/3)                 # scale factor at the centre
    size = e/a                        # shells this far out feel the curvature; shells of other age sit at (e/t2)^(1/n)
    if n: size = min(size, b*(e/tc*2*(n+3)/3)**(1/n))
    return 1e-4*size
def slice_(n,b,e):
    tc,sh,geo = cloud(n,b); r0 = start(n,b,tc,sh,e); F,R,v,Rp,Rdp = geo(r0,-e); H = -v/R
    def f(l,y):
        r = np.exp(l); F,R,v,Rp,Rdp = geo(r,y[0]); th = np.tanh(y[1]); return [r*Rp*th, r*(-Rdp - 2*(Rp/R)*(-v+th))]
    hit = lambda l,y: geo(np.exp(l),y[0])[1]-0.5*R0
    R0 = R; hit.terminal = True
    s = solve_ivp(f,[np.log(r0),np.log(b)],[-e-0.5*H*R*R,-H*R],method='DOP853',rtol=1e-11,atol=1e-13,events=hit)
    if s.status!=0 or not np.isfinite(s.y).all(): return None
    d,X = s.y[:,-1]; F,R,v,Rp,Rdp = geo(b,d); C = -R*R*(np.sinh(X)-v*np.cosh(X)); Redge = R
    # outside: follow the slice by its own length in falling time; the radius may first fall and then grow again
    def g(l,y):
        R,t,X = y; v = np.sqrt(2/R); return [np.cosh(X)-v*np.sinh(X), np.sinh(X), -np.cosh(X)*v/(2*R)-2*(np.sinh(X)-v*np.cosh(X))/R]
    far = lambda l,y: y[0]-max(8.0,1.2*Redge)
    near = lambda l,y: y[0]-min(0.05,0.5*Redge)
    far.terminal = near.terminal = True
    o = solve_ivp(g,[0,1e4],[R,tc+d,X],method='DOP853',rtol=1e-11,atol=1e-13,events=(far,near))
    if o.status!=1 or len(o.t_events[0])==0: return None
    Rm,t,_ = o.y[:,-1]; p = lambda z: -C/((1-2*z)*np.sqrt((1-2*z)+C*C*z**4))      # dT/dR dR with z = 1/R
    return t-off(Rm)+quad(p,0,1/Rm,epsabs=1e-12,epsrel=1e-12)[0], C, Redge
def light(n,b,e):
    tc,sh,geo = cloud(n,b); r0 = start(n,b,tc,sh,e); R = geo(r0,-e)[1]
    f = lambda l,y: [np.exp(l)*geo(np.exp(l),y[0])[3]]
    hole = lambda l,y: geo(np.exp(l),y[0])[1]-geo(np.exp(l),y[0])[0]*(1+1e-9)     # R = 2m: the ray is trapped
    hole.terminal = True
    s = solve_ivp(f,[np.log(r0),np.log(b)],[-e+R],method='DOP853',rtol=1e-11,atol=1e-13,events=hole)
    if s.status!=0: return None
    d = s.y[0,-1]; R = geo(b,d)[1]; return None if R<=2 else tc+d-off(R)-R-2*np.log(R/2-1)
if __name__=="__main__":
    def row(n,b,es):
        tc = cloud(n,b)[0]; print("\n%s, b = %g (centre's singular point at its own time t_c = %.5f)" % ("even ball" if n==0 else "density 1 - x^%g"%n, b, tc))
        for e in es:
            s,u = slice_(n,b,e*tc), light(n,b,e*tc)
            print("   centre at t_c (1 - %.0e):  far time T = %s   light from there: %s" % (e, "no slice to infinity" if s is None else "%12.5f  (pull C = %.5f, edge at R = %.4f)"%s, "stays in the hole" if u is None else "last Bondi time so far %.5f"%u))
    for a in sys.argv[1:]:
        n,b,lo = a.split(','); row(int(n),float(b),[10.0**-k for k in range(1,int(lo)+1)])
    print("\nOrdinary holes: nothing is met. The last centre time that has a slice to infinity is t_c (1 - e*); T just before it:")
    for n,b in ((0,10.0),(0,30.0),(2,10.0),(2,14.0)):
        tc = cloud(n,b)[0]; lo,hi = 1e-3,0.6
        for _ in range(46):
            m = np.sqrt(lo*hi); ok = slice_(n,b,m*tc); lo,hi = (lo,m) if ok else (m,hi)
        q = [slice_(n,b,(hi*(1+10.0**-k))*tc) for k in (2,4,6,8,10)]
        print("   n = %d, b = %g: e* = %.8f ; T = %s ; pull C -> %.6f (known: 3 sqrt3/4 = 1.299038)" % (n,b,hi,"  ".join("%.3f"%z[0] for z in q),q[-1][1]))
    print("\nAcross the line between 'seen from far' and 'just hidden' (n = 2; the line is at b = 25.93783):")
    for b in (40.0,30.0,27.0,26.2,26.0,25.95,25.94,25.935,25.9,25.5,24.0,20.0,16.0,14.5):
        tc = cloud(2,b)[0]; T = slice_(2,b,1e-9*tc); u = light(2,b,1e-9*tc)
        print("   b = %-7g slices stop at far time T = %s ; last light: %s" % (b, "%.5f"%T[0] if T else "none", "Bondi time %.4f"%u if u is not None else "never gets out (a hole, null infinity complete)"))
