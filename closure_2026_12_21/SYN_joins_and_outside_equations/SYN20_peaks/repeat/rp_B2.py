"""Part B checks: (1) dU/dMb with the fold moving, against Phi averaged over the body; (2) convergence of the quadratures."""
import rp_B as B, numpy as np
from rp_core import E,TP
def Utot(Mb,Mh,D):
    lm=np.log(Mh/Mb); g=lambda be:-(2*np.arctanh(np.sqrt(1-4/be)))-lm-be*(1/(1+np.exp(2*np.arctanh(np.sqrt(1-4/be))))-.5)
    sc=D*D/B.brentq(g,4.0000001,4*(10+4*abs(lm)),xtol=1e-14,rtol=1e-14)-B.W2; sb,wb=B.nodes(sc,1e-6,1e9*D*D); sh,wh=B.nodes(None,1e-6,1e9*D*D); u=0
    for w,s,ws in (("body",sb,wb),("host",sh,wh)): P=B.peakset(Mb,Mh,D,w,s); u-=(ws*P["rho"]**2*s**1.5*E(P["rho"]*np.sqrt(s),1)[0]*P["ap"]*P["aq"]**2).sum()
    return u,sb,wb,sh,wh
for y,H,D in ((1.,1.,10.),(.01,10.,10.)):
    Mh=H*y*D*D; m=1e-4*y; a=Utot(y+m,Mh,D); b=Utot(y-m,Mh,D); _,sb,wb,sh,wh=Utot(y,Mh,D)
    r,wr=B.panels(np.linspace(0,.8,9)); q,wq=np.polynomial.legendre.leggauss(16); X=np.outer(r,q).ravel(); Y2=np.outer(r*r,1-q*q).ravel(); w=np.outer(wr*TP*r*r*np.exp(-r*r/2/B.W2)/(TP*B.W2)**1.5,wq).ravel()
    ph=sum(B.phi(B.peakset(y,Mh,D,n,s),s,ws,X,Y2) for n,s,ws in (("body",sb,wb),("host",sh,wh)))
    print(f"y={y} H={H} D={D}: dU/dMb brute {(a[0]-b[0])/2/m:.6f}, Phi averaged over the body {w@ph:.6f}")
c0=B.case(1.,1.,10.)[3]; B.mu,B.wm=np.polynomial.legendre.leggauss(96); B.wm=B.wm/2; B.x16,B.w16=np.polynomial.legendre.leggauss(28); print("finer quadrature, y=1 H=1 D=10:",c0,B.case(1.,1.,10.)[3])
