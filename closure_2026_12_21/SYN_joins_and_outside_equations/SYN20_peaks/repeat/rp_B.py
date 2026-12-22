"""Blind repeat, part B: two Gaussian balls (sd 0.1), full variation with peak shift, folds treated by s = sc(1-v^2). G=a0=1, k=1."""
from rp_core import *
from scipy.optimize import brentq
W2=.01; x16,w16=np.polynomial.legendre.leggauss(16)
def panels(e): e=np.asarray(e); h=np.diff(e)/2; return ((e[1:]+e[:-1])[:,None]/2+h[:,None]*x16).ravel(),(h[:,None]*w16).ravel()
def root(lm,be,which):
    """maximum (tau = logit of x/D) of the two-Gaussian density; lm = ln(host/body), be = D^2/sigma^2"""
    f=lambda t:t-lm-be*(1/(1+np.exp(-t))-.5)
    if be>4:
        c=np.arctanh(np.sqrt(1-4/be))*2                 # turning points of f at tau=-c,+c
        if which=="body": return brentq(f,-be/2+lm-5,-c,xtol=1e-14,rtol=1e-14) if f(-c)>=0 else None
        return brentq(f,c,be/2+lm+5,xtol=1e-14,rtol=1e-14) if f(c)<=0 else None
    return brentq(f,-abs(lm)-be-5,abs(lm)+be+5,xtol=1e-14,rtol=1e-14) if which=="host" else None
def nodes(sc,smin,smax):
    """quadrature in s (weights ds); beyond and below the fold sc"""
    n=lambda a,b:max(4,int(np.ceil(np.log(b/a)/.35)))
    if sc is None: l,w=panels(np.linspace(np.log(smin),np.log(smax),n(smin,smax)+1)); return np.exp(l),w*np.exp(l)
    l,w=panels(np.linspace(np.log(smin),np.log(sc/2),n(smin,sc/2)+1)); v,wv=panels(np.linspace(0,np.sqrt(.5),9)); return np.concatenate([np.exp(l),sc*(1-v*v)]),np.concatenate([w*np.exp(l),wv*2*v*sc])
def peakset(Mb,Mh,D,which,s):
    """arrays at the peak: position p, density, a_par, a_perp, third derivative"""
    sg=s+W2; lm=np.log(Mh/Mb); tau=np.array([root(lm,D*D/q,which) for q in sg]); t=1/(1+np.exp(-tau)); t1=1/(1+np.exp(tau)); p=D*t; d1=p/np.sqrt(sg); d2=-D*t1/np.sqrt(sg)
    nb=Mb*(TP*sg)**-1.5; nh=Mh*(TP*sg)**-1.5; r1=nb*np.exp(-d1*d1/2); r2=nh*np.exp(-d2*d2/2); rho=r1+r2; u1,u2=r1/rho,r2/rho
    xx=(u1*(d1*d1-1)+u2*(d2*d2-1))/sg; xxx=(u1*(3*d1-d1**3)+u2*(3*d2-d2**3))/sg**1.5
    return dict(p=p,rho=rho,ap=-s*xx,aq=s/sg,xx=xx,xxx=xxx)
def one(M,s,x0): sg=s+W2; o=1+0*s; return dict(p=x0*o,rho=M*(TP*sg)**-1.5,ap=s/sg,aq=s/sg,xx=-1/sg,xxx=0*s)
def phi(P,s,ws,X,Y2):
    """potential at points (X, perp^2=Y2), arrays; sum over s"""
    e,eps=E(P["rho"]*np.sqrt(s),1); D=P["ap"]*P["aq"]**2; dD=P["aq"]**2*(-s*P["xxx"]); X=X[:,None]; Y2=Y2[:,None]; dx=P["p"]-X
    K=(TP*s)**-1.5*np.exp(-(dx*dx+Y2)/2/s); F=P["rho"]**2*s**1.5*e
    br=(2+eps)*D+D*(-(dx*dx/s-1)/P["ap"]-(Y2/s-2)/P["aq"]-3)+dD*(dx/s)/P["xx"]
    return -(ws*K*F/P["rho"]*br).sum(1)
mu,wm=np.polynomial.legendre.leggauss(48); wm=wm/2
def meanpull(ph,r=1.,h=2e-3):
    m=lambda q:wm@ph(q*mu,q*q*(1-mu*mu)); return (8*(m(r+h)-m(r-h))-(m(r+2*h)-m(r-2*h)))/12/h
def setup(y,H,D,fold=True):
    Mb,Mh=y,H*y*D*D; lm=np.log(Mh/Mb); smax=1e9*D*D; g=lambda be:-(2*np.arctanh(np.sqrt(1-4/be)))-lm-be*(1/(1+np.exp(2*np.arctanh(np.sqrt(1-4/be))))-.5)
    be=brentq(g,4.0000001,4*(10+4*abs(lm))); sc=D*D/be-W2
    sb,wb=nodes(sc,1/120.,smax); sh,wh=nodes(None,(D-1)**2/120.,smax)
    return Mb,Mh,sc,sb,wb,sh,wh
def case(y,H,D):
    Mb,Mh,sc,sb,wb,sh,wh=setup(y,H,D); PB=peakset(Mb,Mh,D,"body",sb); PH=peakset(Mb,Mh,D,"host",sh); PH0=one(Mh,sh,D)
    s1,w1=nodes(None,1/120.,1e9); al=meanpull(lambda X,Y:phi(one(Mb,s1,0.),s1,w1,X,Y))
    tot=meanpull(lambda X,Y:phi(PB,sb,wb,X,Y)+phi(PH,sh,wh,X,Y)-phi(PH0,sh,wh,X,Y)); return sc,al,tot,100*(tot/al-1)
def U(ms,D,s,ws,starts):
    """-Int F D over the peaks reached from the starts, with a speck: ms = list of (mass, x, y, own variance)"""
    tot=0
    for q,w,x0 in zip(s,ws,starts):
        X=np.array([x0,0.])
        for _ in range(40):
            rho=0;g=np.zeros(2);h=np.zeros((2,2));zz=0
            for m,a,b,v in ms:
                c=q+v;d=X-np.array([a,b]);r=m*(TP*c)**-1.5*np.exp(-(d@d)/2/c);rho+=r;g+=-d/c*r;h+=(np.outer(d,d)/c/c-np.eye(2)/c)*r;zz+=-r/c
            st=np.linalg.solve(h,g);X=X-st
            if abs(st).max()<1e-13*max(1,D):break
        tot-=w*rho**2*q**1.5*E(rho*np.sqrt(q),1)[0]*np.linalg.det(-q*h/rho)*(-q*zz/rho)
    return tot
if __name__=="__main__":
    print("check of Phi by adding a speck +-m (peaks followed off axis), body y=1, H=1, D=10; s well below the fold for the body's peak, all s for the host's")
    Mb,Mh,sc,sb,wb,sh,wh=setup(1.,1.,10.); k=sb<.9*sc; PB=peakset(Mb,Mh,10.,"body",sb[k]); PH=peakset(Mb,Mh,10.,"host",sh)
    for X,Y in ((.6,.8),(-.8,.6),(3.,2.)):
        for nm,P,s,w in (("body",PB,sb[k],wb[k]),("host",PH,sh[sh<1e5],wh[sh<1e5])):
            Q={a:b[:len(s)] for a,b in P.items()}; m=1e-4; u=[U([(Mb,0,0,W2),(Mh,10.,0,W2),(sg*m,X,Y,0.)],10.,s,w,Q["p"]) for sg in (1,-1)]
            print(f"  ({X},{Y}) {nm}: brute {(u[0]-u[1])/2/m:.7f}  Phi {phi(Q,s,w,np.array([X]),np.array([Y*Y]))[0]:.7f}")
    print("B. change of the body's own mean extra pull at r=1")
    for y,H,D in ((1,1,10),(1,1,30),(1,1,100),(.01,10,10),(.01,10,100)):
        sc,al,tot,c=case(float(y),float(H),float(D)); print(f"  y={y:<5g} H={H:<3g} D={D:<4g} fold at s={sc:.4g}: alone {al:.6e} with host {tot:.6e}  change {c:+.3f} per cent",flush=True)
