"""Second program for CEP's main case, written from hep-th/0702115 eqs 2.8, 3.1-3.24 and PLAN.md only.
cep.py and CEP/RESULT.md had not been opened when this first ran. Units: Gyr, comoving lengths in the paper's units.
After that first run one bug was mended, in the old Hopkins-Beacom fit after today (star formation held constant for ever); the main case did not change. That mend was finished after cep.py had been read."""
import numpy as np
from scipy.special import hyp2f1, gamma, erfc
from scipy.integrate import quad, cumulative_trapezoid as ct
G=6.6743e-11; c=2.99792458e8; GYR=3.15576e16; MPC=3.0857e22
A0=8.54e-11; NU=1.686
class Cos:
    def __init__(s,h=.674,OL=.685,s8=.811,ob=.0493,ns=.965):
        s.h,s.OL,s.s8=h,OL,s8; H=100e3*h/MPC; s.H=H*GYR
        s.rhoc=3*H*H/(8*np.pi*G); s.rhoL=OL*s.rhoc; s.tL=1/(s.H*OL**.5)
        s.t0=s.tz(0); s.sig=s.sigma(1e7)
        s.unit=c*np.sqrt(G*s.rhoL)
    def tz(s,z): return 2/3*s.tL*np.arcsinh(np.sqrt(s.OL/(1-s.OL))*(1+np.asarray(z,float))**-1.5)
    def zt(s,t): return (s.OL/(1-s.OL))**(1/3)*np.sinh(1.5*np.minimum(t/s.tL,200))**(-2/3)-1
    def sigma(s,M):
        Om=1-s.OL; Gam=Om*s.h
        def T(k): q=k/Gam; return np.log(1+2.34*q)/(2.34*q)*(1+3.89*q+(16.1*q)**2+(5.46*q)**3+(6.71*q)**4)**-.25
        k=np.logspace(-4,5,20000)
        def sg(R):
            x=k*R; W=np.where(x<1e-2,1-x*x/10,3*(np.sin(x)-x*np.cos(x))/x**3)
            return np.sqrt(np.trapz(k**(3+.965)*T(k)**2*W*W,np.log(k)))
        R=(3*M*s.h/(4*np.pi*2.775e11*Om))**(1/3)
        return s.s8*sg(R)/sg(8.)
def D(t,tL):               # growth, normalised so that all vacua agree early (a in the common early units)
    x=np.sinh(1.5*np.minimum(t/tL,200))**2; a=tL**(2/3)*x**(1/3)
    return a*hyp2f1(1/3,1,11/6,-x)
def tau(t,tL):             # conformal time LEFT, by eq 3.7
    a3=np.sinh(1.5*np.minimum(t/tL,200))**2
    return tL**(1/3)*a3**(-1/3)*hyp2f1(1/3,.5,4/3,-1/a3)
TAU0=gamma(1/3)*gamma(1/6)/(3*gamma(.5))
# star kernel eq 3.14-3.21
def kernel(age):
    mm=np.clip((10/np.maximum(age,1e-12))**.4,.08,100.)
    C=.5**(-2.35+1.5)
    lo=lambda m:C*(m**3.0-.08**3.0)/3.0
    hi=lambda m:(m**2.15-.5**2.15)/2.15
    return np.where(mm<.5,lo(mm),lo(.5)+hi(np.maximum(mm,.5)))
AG=np.concatenate([[0],np.logspace(-6,5.5,6000)]); KI=ct(kernel(AG),AG,initial=0)
def convolve(sfr,t):       # integral over births, substituting age so the t^-x spike is integrated exactly
    out=np.empty_like(t)
    for i,T in enumerate(t):
        a=np.concatenate([[0],T*np.logspace(-7,0,500)]); a=np.unique(np.concatenate([a,T-T*np.logspace(-4,0,400)]))
        w=np.diff(np.interp(a,AG,KI)); mid=.5*(a[1:]+a[:-1]); out[i]=np.sum(w*sfr(T-mid))
    return out
def MD(z): return .015*(1+z)**2.7/(1+((1+z)/2.9)**5.6)
def MF(z): return .01*(1+z)**2.6/(1+((1+z)/3.2)**6.2)
def HB(z,h=.7): return (.017+.13*z)*h/(1+(np.maximum(z,0)/3.3)**5.3)
def N06(t): return (.57*t/1.5**2*np.exp(-t/1.5)+.43*t/4.5**2*np.exp(-t/4.5))
def wq(x,w,q):
    i=np.argsort(x); C=np.cumsum(w[i]); return np.interp(np.array(q)*C[-1],C-.5*w[i],x[i])
Q=[.5,.16,.84,.025,.975]
T=np.logspace(-2.5,4.5,1600)
def run(co,sfr,lr=np.linspace(-8,5,651),prior=0.,shape=None,retall=False,ps=True):
    R=shape if shape is not None else convolve(sfr,T)
    tp=T[np.argmax(sfr(T))]; tS=T[np.argmax(R)]
    W=np.empty((len(lr),len(T)))
    F0=erfc(NU/(2**.5*co.sig*D(tp,co.tL)/D(co.t0,co.tL)))
    for i,l in enumerate(lr):
        tL=co.tL*10**(-l/2); left=tau(T,tL); tot=TAU0*tL**(1/3)
        r=np.maximum(np.minimum(left,tot-left),0)
        F=erfc(NU/(2**.5*co.sig*D(tp,tL)/D(co.t0,co.tL)))/F0 if ps else 1.
        W[i]=4*np.pi/3*r**3*R*F*T*np.log(T[1]/T[0])      # per ln t
    S=W.sum(1); rho=10**lr; P=rho**(1+prior)*S
    kcan=A0/(co.unit*rho**.5)
    tL=co.tL*rho[:,None]**-.5; coth=1/np.tanh(np.minimum(1.5*T[None,:]/tL,50))
    kalt=kcan[:,None]/coth; Wa=(rho**(1+prior))[:,None]*W
    k13=kcan/np.tanh(np.minimum(1.5*13.8/(co.tL*rho**-.5),50))**-1
    res=dict(tp=tp,tS=tS,rho=wq(lr,P,[.5,.16,.84,.025,.975]),
       can=wq(kcan,P,Q),pc=P[kcan>=.456].sum()/P.sum(),wc=P[(kcan>=.35)&(kcan<=.562)].sum()/P.sum(),
       alt=wq(kalt.ravel(),Wa.ravel(),Q),pa=Wa[kalt>=.377].sum()/Wa.sum(),wa=Wa[(kalt>=.289)&(kalt<=.465)].sum()/Wa.sum(),
       a13=wq(k13,P,Q),p13=P[k13>=.377].sum()/P.sum(),
       peak=kcan[np.argmax(P)],lr=lr,S=S,P=P,kcan=kcan,frac=P)
    return res
def show(n,r):
    f=lambda v:' '.join('%.3f'%x for x in v)
    print('%-34s tSFR %.2f tS %.2f | log rho med/16/84 %s\n   can med 16 84 2.5 97.5: %s  P>=.456 %.3f win %.3f peak %.3f\n   alt(made)            : %s  P>=.377 %.3f win %.3f\n   alt(13.8 Gyr)        : %s  P>=.377 %.3f'%(n,r['tp'],r['tS'],f(r['rho'][:3]),f(r['can']),r['pc'],r['wc'],r['peak'],f(r['alt']),r['pa'],r['wa'],f(r['a13']),r['p13']))
if __name__=='__main__':
    co=Cos(); old=Cos(.7,.7,.75)
    print('tL %.2f t0 %.2f unit %.4e sigma(1e7) %.2f; tau0 (paper 2.804) %.3f'%(co.tL,co.t0,co.unit,co.sig,TAU0))
    lam=np.log10(old.rhoL*G*1.0545718e-34/c**5*1)  # to Planck units: rho*G^2*hbar/c^5
    pl=np.log10(old.rhoL*G**2*1.0545718e-34/c**5)
    for n,s,p in (('paper H (HB06)',lambda t:np.maximum(HB(np.maximum(old.zt(t),-.9999)),0),(2.1e-123,2.4e-124,1.4e-122)),('paper N (Nag06)',N06,(5.6e-123,4.2e-124,5.8e-122))):
        r=run(old,s); show(n,r); print('   in Planck units: med %.2e  16 %.2e 84 %.2e ; paper'%tuple(10**(pl+x) for x in r['rho'][:3]),p)
    sm=lambda t:MD(np.maximum(co.zt(t),-.9999))
    R=convolve(sm,T)
    r=run(co,sm,shape=R); show('MAIN MD14',r)
    show('Madau-Fragos 17',run(co,lambda t:MF(np.maximum(co.zt(t),-.9999))))
    show('MAIN, no PS factor',run(co,sm,shape=R,ps=False))
    for lo in (-3,-5):
        show('MAIN, rho cut below 1e%d'%lo,run(co,sm,lr=np.linspace(lo,5,401),shape=R))
    for p in (-.5,.5): show('prior rho^%+.1f'%p,run(co,sm,prior=p,shape=R))
