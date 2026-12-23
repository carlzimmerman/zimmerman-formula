"""Review C, CSL. Own integrator for S6 (cold part feeds the vacuum at the rate a0/c), seeds, events for its start, DESI, and sources driven at a0/c.
MUTATE=1 drops the thinning of the cold part with expansion: agreement with the route's numbers must fail (exit 1)."""
import os,sys,numpy as np
from scipy.optimize import brentq
MUT=os.environ.get("MUTATE")=="1"; bad=0
def ck(n,ok,d=""):
    global bad; bad+=(not ok); print("PASS" if ok else "FAIL",n,d,flush=True)
q=np.sqrt(3/(8*np.pi)); ob,oc,h,OR=.02237,.12,.6736,4.18343e-5; om=ob+oc; ov=h*h-om-OR; K=2997.92458; LCK={"canonical":(.456,.053),"alt":(.377,.044)}
def run(k,zi,foot,seed=0.,n=3000):
    """RK4 in N = ln a from the start; returns N, E (in 100 km/s/Mpc), s = sqrt(vacuum), C"""
    N=np.linspace(-np.log1p(zi),0,n+1); d=N[1]-N[0]; s=np.sqrt(seed); C=oc; S=[s]; CC=[C]; th=0. if MUT else 3.
    def f(N,s,C):
        E=np.sqrt((ob+C)*np.exp(-3*N)+s*s+OR*np.exp(-4*N))
        g=k*q*(s if foot=="canonical" else E)            # a0/c in the same units
        dv=g*C*np.exp(-th*N)/E                           # d(vacuum)/dN
        return dv,-g*C/E,E
    v=s*s
    if foot=="canonical":                                # step s itself: ds/dN = k q C a^-3/(2E), finite at s = 0
        F=lambda N,s,C:(k*q*C*np.exp(-th*N)/(2*f(N,s,C)[2]),f(N,s,C)[1])
    else:
        F=lambda N,v,C:f(N,np.sqrt(max(v,0)),C)[:2]
    u=s if foot=="canonical" else v
    for i in range(n):
        a1,b1=F(N[i],u,C); a2,b2=F(N[i]+d/2,u+d/2*a1,C+d/2*b1); a3,b3=F(N[i]+d/2,u+d/2*a2,C+d/2*b2); a4,b4=F(N[i]+d,u+d*a3,C+d*b3)
        u+=d*(a1+2*a2+2*a3+a4)/6; C+=d*(b1+2*b2+2*b3+b4)/6; S.append(u if foot=="canonical" else np.sqrt(u)); CC.append(C)
    S=np.array(S); CC=np.array(CC); return N,np.sqrt((ob+CC)*np.exp(-3*N)+S**2+OR*np.exp(-4*N)),S,CC
def simp(y,x): n=len(x)-1; d=x[1]-x[0]; return d/3*(y[0]+y[-1]+4*y[1:-1:2].sum()+2*y[2:-1:2].sum())
def early(z1,z2):
    if z2<=z1: return 0.
    x=np.linspace(np.log1p(z1),np.log1p(z2),2001); return simp(np.exp(x)/np.sqrt(om*np.exp(3*x)+OR*np.exp(4*x)),x)
xl=np.linspace(0,np.log(1091),4001); D0=simp(np.exp(xl)/np.sqrt(om*np.exp(3*xl)+ov+OR*np.exp(4*xl)),xl)
def kap(zi,foot,seed=0.):
    def F(lk):
        N,E,S,C=run(np.exp(lk),zi,foot,seed); return simp(np.exp(-N)/E,N)+early(zi,1090)-D0
    return float(np.exp(brentq(F,np.log(1e-10),np.log(20),xtol=1e-5)))
def desi(N,E,zi):
    x=-N[::-1]; e=E[::-1]; cum=np.concatenate([[0],np.cumsum((np.exp(x[1:])/e[1:]+np.exp(x[:-1])/e[:-1])/2*np.diff(x))]); rd=147.05
    D=[(.510,13.588,.167,21.863,.425,-.459),(.706,17.351,.177,19.455,.330,-.404),(.934,21.576,.152,17.641,.193,-.416),(1.321,27.601,.318,14.176,.221,-.434),(1.484,30.512,.760,12.817,.516,-.500),(2.330,38.988,.531,8.632,.101,-.431)]
    M=lambda z:K*np.interp(np.log1p(z),x,cum); Ez=lambda z:np.interp(np.log1p(z),x,e)
    t=(((M(.295)**2*K*.295/Ez(.295))**(1/3)/rd-7.942)/.075)**2
    for z,m,sm,d,sd,r in D: a,b=(M(z)/rd-m)/sm,(K/Ez(z)/rd-d)/sd; t+=(a*a-2*r*a*b+b*b)/(1-r*r)
    return t
Nl=-xl[::-1]; print("DESI distances, constant vacuum, Planck's central values: chi2 %.1f (route: 36.1)"%desi(Nl,np.sqrt(om*np.exp(-3*Nl)+ov+OR*np.exp(-4*Nl)),0))
ref={("canonical",10):.4751,("canonical",5):1.418,("canonical",20):.1667,("alt",3):.5065,("alt",10):.01753}; w=0
for (f,z),v in ref.items():
    try: k=kap(z,f)
    except ValueError: k=float("inf")
    k=k; w=max(w,abs(k/v-1)); print("  S6 %s start z %d: kappa %.4f (route %.4g)"%(f,z,k,v))
ck("S6 numbers of the route come back",w<.01,"worst %.1e"%w)
if MUT: print("FAILS",bad); sys.exit(1 if bad else 0)
print("\nSeeds, canonical: the rule d(vac)/dt ~ sqrt(vac) lets vac = 0 stay 0 for ever, or leave at any moment. With a seed at the microwave background:")
r=[]
for sd in (0.,1e-30,1e-12,1e-4,.1): r.append(kap(1090,"canonical",sd)); print("  seed %.0e of today's critical density /h^2: kappa %.3g"%(sd,r[-1]))
ck("any seed however small starts the feed at once, and kappa falls to 5e-4 or less",max(r)<6e-4)
# ---- events
s_=44.5*np.log(9.83/om)/np.sqrt(1+10*ob**.75); fb=ob/om; al=1-.328*np.log(431*om)*fb+.38*np.log(22.3*om)*fb**2
lk=np.linspace(np.log(1e-5),np.log(3e3),60001); k_=np.exp(lk); g=om/h*(al+(1-al)/(1+(.43*k_*s_)**4)); x=k_/h*(2.7255/2.7)**2/g; L=np.log(2*np.e+1.8*x); P=k_**.965*(L/(L+(14.2+731/(1+62.5*x))*x*x))**2
def sig(R): y=k_*R; W=np.where(y<1e-2,1-y*y/10,3*(np.sin(y)-y*np.cos(y))/y**3); return np.sqrt(simp(P*k_**3*W*W,lk))
nm=.811/sig(8/h); sM=lambda M:nm*sig((3*M/(4*np.pi*2.775e11*om))**(1/3)); Om=om/h**2
def gr(z):
    f=lambda a:np.sqrt(Om*a**-3+1-Om); G=lambda a:f(a)*simp((lambda t:np.where(t>0,(t/(Om+(1-Om)*t**3))**1.5,0))(np.linspace(0,a,4001)),np.linspace(0,a,4001)); return G(1/(1+z))/G(1.)
ck('growth of ripples: D(0.99 of the way back, z 99)*(1+z) equals the known 1.27 to 1.28',1.26<gr(99.)*100<1.29,'%.3f'%(gr(99.)*100))
zt=lambda M:brentq(lambda z:sM(M)*gr(z)-1.686,0,40)
grms0=1.5*Om*(1e5*h/3.0856775814913673e22)**2*np.sqrt(nm**2*simp(P*k_,lk))*3.0856775814913673e22   # k^3 P/k^2 dk/k ; 1/k in Mpc -> m
a01=2.99792458e8*q*np.sqrt(ov)*1e5/3.0856775814913673e22   # a0 for kappa 1 today, m/s^2
print("\nsigma(1e8 Msun) %.2f, sigma(1e6) %.2f; rms peculiar pull today %.2e m/s^2, growing as (1+z)^2 D(z)"%(sM(1e8),sM(1e6),grms0))
z8,z6=zt(1e8),zt(1e6); ev=[("E1 middle of reionisation",7.67),("E1 low",6.94),("E1 high",8.40),("E2 end of reionisation",5.5),("E3 typical clump 1e8 Msun",z8),("E4 typical clump 1e6 Msun",z6),("E6 gas leaves the background",150.)]
def ev5(f):
    H=lambda z:np.sqrt((om*(1+z)**3+ov)/ov) if f=="alt" else 1.
    def D(z):
        N,E,S,C=run(kap(z,f),z,f); return grms0*(1+z)**2*gr(z)-kap(z,f)*a01*H(z)*(1. if f=="canonical" else 1.)
    try: return brentq(D,4,60,xtol=.05)
    except ValueError: return None
rows=[]
for f in LCK:
    L_=list(ev); z5=ev5(f)
    if z5: L_.append(("E5 rms pull of ripples = a0 (today's value)",z5))
    else: print("  E5",f,"no crossing between z 4 and 60")
    for n,z in L_:
        k=kap(z,f); N,E,S,C=run(k,z,f); e=(k-LCK[f][0])/LCK[f][1]; rows.append((f,n,z,k,e)); print("  %-9s %-44s z %6.2f kappa %.4f (%+.1f errors) DESI chi2 %.1f cold lost %.0f %%"%(f,n,z,k,e,desi(N,E,z) if z>2.5 else float('nan'),100*(1-C[-1]/oc)))
land=[r for r in rows if abs(r[4])<2 and "low" not in r[1] and "high" not in r[1]]; print("  within 2 errors:",[(r[0],r[1]) for r in land])
ck("no event lands on canonical",not any(r[0]=="canonical" for r in land))
# ---- sources driven at a0/c, amount not a starting value
yr=3.156e7; H0=1e5*h/3.0856775814913673e22; t11=2/3/(H0*np.sqrt(Om)*1101**1.5)*.8; gam=.5*a01/2.99792458e8
print("\nrate a0/c at kappa 1/2 canonical %.2e per s; times the age at z 1100: %.1e"%(gam,gam*t11))
xs=np.linspace(np.log(1e-9),np.log(1/1101),4001); dt=1/np.sqrt(om*np.exp(-3*xs)+OR*np.exp(-4*xs))/(H0/h)   # dt/dlna
made=simp(gam*OR*np.exp(-xs)*dt,xs)/oc; print("  turning ALL light and neutrinos into cold matter at that rate makes %.1e of the cold part by z 1100"%made)
ck("a source that runs at a0/c cannot make the cold part in time on canonical, from anything no denser than light",made<1e-3)
nu=.5*q; print("  alt: rate = %.3f H at all times. Light into cold matter: amount set by the start, needed start z %.2e (wall 5.5e6): a starting value again"%(nu,oc/(nu*OR)))
print("FAILS",bad); sys.exit(1 if bad else 0)
