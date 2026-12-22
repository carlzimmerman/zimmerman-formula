"""HOT part 2: at which H/m do solvable models change state in de Sitter space? MUTATE=1 drops the curvature shift of the fermion levels: exit 1 wanted."""
import os,sys
os.environ["OMP_NUM_THREADS"]="1"
import numpy as np; np.seterr(all="ignore")
from mpmath import mp,mpf,psi,quad,nsum,exp,pi,tanh,coth,euler,log,findroot,inf,sqrt,re,mpc,cot
from scipy.integrate import quad as sq
from scipy.optimize import brentq
def _I(f): return sum(sq(f,a,b,epsabs=1e-12,epsrel=1e-11,limit=200)[0] for a,b in ((1e-12,.05),(.05,.5),(.5,2),(2,8),(8,40),(40,300)))
mp.dps=20; HERE=os.path.dirname(os.path.abspath(__file__)); MUT=os.environ.get("MUTATE")=="1"; TAG="hot_ds"+("_MUTATE" if MUT else ""); OUT=[]; bad=[]
def P(*a): s=" ".join(str(x) for x in a); print(s,flush=True); OUT.append(s)
def chk(n,x,y,t=1e-5): ok=abs(x-y)<t*max(1,abs(y)); P(f"  {'ok ' if ok else 'BAD'} {n}: {float(x):.6f} against {float(y):.6f}"); bad.append(n) if not ok else None
sh=0 if not MUT else mpf(1)/4
# gap equation = equality of heat-kernel integrals on the sphere (radius 1, mass M) and in flat space (mass m)
_k=np.arange(1,60.); _j=np.arange(1,60)+.5
def Ks(D,s):
    if s<.05:   # small-s series (Euler-Maclaurin)
        return (1/(2*np.pi*s))*(1-s/6-s*s/60-s**3/252) if D==2 and not MUT else 2/(4*np.pi*s)**1.5*(1-s/2) if D==3 and not MUT else 2/(4*np.pi*s)**(D/2)*(1-s/6*(D==2)-s/2*(D==3)+float(sh)*s)
    if D==2: return np.sum(4*_k*np.exp(-(_k**2-float(sh))*s))/(4*np.pi)
    return np.sum(2*(_j**2-.25)*np.exp(-(_j**2-float(sh))*s))/(2*np.pi**2)
def flat(D,s): return 2/(4*np.pi*s)**(D/2)
def mass(D,M):
    """flat gap m (units H) belonging to curved gap M"""
    f=lambda m:_I(lambda s:Ks(D,s)*np.exp(-M*M*s)-flat(D,s)*np.exp(-m*m*s))
    return brentq(f,.3,5,xtol=1e-11)
P("Fermions, many kinds, 2 dimensions: Re psi(1+iM/H) = ln(m/H)")
m2=lambda M:exp(re(psi(0,mpc(1,M)))); chk("critical m/H, heat kernel against exp(-gamma)",mass(2,0.),exp(-euler)); chk("M/H=1.3",mass(2,1.3),m2(1.3))
P("Fermions, 3 dimensions: (M^2+H^2/4) tanh(pi M/H)/M = m")
m3=lambda M:(M*M+.25)*tanh(pi*M)/M; chk("critical m/H, heat kernel against pi/4",mass(3,0.),pi/4,1e-4); chk("M/H=1.3",mass(3,1.3),m3(1.3),1e-4)
P("  gap falls to zero smoothly (second order): M/m at H/m =",", ".join(f"{float(1/m3(x)):.3f}:{float(x/m3(x)):.3f}" for x in (.05,.2,.5,1,2)))
P("  published (review hep-th/9711084, eq. 131): R_c = 2 e^{2 gamma} m^2 (D=2, R=2H^2), 96/pi^2 m^2 (D=3, R=6H^2), 12 m^2 (D=4, R=12H^2)")
chk("D=2 from published curvature",sqrt(2*exp(2*euler)/2),1/mass(2,0.)); chk("D=3 from published curvature",sqrt(mpf(96)/pi**2/6),1/mass(3,0.),1e-4)
P("Temperature only: flat space at T=H/2pi")
def Tc(D):
    n=np.arange(0,60)
    def K(s,T): return 2/(4*np.pi*s)**((D-1)/2)*(T*2*np.sum(np.exp(-((2*n+1)*np.pi*T)**2*s)) if s*T*T>.03 else (1-2*np.exp(-1/(4*s*T*T)))/np.sqrt(4*np.pi*s))
    return brentq(lambda T:_I(lambda s:K(s,T)-flat(D,s)*np.exp(-s)),.3,1.5,xtol=1e-10)
t2,t3=exp(euler)/pi,1/(2*log(2)); chk("Tc/m 2 dims",Tc(2),t2,1e-4); chk("Tc/m 3 dims",Tc(3),t3,1e-4); chk("pairing gap 2m/Tc",2/t2,3.528,1e-3)
P("O(N), many components, 3 dimensions: nu coth(pi nu) = +-m/H, nu^2 = (M/H)^2-1")
F=lambda n2:sqrt(n2)*coth(pi*sqrt(n2)) if n2>0 else sqrt(-n2)*cot(pi*sqrt(-n2))
for s in (3,1,1/np.pi,.1,-1,-5,-50):
    lo,hi=mpf(-1)+mpf(10)**-12,mpf(200)
    for _ in range(90): mid=(lo+hi)/2; lo,hi=(mid,hi) if (F(mid) if mid!=0 else 1/pi)<s else (lo,mid)
    P(f"  m/H = {s:+.3f}: M^2/H^2 = {float(1+lo):.5f}")
P("  always one solution with M^2>0: never ordered, no critical H. Marker only: ringing stops (nu=0) at H/m = pi")
chk("O(N) sum check at nu=1: S(L)=sum l^2/(l^2+1)-L",float(sum(l*l/(l*l+1.)-1 for l in range(1,400001)))-.5-1/400000,-float(pi*coth(pi)/2),1e-5)
P("One scalar, quartic number lam, 4 dims, Gaussian approximation with <f^2>=3H^4/(8 pi^2 M^2): M^2 = m^2 - 18 lam H^4/(8 pi^2 M^2)")
P("  ordered while H^4 < pi^2 m^4/(9 lam): H/m = (1.0966/lam)^(1/4); check by discriminant:")
for lam in (1.,.1,1e-3):
    h=(np.pi**2/9/lam)**.25; chk(f"lam={lam}: H/m={h:.3f}, discriminant",1-4*18*lam*h**4/(8*np.pi**2),0,1e-9)
P(f"  window 5.15 to 8.3 needs lam = {np.pi**2/9/8.3**4:.2e} to {np.pi**2/9/5.15**4:.2e}: a free small number, TRADE")
P("Confining theory at very strong coupling, 3-dim de Sitter x circle (length L): transition at L H = 2 pi/3 (Hawking-Page; published H=1/(dR), d=3)")
# Hawking-Page: AdS5 black hole f=r^2+1-mu/r^2; beta=2 pi r/(2r^2+1); action difference changes sign at r=1
r=1.0; I=lambda r:2*np.pi*r/(2*r*r+1)*(r*r-r**4); chk("free-energy difference zero at r=1",I(1.),0); chk("beta there",2*np.pi*r/(2*r*r+1),2*np.pi/3)
# lightest dilaton glueball: x=rho^2, f'' + (1/x+1/(x-1)+1/(x+1)) f' + M2/(4x(x^2-1)) f=0, regular at x=1, f->1/x^2
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
def endv(M2):
    e=1e-6; u1=-M2/8   # near x=1: f' (1) = -M2/8 (regular)
    s=solve_ivp(lambda x,y:[y[1],-(1/x+1/(x-1)+1/(x+1))*y[1]-M2/(4*x*(x*x-1))*y[0]],[1+e,2000],[1+u1*e,u1],rtol=1e-10,atol=1e-13); return s.y[0,-1]
M2=brentq(endv,8,16); chk("lightest glueball M^2/b^2 (published 11.59)",M2,11.59,1e-3)
q_h=(2*np.pi/3)/(np.pi*np.sqrt(M2)); P(f"  L = pi/b, m L = {np.pi*np.sqrt(M2):.3f}, so H/m = {q_h:.4f}; temperature only: 2 pi T_c/m = {2*np.pi/(np.pi*np.sqrt(M2)):.4f} (exactly 3 times more)")
P("\nTable: q=H/m, V=3q^2, kappa canonical (2.894/q), alt (2.395/q). Window q 5.15 to 8.3"); P("  FULL CURVED SPACE (decides)")
kc=float(sqrt(8*pi/3)); ka=kc*.6847**.5
rows=[("fermions, 2 dims (also stands for pairing)",float(exp(euler))),("fermions, 3 dims",float(4/pi)),("fermions, 4 dims, published",1.0),("O(N), 3 dims",None),("confining, 3 dims",q_h)]
for n,q in rows: P(f"  {n:44s}"+("no critical value" if q is None else f"q={q:.3f} V={3*q*q:.3f} kappa {kc/q:.3f} / {ka/q:.3f}  {'IN' if 5.15<=q<=8.3 else 'out'}"))
P("  TEMPERATURE ONLY (not the right reading)")
for n,q in (("fermions, 2 dims = pairing gap",float(2*exp(euler))),("fermions, 3 dims",float(pi/log(2))),("confining, 3 dims",3*q_h)): P(f"  {n:44s}q={q:.3f} V={3*q*q:.3f} kappa {kc/q:.3f} / {ka/q:.3f}  {'IN' if 5.15<=q<=8.3 else 'out'}")
P("CHECKS","PASS" if not bad else f"FAIL {bad}"); open(os.path.join(HERE,TAG+".out"),"w").write("\n".join(OUT)+"\n"); sys.exit(1 if bad else 0)
