"""SHO14: laws given by the listed principles, and the SPARC test fixed in CANDIDATES.md section 3.  Units a0 = 1.
Shape only.  Information only; kappa = 1/2 is FITTED and is not used.  Run with --mutate for the mutated twin."""
import sys, os, warnings
sys.dont_write_bytecode = True
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
warnings.filterwarnings("ignore")
import numpy as np, sympy as sp
from scipy.special import erfc
from scipy.integrate import quad
from scipy.optimize import brentq
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(HERE,"..","SHO7_shape_test"))
import sho7_core as c7
MUT="--mutate" in sys.argv; bad=[]
def check(name,ok,info=""):
    print(f"[{'PASS' if ok else 'FAIL'}] {name}  {info}"); 
    if not ok: bad.append(name)

# ---------- 1. symbolic checks of the derivations ----------
print("== 1. derivations (sympy) ==")
x,p,t,a,b,A,n,s,m=sp.symbols("x p t a b A n s m",positive=True)
simple=x/(1+(2 if MUT else 1)*x)
def ser(e): return sp.series(e,x,0,3).removeO().expand()
check("simple law: deep expansion x - x^2",sp.simplify(ser(simple)-(x-x**2))==0)
check("C2 filling = emptying: x(1-p) = p",sp.simplify(x*(1-simple)-simple)==0)
check("C2/C7d general constants w = c p/(A-p): D gives c = A = 1",
      sp.solve([sp.series(a*x/(b+x),x,0,3).removeO().coeff(x,1)-1,sp.series(a*x/(b+x),x,0,3).removeO().coeff(x,2)+1],[a,b],dict=True)==[{a:1,b:1}])
check("C4 W = -p - ln(1-p) has W' = p/(1-p)",sp.simplify(sp.diff(-p-sp.log(1-p),p)-p/(1-p))==0)
check("C6c x p = y = x - p",sp.simplify(x*simple-(x-simple))==0)
check("C6a p(x)+p(1/x) = 1",sp.simplify(simple+simple.subs(x,1/x)-1)==0)
check("C7a p(p(x)) = (1/2) p(2x)",sp.simplify(simple.subs(x,simple)-simple.subs(x,2*x)/2)==0)
q=1-p/A
check("C1 k-order kinetics: p'' (0) = -k/A, so D gives A = k/2",sp.simplify(sp.diff(q**n,p).subs(p,0)+n/A)==0)
F=(p+t-a*p*t)/(1+b*p*t)
check("C7c dp/dx = dF/dp2 at 0 = 1 - a p - b p^2, so D gives a = 2",sp.simplify(sp.diff(F,t).subs(t,0)-(1-a*p-b*p**2))==0)
y=sp.symbols("y",positive=True)
pq=(-n*y+sp.sqrt(n**2*y**2+4*y))/2
check("C11 p(p+N y) = y solves the quadratic, level 1/N",sp.simplify(pq*(pq+n*y)-y)==0 and sp.simplify(sp.limit(pq.subs(n,3),y,sp.oo)-sp.Rational(1,3))==0)
check("C12 quadrature is C11 with N = 2",sp.simplify(((y+pq.subs(n,2))**2+sp.Rational(1,4))-(y+sp.Rational(1,2))**2)==0)

# ---------- 2. numerical laws ----------
print("\n== 2. laws: health, deep law, level ==")
X=np.exp(np.linspace(np.log(1e-3),np.log(300),4000))
def inv(w,hi):                                   # invert x = w(p) on 0<p<hi
    return np.array([brentq(lambda r:w(r)-z,0,hi*(1-1e-15) if np.isfinite(hi) else z,xtol=1e-16,rtol=1e-14) for z in X])
def dual(e):
    u=X*np.exp(e*X**2*(X**2-1)/(1+X**2)**3); return u/(1+u)
Fb=lambda z:1/z+np.arctan(z)
sg=1/(2*np.sqrt(np.pi/2)); hn=np.array([quad(lambda r:erfc(r/(sg*2**.5)),0,min(z,12*sg))[0] for z in X])
th=lambda k:np.tanh(k*X)/(k+np.tanh(k*X))
hyp=lambda N:X-hypy(N)
def hypy(N):                                     # solve y + p(y) = x
    f=lambda v:v+2*v/(N*v+np.sqrt(N*N*v*v+4*v)); return np.array([brentq(lambda v:f(v)-z,z*z*1e-3,z,xtol=1e-18,rtol=1e-14) for z in X])
S=X/(1+X) if not MUT else X/(1+2*X)
# id: (law on X, level, gives the adopted law as stated?, status)
L={
 "C1 k=1 (as stated)":((1-np.exp(-2*X))/2,.5), "C1 k=2":(S,1), "C1 k=3":(1.5*(1-(1+4*X/3)**-.5),1.5),
 "C2 Langmuir":(S,1), "C3 mixing entropy (tanh)":(np.tanh(X),1),
 "C4 rods, 1 dim":(S,1), "C4 discs (scaled particle)":(inv(lambda r:r/(1-r/2)**2,2.),2),
 "C4 spheres (Carnahan-Starling)":(inv(lambda r:r*(1+r/4+r**2/16-r**3/64)/(1-r/4)**3,4.),4),
 "C5 given mean":((1-np.exp(-2*X))/2,.5), "C5 given mean square":(hn,1/np.pi), "C5 given mean ln, density index 3":(S,1),
 "C5 given mean ln, density index 4":(.75*(1-(1+X/1.5)**-2),.75),
 "C6a dual x->1/x, e=+0.5":(dual(.5),1), "C6a dual x->1/x, e=-0.5":(dual(-.5),1), "C6a e=0":(S,1),
 "C6b reversal, c=0":(S,1),
 "C6b reversal, c=1":(np.array([brentq(lambda r:Fb(r)-Fb(z)-1,z*1e-3,z,xtol=1e-17,rtol=1e-14) for z in X]),brentq(lambda r:Fb(r)-1-np.pi/2,.1,5)),
 "C6c g <-> gN":(S,1), "C7a self-applied, with D":(S,1),
 "C7c addition, b=-1":(S,1), "C7c addition, b=0":(th(1.),.5), "C7c addition, b=1":(th(2**.5),2**.5-1),
 "C7d series":(S,1), "C8 all coefficients 1":(S,1), "C8/C9 w = p+p^2":((np.sqrt(1+4*X)-1)/2,np.inf),
 "C10 mu = min(x,1)":(np.where(X<1,X-X**2,0),0), "C10 p' stops at 0":(np.where(X<.5,X-X**2,.25),.25),
 "C11 level 1":(hyp(1.) if not MUT else S,1), "C11 level 2":(hyp(.5),2), "C12 = C11 level 1/2":(hyp(2.),.5),
 "segment t=1 (Lean `other`)":(1-64/7/(4+X)**2-108/7/(6+5*X)**2,1)}
rows={}
print(f"{'law':34s} {'health':7s} {'deep':5s} {'level':>7s} {'max |p-simple|':>15s} {'max |2p(p(x))/p(2x)-1|':>23s}")
true=X/(1+X)
for k,(P,lev) in L.items():
    d=np.gradient(P,X)[2:-2]; lo=X[2:-2]<2     # strict p' > 0 is tested below x = 2, where no law is flat to rounding
    h=(P>0).all() and (P<X).all() and (d>-1e-9).all() and (d<1).all() and (d[lo]>1e-9).all()
    deep=abs((1-P[0]/X[0])/X[0]-1)<.01; dif=np.abs(P-true).max()
    xx=X[X<150]; pp=np.interp(np.interp(xx,X,P),X,P,left=np.nan); D=np.nanmax(np.abs(2*pp/np.interp(2*xx,X,P)-1)) if (P>0).all() else np.nan
    rows[k]=(h,deep,lev,dif,D); print(f"{k:34s} {'yes' if h else 'NO':7s} {'yes' if deep else 'NO':5s} {lev:7.3f} {dif:15.4f} {D:23.4f}")
same=[k for k,r in rows.items() if r[3]<1e-6]
reps=[]
for k,(P,_) in L.items():
    if not any(np.abs(P-Q).max()<1e-6 for Q in reps): reps.append(P)
print("different laws in the table:",len(reps)); print("rows equal to the adopted law:",len(same))
check("C3, C10 rejected; all others healthy with the deep law",all((not(r[0] and r[1]))==k.startswith(("C3","C10")) for k,r in rows.items()))
check("levels match the last grid point",all(abs(P[-1]-l)<.05*max(l,.2) for k,(P,l) in L.items() if np.isfinite(l) and "Carnahan" not in k and "discs" not in k and "k=3" not in k and k!="C11 level 2"))
check("only the adopted law is self-composed (others off by > 1 per cent)",all((r[4]<1e-3)==(r[3]<1e-6) for r in rows.values() if np.isfinite(r[4])))
check("C5 with index l equals C1 with k = (l-1)/(l-2): index 4, k = 3/2, level 3/4",
      np.allclose(np.gradient(L["C5 given mean ln, density index 4"][0],X)[5:-5],(1-L["C5 given mean ln, density index 4"][0]/.75)[5:-5]**1.5,rtol=1e-3,atol=1e-6))

# ---------- 3. the further test ----------
print("\n== 3. SPARC: exponent n of p = x/(1+x^n)^(1/n), C7a without D ==")
_X=np.exp(np.linspace(-40,40,20001))
def nu_CN(z,n):
    yy=_X*-np.expm1(-np.log1p(np.exp(n*np.log(_X)))/n); ly=np.log(yy); k=np.concatenate([[True],np.diff(ly)>0])
    return np.exp(np.interp(np.log(z),ly[k],np.log(_X)[k]))/z
def nu_QN(z,N): return 1+2/(N*z+np.sqrt(N*N*z*z+4*z))
c7.LAW.update(CN=nu_CN,QN=nu_QN)
z=np.array([.01,.3,5.]); g1=z*(.5+np.sqrt(.25+1/z))
check("nu at n = 1 and N = 1 is the simple law",np.allclose(nu_CN(z,1.)*z,g1,rtol=1e-5) and np.allclose(nu_QN(z,1.)*z,g1))
gal,info=c7.load(); print("SPARC:",info["n_gal"],"galaxies,",info["n_pts"],"points; sha256",info["sha256_rotmod_concatenated"][:16])
BOX=dict(CN=(.2,5.),QN=(0.,8.),F3=(.4,6.))
def fit(P,fam,mode="f",x0=(1.,-9.95,.05),sand=True):
    P.t[:]=0; v,f=c7.best(P,fam,mode,x0,BOX[fam]); 
    if not sand: return v,f,None
    k=len(v); h=np.array([.04,.01,.004])[:k]
    def lg(u): return P.m2lnL(c7.table(fam,u[0]),u[1],P.sig(mode,u[2] if mode=="f" else 0),tol=1e-7)
    E=np.eye(k)*h; L0=lg(v); up=[lg(v+E[i]) for i in range(k)]; dn=[lg(v-E[i]) for i in range(k)]
    g=np.array([(up[i]-dn[i])/(2*h[i]) for i in range(k)]).T; H=np.empty((k,k))
    for i in range(k):
        H[i,i]=(up[i]-2*L0+dn[i]).sum()/h[i]**2
        for j in range(i): H[i,j]=H[j,i]=(lg(v+E[i]+E[j])-lg(v+E[i]-E[j])-lg(v-E[i]+E[j])+lg(v-E[i]-E[j])).sum()/(4*h[i]*h[j])
    Hi=np.linalg.inv(H); g=g-g.mean(0); return v,f,np.sqrt(np.diag(Hi@(g.T@g)@Hi))
P0=c7.Pack(gal); rng=np.random.default_rng(20261221)
def word(d,e): return "PASS" if abs(d-1)<2*e and (2-d)>3*e else "FAIL" if abs(d-1)>3*e else "UNDECIDED"
def run(P,Yp,Yq,fam,lab):
    v,f,e=fit(P,fam); w4,_,_=fit(Yp,fam,sand=False); w6,_,_=fit(Yq,fam,sand=False); wa,_,_=fit(P,fam,"abs5",sand=False)
    sy=np.hypot((w6[0]-w4[0])/2,wa[0]-v[0]); tot=np.hypot(e[0],sy)
    print(f"{lab}: {v[0]:.3f} +- {e[0]:.3f} (stat) +- {sy:.3f} (sys); log10 a0 {v[1]:.3f} +- {e[1]:.3f}; floor {v[2]:.3f}; "
          f"M/L centre 0.4: {w4[0]:.3f}, 0.6: {w6[0]:.3f}; 5 km/s floor: {wa[0]:.3f}; -2lnL {f:.1f}"); return v,tot,f
def packs(V=None):
    out=[c7.Pack(gal,Yc) for Yc in (.5,.4,.6)]
    if V is not None:
        for o in out: o.V=V
    return out
v3,f3,e3=fit(P0,"F3",x0=(1.1,-9.96,.05)); print(f"control, SHO7 F3: n {v3[0]:.3f} +- {e3[0]:.3f} (SHO7 bootstrap: 1.10 +- 0.12)")
check("control reproduces SHO7 F3",abs(v3[0]-1.10)<.03 and .08<e3[0]<.16)
mk=c7.make_mock(P0,2.,1.2e-10,.05,rng,fam="CN")
vm,_,em=fit(mk,"CN",x0=(1.5,-9.95,.05)); print(f"mock with n = 2: n {vm[0]:.3f} +- {em[0]:.3f}")
check("the test can fail: n = 1 refused by > 3 sigma on an n = 2 mock",(vm[0]-1)>3*em[0])
D=packs(mk.V if MUT else None)
v,tot,f=run(*D,"CN",("MUTATED DATA (n = 2 mock) " if MUT else "")+"n"); W=word(v[0],tot)
print(f"n = {v[0]:.2f} +- {tot:.2f} total; n = 1 off by {abs(v[0]-1)/tot:.1f} sigma, n = 2 by {(2-v[0])/tot:.1f} sigma; implied mass-velocity slope 2(n+1) = {2*(v[0]+1):.2f} +- {2*tot:.2f}: {W}")
check("section 3 test returns PASS",W=="PASS")
if not MUT:
    u,tu,fu=run(*D,"QN","1/A (quadratic family, deep law kept)")
    print(f"level A = {1/u[0]:.2f}; 1/A = 1 off by {abs(u[0]-1)/tu:.1f} sigma, 1/A = 2 by {abs(u[0]-2)/tu:.1f} sigma, no level (0) by {u[0]/tu:.1f} sigma")
    fx=[]
    for N in (0.,1.,2.):
        P0.t[:]=0; r=min((float(P0.m2lnL(c7.table("QN",N),la,P0.sig("f",fl)).sum()),la,fl) for la in np.arange(-10.10,-9.80,.02) for fl in (.04,.045,.05,.055,.06)); fx.append(r)
        print(f"  1/A = {N:.0f}: -2lnL {r[0]:.1f} at log10 a0 = {r[1]:.2f}")
print("\nfailures:",bad if bad else "none"); sys.exit(1 if bad else 0)
