"""Review C, GAP. Own derivation and own solver. c = 1.
MUTATE=1 halves the law's flux in the solver's mass equation: the check against form B's law must fail (exit 1)."""
import os,sys,math,warnings,numpy as np,sympy as sp
warnings.filterwarnings('ignore')   # trial steps past the end point overflow and are rejected
from scipy.integrate import solve_ivp
MUT=os.environ.get("MUTATE")=="1"; bad=0; h_=0.5 if MUT else 1.0
def ck(n,ok,d=""):
    global bad; bad+=(not ok); print("PASS" if ok else "FAIL",n,d,flush=True)
# ---- 1 derivation with the real law and the clock stiffness, clock at rest, Q = q0/N
r,a,L,mu,q0=sp.symbols('r a Lambda mu q0',positive=True)
N,A=sp.Function('N')(r),sp.Function('A')(r); Np,Ap,Ns,As=sp.symbols('Np Ap Ns As',positive=True)
R3=2/r**2*(1-1/As**2+2*r*Ap/As**3); u=Np/(Ns*As*a)
Lag=Ns*As*r**2*(R3-2*(L-2*a**2*(u-sp.log(1+u)))+2*mu**2*(q0/Ns-1)**2)
f=lambda e:e.subs({Np:sp.diff(N,r),Ap:sp.diff(A,r)}).subs({Ns:N,As:A})
EN=f(sp.diff(Lag,Ns))-sp.diff(f(sp.diff(Lag,Np)),r); EA=f(sp.diff(Lag,As))-sp.diff(f(sp.diff(Lag,Ap)),r)
ex=sp.diff(N,r)/(N*A*a); W=sp.log(1+ex)-ex/(1+ex); V=r**2*a*ex/(1+ex); Q=q0/N
# EA/(2N) = r^2-weighted radial equation, EN/(2A) = r^2-weighted energy equation
c1=EA/(2*N)-(1-1/A**2-2*r*a*ex/A-L*r**2-2*a**2*r**2*W+r**2*mu**2*(Q-1)**2)
c2=EN/(2*A)-(1-sp.diff(r/A**2,r)-L*r**2-2*a**2*r**2*W-2*sp.diff(V,r)/A+r**2*mu**2*(1-Q**2))
def z(e):
    e=e.subs({N:1+r/3+r**2/7,A:1+r/5}).doit()
    return max(abs(complex(sp.N(e.subs({r:v,a:.7,L:.3,mu:.4,q0:1.3}),30))) for v in (.3,.9,1.7))
v1,v2=z(c1),z(c2)
ck("1 radial equation: GAP's constraint plus r^2 mu_K^2 (Q-1)^2",v1<1e-12,"%.0e"%v1); ck("1 energy equation: GAP's plus r^2 mu_K^2 (1-Q^2)",v2<1e-12,"%.0e"%v2)
# ---- 3 the join. S = n^2 - F outside, flux constant outside. y = sqrt F, x = pull/a at the join
x,y,xi=sp.symbols('x y xi',positive=True)
Vx=a*r**2/(1+x)**2; Vr=2*a*r*x/(1+x); VP=Vx*xi+Vr; C=y**2+2*r*a*x*y
yi=(C-2*y*VP-y**2)/(2*r*y); dCin=2*y*yi+2*a*x*y+2*r*a*(xi*y+x*yi)
xo=-2*x*(1+x)/r; dCout=dCin+2*a**2*r**2*x/(1+x)**2*(xi-xo)
S1=2*y*a*x-(C-y**2)/r; S2=2*(a*x)**2+2*y*a*xo-(dCout-2*y*a*x)/r+(C-y**2)/r**2
ck("3 S' = 0 at any radius where a held clock lets go",sp.simplify(S1)==0)
rat=sp.simplify(S2/VP); print("   S'' / V' =",sp.factor(rat))
ck("3 S'' is a fixed-sign factor times the slope V' of the law's extra mass",xi not in rat.free_symbols)
# ---- 2 given bodies. t = ln r; units 4 pi G = 1
def wf(x): return x*x/2-2*x**3/3+3*x**4/4-4*x**5/5 if x<1e-3 else math.log1p(x)-x/(1+x)
def pull(a,r,y,S):
    """x from y a x^2/(1+x) - a^2 r w(x) = S, S = m/r^2 - L r/2 + p r"""
    if S<=0: return 0.
    b=S/(a*y); x=(b+math.sqrt(b*b+4*b))/2
    for _ in range(60):
        b=(S+a*a*r*wf(x))/(a*y); n=(b+math.sqrt(b*b+4*b))/2
        if abs(n-x)<=1e-15*n: break
        x=n
    return n
def solve(a,L,rc,eos,pc,rmax,ri):
    """M = m + y V, V = r^2 a x/(1+x); m' = L r^2/2 + a^2 r^2 w + rho r^2 - V y'. x is algebraic, so no large terms cancel. State m, D = 1-y, p"""
    def parts(t,s):
        r=math.exp(t); m=s[0]; y=1-s[1]; p=max(s[2],0.); return r,m,y,p,pull(a,r,max(y,1e-6),m/r**2-L*r/2+p*r)
    def rhs(t,s):
        r,m,y,p,x=parts(t,s); y=max(y,1e-6); x=max(x,1e-120); w=wf(x); rh=eos(p); V=h_*r*r*a*x/(1+x); B=L*r*r/2+a*a*r*r*w+rh*r*r
        pp=-(rh+p)*a*x/y; M=m+V*y; Vx=h_*a*r*r/(1+x)**2; Vr=2*V/r
        # two linear equations for x' and y'
        a11=y*a*x*(2+x)/(1+x)**2-a*a*r*x/(1+x)**2; a12=a*x*x/(1+x)+V/r**2; b1=B/r**2-2*m/r**3+a*a*w-L/2+pp*r+p
        a21=y*Vx/r; a22=y; b2=M/r**2-(B+y*Vr)/r
        yp=(b2*a11-b1*a21)/(a11*a22-a12*a21)
        return [(B-V*yp)*r,-yp*r,pp*r]
    if rc+3*pc<=L: raise ValueError
    m0=(rc+L/2)*ri**3/3; x0=pull(a,ri,1.,m0/ri**2-L*ri/2+pc*ri)
    e1=lambda t,s:(s[0]*math.exp(-3*t)-L/2+max(s[2],0.))/(L/2)-1e-6; e1.terminal=True; e1.direction=-1
    e2=lambda t,s:1-s[1]-3e-3; e2.terminal=True
    s=solve_ivp(rhs,[math.log(ri),math.log(rmax)],[m0,m0/ri+h_*ri*a*x0/(1+x0),pc],method="DOP853",rtol=1e-10,atol=[1e-13*m0,1e-30,pc*1e-13],events=[e1,e2],max_step=.1,dense_output=True)
    s.x=lambda r:parts(math.log(r),s.sol(math.log(r)))[4]
    return s
def solve2(a,L,rc,eos,pc,rmax,ri):
    """second formulation for a0 r/c^2 of order 1, where fixing m makes the algebra for x ambiguous: state Z = x^2, M, p"""
    def rhs(t,s):
        r=math.exp(t); x=math.sqrt(max(s[0],1e-300)); M=s[1]; p=max(s[2],0.); rh=eos(p); y=math.sqrt(max(1-2*M/r,1e-12)); w=wf(x)
        B=L*r*r/2+a*a*r*r*w+rh*r*r; Vr=2*a*r*x/(1+x); pp=-(rh+p)*a*x/y
        HM=-a*x/(y*r)-1/r**2; Hr=a*x*M/(r*r*y)+a*a*w+2*M/r**3+L/2-p
        xxp=-(Hr+HM*(B+y*Vr)-r*pp)*(1+x)**2/(a*y*(2+x))
        return [2*xxp*r,(B+y*Vr+y*a*r*r/(1+x)**2*xxp/x)*r,pp*r]
    g=(rc+3*pc-L)*ri/3; x0=(g+math.sqrt(g*g+4*a*g))/2/a; M0=ri**2*(a*x0+a*a*ri*wf(x0)+L*ri/2-pc*ri)
    e1=lambda t,s:s[0]/(x0*x0)-1e-7; e1.terminal=True; e1.direction=-1
    e2=lambda t,s:1-2*s[1]/math.exp(t)-1e-4; e2.terminal=True
    return solve_ivp(rhs,[math.log(ri),math.log(rmax)],[x0*x0,M0,pc],method="DOP853",rtol=1e-9,atol=[1e-12*x0*x0,abs(M0)*1e-12,pc*1e-13],events=[e1,e2],max_step=.05)
G,c,H,Ms,pcm=6.674e-11,2.998e8,2.1927e-18,1.989e30,3.0857e16
Lsi=3*.685*(H/c)**2; q=math.sqrt(3/(8*math.pi)); acan=q*math.sqrt(.685)*H/c; aalt=q*H/c
def poly(gam,Kp): return lambda p:(p/Kp)**(1/gam)+p/(gam-1) if p>0 else 0.0
def star(GM,Rb,gam):
    """matter law and central density fixed once from Newton's polytrope of mass GM and radius Rb; 4 pi G rho_c = ratio*3GM/Rb^3"""
    x1,ratio={2:(math.pi,math.pi**2/3),5/3:(3.65375,5.99071)}[gam]; n=1/(gam-1); rc=ratio*3*GM/Rb**3; al=Rb/x1
    Kp=al**2/(n+1)*rc**(1-1/n); pc=Kp*rc**gam; return rc+pc/(gam-1),pc,poly(gam,Kp)
B=[("neutron star 1.4 Msun 12 km",1.4*Ms,1.2e4,2),("galaxy 6e10 Msun 10 kpc",6e10*Ms,1e4*pcm,2),("cluster 1e14 Msun 1 Mpc",1e14*Ms,1e6*pcm,5/3)]
allok=True; dev=0
for name,M,Rb,gam in B:
    GM=G*M/c**2/Rb; rc,pc,e=star(GM,1.0,gam); LL=Lsi*Rb**2; rN=(3*GM/LL)**(1/3)
    for foot,a1 in (("canonical",acan),("alt",aalt)):
        o=[]
        for k in (0.01,0.377,0.456,0.5,1,10,1e3):
            a_=k*a1*Rb; s=solve(a_,LL,rc,e,pc,3*rN,1e-3); ok=len(s.t_events[0])==1; allok&=ok
            o.append("%g:%s"%(k,"%.5f"%(LL*math.exp(3*s.t_events[0][0])/3/GM) if ok else "NONE"))
            for R in [z_*math.exp(s.t[-1]) for z_ in (.02,.2,.8)]:       # y was integrated by itself; it must equal sqrt(1-2M/r) with M from the mass equation; error over the largest 1-y
                m,D,p=s.sol(math.log(R)); xx=s.x(R); y_=1-D; dev=max(dev,abs(2*(m+y_*R*R*a_*xx/(1+xx))/R/(1+y_)-D)/s.y[1].max())
        print("  ",name,foot,"kappa : mass seen outside / mass of Newton's polytrope  ",*o,flush=True)
if not MUT: ck("2 GIVEN bodies (matter law and centre fixed) reach a balance radius at every kappa",allok,"42 cases")
ck("2 the equation my solver did not use holds",dev<1e-6,"worst %.1e"%dev)
# ---- thresholds
if not MUT:
    MN=1/(3*math.sqrt(3)); allok=True
    print("GIVEN bodies near the largest mass M_N, Lambda = 3, Newton radius f r_N, second solver. Entries kappa(canonical): outside mass/Newton's, or why it stops")
    for ff in (.3,.6):
        for muN in (1e-4,1e-3,1e-2,.05):
            gm=muN*MN; rN=gm**(1/3); Rb=ff*rN; rc,pc,e=star(gm,Rb,2); o=[]
            for k in (.01,.5,10,100,1e4):
                s=solve2(k*q,3.0,rc,e,pc,1.3*rN,min(1e-3,1e-2/k)*Rb); ok=len(s.t_events[0])==1; allok&=ok
                o.append("%g:%s"%(k,"%.3g"%(math.exp(3*s.t[-1])/gm) if ok else "status %d horizon %d r/r_N %.3g"%(s.status,len(s.t_events[1]),math.exp(s.t[-1])/rN)))
            print("   f %.1f M/M_N %g p_c/rho_c %.2g:"%(ff,muN,pc/rc),*o,flush=True)
    ck("5(ii) no threshold in kappa for bodies with a given matter law and centre",allok,"40 cases, kappa up to 1e4")
print("5(i) at the horizon of a clock at rest: (mu_K stress mu^2/n^2)/(law's 2 a^2 ln 1/n), kappa 1/2, n = 1e-2 1e-4 1e-6")
for m_ in (1e-3,1.): print("   mu_K/H",m_,*["%.2g"%(m_**2/n**2/(2*(q*.5)**2*math.log(1/n))) for n in (1e-2,1e-4,1e-6)])
# ---- 4 slide, changing and not round
X,Y,Z3,t,T_=sp.symbols('X Y Z t T',positive=True)
phi=lambda X,Y,Z,s:(X**2+2*Y**2+3*Z**2+X*Y)*(1+s)/(1+s**2)+sp.sin(s)*X*Z+X**3*Y/(1+s)
def dens(ph,a0):
    v=(X,Y,Z3); g=[sp.diff(ph,k) for k in v]; n=sp.sqrt(sum(k**2 for k in g)); return sum(sp.diff(g[i]*n/(n+a0),v[i]) for i in range(3))
T0=1.7
d1=dens(phi(X,Y,Z3,t),a).subs({X:.3/T0,Y:.4/T0,Z3:.9/T0,t:.6,a:.8}); d2=dens(T_**2*phi(X/T_,Y/T_,Z3/T_,t),T_*a).subs({T_:T0,X:.3,Y:.4,Z3:.9,t:.6,a:.8})
ck("4 slide for fields that change and are not round: same density at the same time",abs(float(d1)-float(d2))<1e-10)
print("   what breaks it: c. Sizes at kappa 1/2 canonical"); a0=.5*acan
for n,M,R_ in (("neutron star",1.4*Ms,1.2e4),("black hole 1e10 Msun",1e10*Ms,3e13),("cluster 2e15 Msun",2e15*Ms,2e6*pcm),("horizon",c**3/H/G/2,c/H)):
    print("   %-22s G M a0/c^4 %.1e   a0 R/c^2 %.1e   G M/(R c^2) %.1e"%(n,G*M/c**2*a0,a0*R_,G*M/c**2/R_))
print("FAILS",bad); sys.exit(1 if bad else 0)
