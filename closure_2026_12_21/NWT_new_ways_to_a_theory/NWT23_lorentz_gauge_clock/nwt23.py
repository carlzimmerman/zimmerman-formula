"""NWT23: Lorentz gauge theory with a clock. Steps 1 to 6 of CANDIDATES.md. MUTATE=1 switches the galaxy's pull on the leftover off."""
import os, sys, itertools
import numpy as np, sympy as sp
MUT = os.environ.get("MUTATE") == "1"
G=6.6743e-11; c=2.99792458e8; Msun=1.98841e30; pc=3.0856775814913673e16; Mpc=1e6*pc; kpc=1e3*pc; yr=3.15576e7
FOOT={"canonical":(9.3603e-11,0.33),"alt":(1.1312e-10,0.19)}
H0=67.4e3/Mpc; OL=0.6847; Om=1-OL; X=5.41; Oc=Om*X/(1+X); rc=3*H0**2/(8*np.pi*G)
ok=True
def chk(name,b):
    global ok; ok&=bool(b); print(f"  [{'ok' if b else 'XX'}] {name}")

# ---------- step 1: flat cosmology straight from the polynomial action, no metric and no lapse put in ----------
print("STEP 1  flat cosmology from S = (i/2) Int Dphi_a Dphi_b (g_+ R+ - g_- R-)^ab")
t=sp.symbols('t',real=True); f,A,B=[sp.Function(n)(t) for n in('phi','A','B')]; gm,m,Lam=sp.symbols('g_m m Lambda')
eta=[-1,1,1,1]; E=sp.LeviCivita
def wedge(p,q):
    o={}
    for (i,x) in p.items():
        for (j,y) in q.items():
            if set(i)&set(j): continue
            k=i+j; s=sorted(k); sg=E(*[s.index(z) for z in k]); o[tuple(s)]=o.get(tuple(s),0)+sg*x*y
    return o
def add(*ps):
    o={}
    for p in ps:
        for k,v in p.items(): o[k]=o.get(k,0)+v
    return o
def mul(a,p): return {k:a*v for k,v in p.items()}
def d(p):   # functions of t only
    return wedge({(0,):1},{k:sp.diff(v,t) for k,v in p.items()})
w=[[{} for _ in range(4)] for _ in range(4)]                       # w^{ab}, both indices up
for I in range(1,4):
    w[I][0]={(I,):-A}; w[0][I]={(I,):A}                             # w^I_0 = eta_00 w^{I0} = A dx^I
    for J in range(1,4): w[I][J]={(K,):B*E(I-1,J-1,K-1) for K in range(1,4) if E(I-1,J-1,K-1)!=0}
R=[[add(d(w[a][b]),*[mul(eta[k],wedge(w[a][k],w[k][b])) for k in range(4)]) for b in range(4)] for a in range(4)]
phi=[f,0,0,0]
D=[add({(0,):sp.diff(phi[a],t)} if phi[a]!=0 else {},*[mul(eta[b]*phi[b],w[a][b]) for b in range(4) if phi[b]!=0]) for a in range(4)]
print("  Dphi^0 =",D[0],"  Dphi^1 =",D[1])
def dual(Z): # (*X)^{ab} = 1/2 eps^{ab}_{cd} X^{cd}, eps_{0123}=1
    return [[add(*[mul(sp.Rational(1,2)*eta[a]*eta[b]*E(a,b,p,q),Z[p][q]) for p in range(4) for q in range(4) if E(a,b,p,q)!=0]) for b in range(4)] for a in range(4)]
Rs=dual(R); I_=sp.I
def part(s): return [[add(mul(sp.Rational(1,2),R[a][b]),mul(-s*I_/2,Rs[a][b])) for b in range(4)] for a in range(4)]
def lag(P): 
    o=0
    for a in range(4):
        for b in range(4): o+=eta[a]*eta[b]*wedge(wedge(D[a],D[b]),P[a][b]).get((0,1,2,3),0)
    return sp.expand(o)
Lp=sp.simplify(I_/2*lag(part(1))); Lm=sp.simplify(I_/2*lag(part(-1)))
L4=wedge(wedge(wedge(D[0],D[1]),D[2]),D[3])[(0,1,2,3)]
print("  reduced L+ =",sp.factor(Lp))
def EL(L,q): return sp.simplify(sp.diff(L,q)-sp.diff(sp.diff(L,sp.diff(q,t)),t))
L=Lp
eB=EL(L,B); eA=EL(L,A); 
Bs=sp.solve(eB,B); print("  B from its own equation:",Bs)
a=sp.Function('a',positive=True)(t)
# gauge phi = t (allowed: the action is reparametrisation invariant), A = a/phi
def ongauge(e): 
    e=e.subs(B,Bs[0]).doit().subs(A,a/f).doit(); return sp.simplify(e.subs(f,t).doit())
rA=sp.factor(ongauge(eA)); print("  A equation (gauge phi = t):",rA,"= 0")
chk("A equation is the zero-pressure equation 2 a a'' + a'^2 = 0", sp.simplify(rA-sp.Rational(3,2)*t*(2*a*sp.diff(a,t,2)+sp.diff(a,t)**2))==0)
ta=sp.Function('tau')(t); a1=sp.diff(a,t); T1=sp.diff(ta,t)
Lr=Lp.subs(B,Bs[0]).doit().subs(A,a/f).doit().subs(f,ta).doit()
Lg=-sp.Rational(3,2)*a*a1**2/T1
chk("with B removed and a = A phi: L+ = -(3/2) a a'^2/tau' + d/dt[(3/2) a^2 a'/tau'], general relativity with tau' where the lapse stands", sp.simplify(Lr-Lg-sp.diff(sp.Rational(3,2)*a**2*a1/T1,t))==0)
Lt=Lg-m*T1     # ordinary dust at rest: S_m = -m Int d tau per unit coordinate volume
pt=sp.simplify(sp.diff(Lt,T1)); print("  tau enters only through tau', so dL/dtau' =",pt,"= constant =: M_left")
chk("hence, in proper time, (3/2) a a'^2 = m + M_left: the leftover adds to ordinary dust m with the same sign, as a^-3; M_left may have either sign",
    sp.diff(Lt,ta)==0 and sp.simplify(pt.subs(ta,t).doit()-(sp.Rational(3,2)*a*a1**2-m))==0)
eP=EL(Lp,f)
chk("cosmology with zero integral is empty flat space (a' = 0)", sp.simplify(ongauge(eP).subs(a,sp.Integer(1)).doit())==0)

print("STEP 2  map to form B's clock charge, L = (c^4/8 pi G) mu^2 (Q-1)^2")
Q,mu=sp.symbols('Q mu',positive=True); P=mu**2*(Q-1)**2; rho=Q*sp.diff(P,Q)-P; cs2=sp.simplify(sp.diff(P,Q)/(Q*sp.diff(P,Q,2)))
print("  c_s^2/c^2 =",cs2,"  rho =",sp.factor(rho),"* c^2/(8 pi G)")
n=sp.symbols('n',positive=True); q=1+n/(2*mu**2)
chk("fixed charge n, mu -> infinity: Q -> 1, c_s -> 0, rho -> n (dust)", sp.limit(q,mu,sp.oo)==1 and sp.limit(cs2.subs(Q,q),mu,sp.oo)==0 and sp.limit(rho.subs(Q,q),mu,sp.oo)==n)
for nm,mm in(("FLH1 forest floor 17",17.),("KD1 BBN floor 8.89e6",8.89e6)):
    for z in (0,1100,4e8):
        s=4*np.pi*G*Oc*rc*(1+z)**3/((mm/Mpc)**2*c**2)
        print(f"  mu_K = {nm} /Mpc, z = {z:g}: Q - 1 = {s:.2e}, c_s = {np.sqrt(s/(1+s))*c/1e3:.3g} km/s; geometric leftover: 0 and 0 at every z")

print("STEP 3  what can be written with the clock")
print("  Q = 1 and acceleration = 0 are identities of g = Dphi.Dphi (Lean): K(Q) and J(Y) are the constants K(1), J(0).")
print("  Rescue 1, F(phi^2) in front of the curvature: extra pull ~ (1/2)(F'/F) v with v = sqrt(2GM/r), the free-falling clock's speed")
Mb=6e10*Msun; resc={}
for k,(a0,_) in FOOT.items():
    need=[]
    for r in (10,30,100):
        gN=G*Mb/(r*kpc)**2; g=gN/2+np.sqrt(gN**2/4+a0*gN); v=np.sqrt(2*G*Mb/(r*kpc)); need.append(2*(g-gN)/v*yr)
    resc[k]=need; print(f"  {k}: drift F'/F needed at 10, 30, 100 kpc = "+", ".join(f"{x:.2e}" for x in need)+" per yr; spread %.1f; allowed drift of G about 1e-13 per yr"%(max(need)/min(need)))
s3=min(min(v) for v in resc.values())/1e-13; print(f"  smallest excess over the allowed drift: {s3:.1e}")
chk("rescue 1 fails on both footings (excess > 1e3, far above factors of order one)", s3>1e3)

print("STEP 4  amount: M is a constant of integration, no equation of the theory contains its value: FREE START; its sign is free too")
print("STEP 5  wave speed c_T = gamma c; beta/alpha = 1 - gamma^2")
gp,gn=sp.symbols('g_p g_n'); al=(gp-gn)**2/(gp+gn); be=-4*gp*gn/(gp+gn); ga=(gp+gn)/(gp-gn)
chk("beta/alpha = 1 - gamma^2", sp.simplify(be/al-(1-ga**2))==0)
lo,hi=-3e-15,7e-16; print(f"  GW170817 window {lo:g} to {hi:g}: beta/alpha between {-2*hi:.1e} and {-2*lo:.1e}")
tau0=13.8e9*yr; print(f"  largest static term of rescue 2, (beta/3) r/tau^2 c^0 at 30 kpc: {6e-15/3*30*kpc/tau0**2:.1e} m/s^2 against a0 ~ 1e-10; share of the cold density today: {2*6e-15/tau0**2/(3*H0**2*Oc):.1e}")

print("STEP 6  shells of the leftover round a galaxy, M_b = 6e10 Msun, start z = 30")
AH=3*kpc   # the baryons are a Plummer sphere of length 3 kpc (a point, then a cusp, broke the energy of radial orbits in runs 1 and 2)
def shells(foot,read,j,zb=None,N=500,dt=5e5*yr,once=False,pull=1.0,own=0.):
    a0=FOOT[foot][0]; ai=1/31; R=2.5*Mpc
    x=R*((np.arange(N)+.5)/N)**0.6; ed=R*(np.arange(N+1)/N)**0.6
    dm=4*np.pi/3*Oc*rc*np.diff(ed**3); r=ai*x; v=H0*np.sqrt(Om/ai**3+OL)*r
    if own: # the leftover's own clump at z = 30: mean excess own*(M/4e11 Msun)^(-1/4), capped at 2 own, growing mode
        Mm=np.cumsum(dm); de=np.minimum(own*(Mm/(4e11*Msun))**-.25,2*own); dm=np.diff(np.concatenate([[0],Mm*(1+de)])); v=v*(1-de/3)
    tf=lambda a_:2/(3*H0*np.sqrt(OL))*np.arcsinh(np.sqrt(OL/Om*a_**3)); tm=tf(ai); T=tf(1.); tb=0 if zb is None else tf(1/(1+zb))
    aa=lambda tm:(Om/OL)**(1/3)*np.sinh(1.5*np.sqrt(OL)*H0*tm)**(2/3)
    L=np.zeros(N); turned=np.zeros(N,bool); passed=np.zeros(N,bool); eps=0.5*kpc; acc=[]; tc=None; nst=0
    def grav(r,tm):
        s=np.argsort(r); Mi=np.empty(N); Mi[s]=np.cumsum(dm[s])-.5*dm[s]
        mb=Mb*pull if tm>=tb else 0.; gN=G*mb*r/(r**2+AH**2)**1.5
        g=gN if read=="T" else gN/2+np.sqrt(gN**2/4+a0*gN)
        return g+G*Mi*r/(r**2+eps**2)**1.5+4*np.pi/3*G*(Om-Oc)*rc/aa(tm)**3*r-OL*H0**2*r
    g=grav(r,tm)
    while tm<T:
        v+=.5*dt*(L**2/np.maximum(r,.1*kpc)**3-g); r+=dt*v
        neg=r<0; r[neg]*=-1; v[neg]*=-1; tm+=dt; g=grav(r,tm); v+=.5*dt*(L**2/np.maximum(r,.1*kpc)**3-g)
        new=(~turned)&(v<0)&(r>kpc)
        if new.any(): L[new]=j*r[new]*np.sqrt(np.maximum(g[new],0)*r[new]); turned|=new
        if tc is None and np.any(np.diff(r)<0): tc=tm
        passed|=turned&(v>0); nst+=1
        if tm>T-1e9*yr and nst%20==0: acc.append(dm[(r<30*kpc)&(~passed if once else True)].sum()/Mb)
    return np.mean(acc), tc/yr/1e9 if tc else np.nan, dm[turned].sum()/Mb
# control: energy of one radial orbit through the galaxy over 13 Gyr, same step
r=200*kpc; v=0.; dt=5e5*yr; gg=lambda r:G*Mb*r/(r*r+AH**2)**1.5; en=lambda r,v:v*v/2-G*Mb/np.sqrt(r*r+AH**2); e0=en(r,v); mx=0
for _ in range(26000):
    v-=.5*dt*gg(r); r+=dt*v
    if r<0: r,v=-r,-v
    v-=.5*dt*gg(r); 
    if r>30*kpc: mx=max(mx,abs(en(r,v)/e0-1))
chk(f"radial orbit through the galaxy keeps its energy to {mx:.1e} over 13 Gyr (line 0.03)",mx<.03)
# control: Kepler fall from rest with no other mass
r=200*kpc; v=0.; n=0; dt=1e6*yr
while r>0: v-=dt*G*Mb/max(r,.5*kpc)**2; r+=dt*v; n+=1
tk=np.pi/2*np.sqrt((200*kpc)**3/(2*G*Mb)); chk(f"Kepler fall time {n*dt/tk:.4f} of the exact one",abs(n*dt/tk-1)<.01)
pull=0. if MUT else 1.
res={}
for k,rd in (("canonical","T"),("canonical","L"),("alt","L")):
    row=[]
    for j in (0,.3,.5,.7):
        F,tc,mt=shells(k,rd,j,pull=pull); row.append(F)
    F1=shells(k,rd,0,once=True,pull=pull)[0]
    res[k,rd]=min(row)
    if rd=="T": res["alt","T"]=res[k,rd]
    print(f"  {'both (no a0)' if rd=='T' else k:12s} reading {rd}: f(<30 kpc) at j=0,.3,.5,.7: "+" ".join(f"{x:.3f}" for x in row)+f" | fallen in by today {mt:.1f} M_b, first stream crossing {tc:.2f} Gyr | beside streams removed after first pass, j=0: {F1:.3f}",flush=True)
print("  beside, baryons that appear only later (reading, j): f at z=6 / z=2, first in a sea without clumps, then with the leftover's own clump (0.12 at 4e11 Msun, z=30: a one-sigma clump of standard cold matter)")
for k,rd in (("canonical","T"),("canonical","L"),("alt","L")):
    for j in (0,.7):
        q=[shells(k,rd,j,zb=z,pull=pull,own=o)[0] for o in (0.,.12) for z in (6,2)]
        print(f"    {'both' if rd=='T' else k:9s} {rd} j={j}: smooth sea {q[0]:.3f} / {q[1]:.3f}; own clump {q[2]:.3f} / {q[3]:.3f}",flush=True)
print("  lines: f <= 0.33 canonical, 0.19 alt")
print("  READ beside: Newton + cold halos on SPARC 0.1535 (RVL1, line 0.0660) FAILS; DCS1: with the law, G10a, G11a, G13a and KiDS FAIL, both footings")

print("WORDS")
words={}
for k,(a0,lim) in FOOT.items():
    fell=res[k,"T"]>lim and res[k,"L"]>lim
    words[k]="FAILS AT (6: the leftover falls into galaxies)" if fell else "SUPPLIES THE COLD PART" if max(res[k,'T'],res[k,'L'])<=lim else "NOT EVALUABLE (6: readings differ)"
    print(f"  {k}: {words[k]}; three frozen conditions (a^-3, sound speed 0, FREE START) hold; law: excluded at step 3")
print("  controls:", "all ok" if ok else "FAILED")
if MUT:
    ch=all(not w_.startswith("FAILS") for w_ in words.values()); print("  MUTATE changed the word on both footings:",ch); sys.exit(1 if ch else 0)
sys.exit(0 if ok else 2)
