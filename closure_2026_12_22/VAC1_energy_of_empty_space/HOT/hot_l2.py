"""HOT L2 (when does a steady pull grow as 1+n?), damped repair, L3, L4. MUTATE=1 counts absorbing with the wrong sign: exit 1 wanted."""
import os,sys,json
sys.dont_write_bytecode=True; os.environ["OMP_NUM_THREADS"]="1"
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.abspath(os.path.join(HERE,*[".."]*3))
import numpy as np; np.seterr(all="ignore")
from scipy.linalg import eigh,expm
from scipy.integrate import quad,dblquad
MUT=os.environ.get("MUTATE")=="1"; TAG="hot_l2"+("_MUTATE" if MUT else ""); OUT=[]; bad=[]
def P(*a): s=" ".join(str(x) for x in a); print(s,flush=True); OUT.append(s)
def chk(n,x,y,tol): ok=abs(x-y)<=tol*max(1,abs(y)); P(f"  {'ok ' if ok else 'BAD'} {n}: {x:.6f} against {y:.6f}"); bad.append(n) if not ok else None
nB=lambda w,T:1/np.expm1(w/T); sgn=-1 if MUT else 1
def ann(N): return np.diag(np.sqrt(np.arange(1,N)),1)
def chi(H,A,p):
    """steady (adiabatic) response d<A>/dJ for H-JA, state = weights p on eigenstates of H; emission minus absorption"""
    E,U=eigh(H); B=U.T@A@U; q=np.array([U[:,i]@p@U[:,i] for i in range(len(E))]); r=0
    dE=E[:,None]-E[None,:]; M=np.abs(B)**2; k=np.abs(dE)>1e-9
    return float(np.sum(np.where(k,M*(q[None,:]-sgn*q[:,None])/np.where(k,dE,1),0)))   # sum_mn |A|^2 (p_n-p_m)/(E_m-E_n)
def gibbs(H,T): E,U=eigh(H); w=np.exp(-(E-E[0])/T); return (U*(w/w.sum()))@U.T
w=.7
P("1. Linear field, linear source: the state drops out")
N=70; a=ann(N); x=a+a.T; H=w*np.diag(np.arange(N))
for T in (.2,1.,2.5): chk(f"heat T={T}: pull times w/2",chi(H,x,gibbs(H,T))*w/2,1,1e-6)
p=np.zeros((N,N)); p[3,3]=.6; p[9,9]=.4; chk("not a heat state (levels 3 and 9)",chi(H,x,p)*w/2,1,1e-6)
# one-way membrane: field a drives field b, b never acts back; Heisenberg equations are linear with any noise
ga,gb,wa,wb=.5,.8,.7,.4
M=np.array([[-1j*wa-ga/2,0],[-np.sqrt(ga*gb),-1j*wb-gb/2]]); s=np.linalg.solve(-M,np.array([1j,0]))
P(f"   one-way pair of modes: steady <a>,<b> per source = {np.round(s,4)}; the noise (any n) has zero mean and does not enter")
# check by quantum simulation: a damped mode in a hot bath, driven; <a> for n=0 and n=2
def lind(n,J=.05,N=45):
    a=ann(N); I=np.eye(N); H=wa*a.T@a-J*(a+a.T); K=lambda A,B:np.kron(B.T,A)
    L=-1j*(K(H,I)-K(I,H))
    for g,c in ((ga*(n+1),a),(ga*n,a.T)): L=L+g*(K(c,c.T)-.5*K(c.T@c,I)-.5*K(I,c.T@c))
    import scipy.sparse as sp, scipy.sparse.linalg as sl
    v=np.eye(N).ravel(order="F"); L[0,:]=v; b=np.zeros(N*N,complex); b[0]=1
    r=sl.spsolve(sp.csc_matrix(L),b).reshape(N,N,order="F"); return np.trace(a@r)/J
r0,r2=lind(0,N=25),lind(1.0,N=32); chk("open mode, bath n=0 and n=1: same steady <a>",abs(r2-r0),0,2e-4)

P("2. Emitter kept in its upper state (fed): recoil = (momentum) x rate x (1+n). It works, the price is power = force x c")
g=np.array([5.9e-3,2e-10,9.36e-11]); yr=3.156e7
for q,t in zip(g,("Earth in the Sun's pull","Sun in the Galaxy","weak pull")): P(f"   {t}: whole rest energy spent in c/g = {299792458/q/yr:.3g} years")

P("3. Pair source A = ab + b'a': one warm soft quantum (w=0.7), one cold heavy one (W=12)")
Na,Nb,W=60,4,12.; a=np.kron(ann(Na),np.eye(Nb)); b=np.kron(np.eye(Na),ann(Nb)); H=w*a.T@a+W*b.T@b; A=a@b+(a@b).T
c0=2/(w+W)
for T in (.15,.5,1.,2.):
    na=nB(w,T); nb=nB(W,T); X=chi(H,A,gibbs(H,T))/c0; chk(f"T={T}: pull over cold pull, want 1+n+n_heavy",X,1+na+nb,2e-4)
P("   second method: exact levels. H-JA has soft energy w_+ = -(W-w)/2+sqrt(((W+w)/2)^2-J^2); <A>=J/sqrt(((W+w)/2)^2-J^2)(1+n+N)")
J_=1e-2;T=1.
for J in (.02,.5):
    E=np.sqrt(((W+w)/2)**2-J*J); wp,Wp=E-(W-w)/2,E+(W-w)/2
    E0,U=eigh(H-J*A); pr=np.exp(-(E0-E0[0])/T); pr/=pr.sum(); m=float(np.sum(pr*np.einsum("ij,ik,kj->j",U,A,U)))
    chk(f"finite source J={J}, T=1, full heat state",m,J/E*(1+sgn*(nB(wp,T)+nB(Wp,T))),2e-4)
P("4. Same with ordinary fields, A=(a+a')(b+b'): crossed process added")
A4=(a+a.T)@(b+b.T)
for T in (.5,1.,2.):
    na=nB(w,T); X=chi(H,A4,gibbs(H,T)); chk(f"T={T}",X/c0,(1+na)+na*(W+w)/(W-w),2e-4)
P("   for W much above w the factor is 1+2n = coth(w/2T), not 1+n")
P("5. Two levels, upper one with weight rho_up=r: stiffness (p_low-p_up/r) = (1-q)/(1+rq), so g/b = 1+(1+r)n")
for r in (0.,.5,1.):
    q=np.exp(-w); chk(f"r={r}",(1+r*q)/(1-q),1+(1+r)*nB(w,1.),1e-9)
P("6. What two-quantum exchange between bodies at distance r really gives (massless pair, all fields at T=H/2pi):")
for y in (.01,.3,1.,3.):
    n=np.arange(-4000,4001); S=np.sum(np.exp(-2*np.abs(n)*y))*y   # y=Hr/c; T sum exp(-2|nu_n|r) over its T=0 value 1/(2 pi r)
    chk(f"Hr/c={y}: factor",S,y/np.tanh(y),1e-3)
P("   the rate is c/r (a distance), not g/c. At 50 kpc, H from 67.4 km/s/Mpc: y=%.1e, factor-1=%.0e"%(50e-3*67.4/299792,(50e-3*67.4/299792)**2/3))
P("   With a heavy partner of mass M the force dies as exp(-M r): no 1/r^2 law at all.")
P("7. Size of the quantum: rate g/c means reduced wavelength c^2/g = 2 pi (c/H)(A/g): beyond the horizon for every g below %.2f A"%(2*np.pi))

# ---------- damped soft mode, r=1 (repair c)
sys.path.insert(0,os.path.join(ROOT,"closure_2026_12_21","SHO_shutoff_swing","SHO7_shape_test")); import sho7_core as s7
def Fd(x,G):
    """2 w <q^2> with damping rate G*H; x=2 pi g/(cH); Matsubara steps nu_n=nH. closed by digamma"""
    from scipy.special import digamma
    y=np.atleast_1d(x)/(2*np.pi); d=np.sqrt((G/2)**2-y**2+0j); r1,r2=G/2+d,G/2-d
    S=np.where(np.abs(d)>1e-9,(digamma(1+r1)-digamma(1+r2))/(2*d+1e-300),0).real
    return 2*y/(2*np.pi)*(1/y**2+2*S)
P("\nRepair c, damped by the horizon"); n=np.arange(1,2000001)
for G in (1.,2.0001):
    y=.8; chk(f"sum against closed form, damping {G:.0f}H",float(Fd(2*np.pi*y,G)[0]),2*y/(2*np.pi)*(1/y**2+2*np.sum(1/(y*y+n**2+G*n))),1e-5)
gal,_=s7.load(); pk=s7.Pack(gal); gN=pk.g+.5*pk.d+.7*pk.b; go=pk.V**2/pk.R*s7.ACC
xg=np.exp(np.linspace(-15,16,20001))
for G in (1.,2.0001):
    b=xg/Fd(xg,G); mono=bool(np.all(np.diff(b)>0))
    for foot,h in (("canonical",np.sqrt(s7.OL)),("alt",1.)):
        A=s7.C*s7.H0*h/2/np.pi; nu=np.exp(np.interp(np.log(gN/A),np.log(b),np.log(xg)))*A/gN; B=.5+np.sqrt(.25+.5*s7.UNIT[foot]/gN)
        m=np.sqrt(np.mean((np.log10(go/gN)-np.log10(nu))**2)); mB=np.sqrt(np.mean((np.log10(go/gN)-np.log10(B))**2))
        P(f"  damping {G:.0f}H {foot}: rms {m:.5f}, minus B {m-mB:+.5f}, monotone {mono}")
P("kappa at the weak end: 1+n %.4f, 1+2n %.4f (both horizons, each on its own footing)"%(np.sqrt(2/(3*np.pi)),2*np.sqrt(2/(3*np.pi))))
chk("kappa from SI numbers",s7.C*s7.H0/2/np.pi/s7.UNIT["alt"],np.sqrt(2/(3*np.pi)),1e-6)
for f,(k,e) in dict(canonical=(.456,.053),alt=(.377,.044)).items(): P(f"  {f}: 1+n off LCK3 by {(.4607-k)/e:+.1f} errors, 1+2n by {(.9213-k)/e:+.1f}")
P("\nL3. a0(z)/a0(0): vacuum horizon 1, 1 (power 0); whole expansion",*[f"z={z}: {np.sqrt(.315*(1+z)**3+.685):.2f}" for z in (1,2)],"(power 1); allowed powers 0 to 1.82")

P("\nL4. Solar System: direct extra pull and the quadrupole from the Galaxy's field (QUMOND form, own integral)")
GM=1.32712e20
nuB=lambda y:.5+np.sqrt(.25+1/y)
_x=np.exp(np.linspace(-20,12,60001)); nuH=lambda y:np.exp(np.interp(np.log(y),np.log(-_x*np.expm1(-_x)),np.log(_x)))/y
def Q2(nu,A,ge):
    from scipy.optimize import brentq
    e=brentq(lambda e:nu(e/A)*e-ge,ge*1e-3,ge)
    c,wc=np.polynomial.legendre.leggauss(80); lr=np.linspace(np.log(1e13),np.log(1e19),6001); r=np.exp(lr)[:,None]; c=c[None]
    gn=np.sqrt((GM/r**2)**2+e*e-2*GM/r**2*e*c); P2=(3*c*c-1)/2
    f=(nu(gn/A)-1)*(3*P2*GM/r**6+3*e*c*(1-c*c-P2)/r**4)*r**3     # r^2 dr = r^3 dlnr
    return 1.5*np.sum((lambda v:(v[1:]+v[:-1])/2)((f*wc).sum(1))*np.diff(lr))
for nm,nu in (("B",nuB),("HOT",nuH)): P(f"  test at a0=1.2e-10, g_e=1.9e-10: {nm} |Q2|={abs(Q2(nu,1.2e-10,1.9e-10)):.2e} /s^2 (Blanchet-Novak, the other field equation: {'3.8e-26' if nm=='B' else '3.0e-26'})")
for foot,h in (("canonical",np.sqrt(s7.OL)),("alt",1.)):
    A=s7.C*s7.H0*h/2/np.pi; P(f"  {foot}: HOT |Q2|={abs(Q2(nuH,A,2.0e-10)):.2e}, B |Q2|={abs(Q2(nuB,.5*s7.UNIT[foot],2.0e-10)):.2e}; direct extra at Saturn exp(-{6.5e-5/A:.1e}); at the Sun's orbit g/b: HOT {1/-np.expm1(-2.0e-10/A):.3f}, B {1+.5*s7.UNIT[foot]/2.0e-10:.3f}")
P("  held-body temperature: constant extra at strong pull 1/(e^{2pi}-1) = %.5f (a change of G, not seen in orbits)"%(1/np.expm1(2*np.pi)))
P("CHECKS","PASS" if not bad else f"FAIL {bad}"); open(os.path.join(HERE,TAG+".out"),"w").write("\n".join(OUT)+"\n"); sys.exit(1 if bad else 0)
