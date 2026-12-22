"""NWT1R blind review: independent checks. numpy only, one thread."""
import numpy as np
pi=np.pi
print("== 1. dual weight h(u)=(2/(pi U))sqrt((U-u)/u), u=w^2, U=W0^2=1: average of 1/(V-u)")
# u=sin^2 t ; P-integral by symmetric subtraction: int dt/(V-sin^2 t) over [0,pi/2] = 0 (P) for 0<V<1
def G(V):
    n=200000; t=(np.arange(n)+.5)*pi/2/n; u=np.sin(t)**2
    c=np.cos(t)**2; cV=1-V
    if V<1: return (4/pi)*np.mean((c-cV)/(V-u))*pi/2      # P int of cV/(V-u) dt is zero
    return (4/pi)*np.mean(c/(V-u))*pi/2
for V in (.013,.37,.91,1.05,2.,10.): 
    print(f"  V={V:6.3f} G={G(V):.5f}  exact={2. if V<=1 else 2*(1-np.sqrt((V-1)/V)):.5f}")
print("  G=2 exactly below W0^2 whatever the sign of the weight; 0<G<2 above: positivity is needed only ABOVE W0.")

print("== 2. stable but NOT passive medium: gyroscopic counterexample")
# unit masses. x (probe acts on it), spring a2, coupled by c to q1; (q1,q2) on a hill (-K) held by a workless v x B force.
def poles(a2,c,K,B):
    Kmat=np.array([[a2,c,0],[c,-K,0],[0,0,-K]],float)
    Gm=np.array([[0,0,0],[0,0,B],[0,-B,0]],float)    # xdd = -Kmat x + Gm xd
    A=np.block([[np.zeros((3,3)),np.eye(3)],[-Kmat,Gm]])
    return np.linalg.eigvals(A)
def chi(V,a2,c,K,B):
    D=-K-V; cq=D/(D*D-V*B*B)
    return 1/(a2-V-c*c*cq)

for K in (100.,1000.):
  B=K                       # slow mode Omega^2 ~ K^2/B^2 = 1, norm K/B^2
  for s in (.5,.8,.9,.95):
    c=s*np.sqrt(B*B/K)
    # largest a2 below 1-2s that is stable
    for a2 in 1-2*s-np.linspace(0,.2,20001):
        # char. polynomial in V: (a2-V)(D^2-V B^2)-c^2 D
        P=np.poly1d([-1,a2]); D=np.poly1d([-1,-K]); Q=D*D-np.poly1d([B*B,0])
        r=(P*Q-c*c*D).roots
        if np.all(abs(r.imag)<1e-12) and np.all(r.real>0): break
    else: continue
    c0=chi(0,a2,c,K,B); V1=min(r.real); g=np.linspace(0,V1*(1-1e-6),20001)
    keep=chi(g,a2,c,K,B).min()/c0
    ev=poles(a2,c,K,B)
    # weights (residues in V): sum must be 1 = f-sum
    num=(D*D-np.poly1d([B*B,0])); den=P*Q-c*c*D
    w=np.array([-num(x)/den.deriv()(x) for x in r.real])
    print(f"  K=B={K:6.0f} s={s:.2f} a2={a2:+.4f} max growth={ev.real.max():.1e} chi0={c0:8.2f} W0^2={V1:.4f} kept>={keep:.3f} chi0*W0^2/(2S)={c0*V1/2:6.2f}  sum of weights={w.sum():.6f} min weight={w.min():.2f}")
print("  ratio > 1 beats the claim with S exact, all kinetic energies positive, no growing mode; negative weight = not passive.")

print("== 3. homogeneous streams, any F(v)>=0, with self-gravity: random search (cold-to-warm streams at +-v_j)")
rng=np.random.default_rng(7); top=0; nst=0
for it in range(20000):
    n=rng.integers(1,4); v=rng.uniform(0,3,n)*(rng.random(n)<.7); cs=10**rng.uniform(-1.5,.5,n); rho=rng.dirichlet(np.ones(n))
    al=10**rng.uniform(-2,1.0)
    N=np.poly1d([0.]); Dn=np.poly1d([1.])
    for vj,cj,rj in zip(v,cs,rho):
        for sg in (1,-1):
            d=np.poly1d([-1,2*sg*vj,cj**2-vj**2]); N=N*d+rj/2*Dn; Dn=Dn*d
    den=Dn-al*N; r=den.roots
    if abs(r.imag).max()>1e-7: continue
    nst+=1; c0=N(0)/den(0)
    if c0<=0: continue
    lo=abs(r.real).min(); g=np.linspace(0,lo*(1-1e-5),400); k=N(g)/den(g)/c0
    for eps in (.1,.5):
        bad=np.where(k<1-eps)[0]; w=g[bad[0]-1] if len(bad) else lo
        q=(1-eps)*c0*w*w/2
        if q>top: top=q; arg=(eps,v.round(3),cs.round(3),rho.round(3),round(al,3))
print(f"  stable cases {nst}; largest (1-eps)chi0 W0^2/(2S) = {top:.3f} at {arg}")

print("== 4. step 3 of the brief: M_b=10^10.45, r=30 kpc, w=100 km/s, ambient 2.28e-27")
Gn=6.6743e-11; M=10**10.45*1.98841e30; kpc=3.0856776e19; r=30*kpc; w=1e5
gN=Gn*M/r**2
for a0 in (9.36e-11,1.13e-10):
    g=(gN+np.sqrt(gN**2+4*gN*a0))/2; nut=g/gN; nur=(a0+g)**2/(g*g+2*a0*g)
    print(f"  a0={a0:.3g} gN={gN:.3e} g={g:.3e} nu tangential={nut:.3f} radial={nur:.3f}")
    for eps in (.1,.5):
      for l in (1,2):
        f=[(1-eps)*(n-1)*(w*l/r)**2/(8*pi*Gn)/2.28e-27 for n in (nut,nur)]
        print(f"    eps={eps} k={l}/r  required/ambient: tangential {f[0]:.3g}  radial {f[1]:.3g}")
    # density of the law's own halo at r, isolated: M_app=g r^2/G ; dM/dr=4 pi r^2 rho
    h=1e-5*r; Mh=lambda R:(lambda x:(x+np.sqrt(x*x+4*x*a0))/2-x)(Gn*M/R**2)*R*R/Gn
    rh=(Mh(r+h)-Mh(r-h))/(2*h)/(4*pi*r*r); print(f"    law's own halo density at r / ambient = {rh/2.28e-27:.3g}")
