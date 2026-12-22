"""Audit 1: static equations, max rule, threshold, and the fork (own code; units a0 = 1). python3 -B a1_static_and_fork.py"""
import numpy as np, math
from scipy.optimize import linprog
rng=np.random.default_rng(1)
Fp=lambda x:x*x/(1+x); Fcp=lambda x:x/(1+x)
F=lambda x:x*x/2-x+np.log1p(x); Fc=lambda x:x-np.log1p(x)
law=lambda b:b/2+np.sqrt(b*b/4+b)
f=1/6.41; s0=(1-math.sqrt(1-f))**2
# 1. general directions, 3D: minimise U - N.y - P.u by proximal-free descent: stationarity with subgradient at u=0
print("== 1. general directions: predicted state  y || N, u || P, y+u = law(|P|-s), Fc'(y) = |N|-|P|+s ; locked if |P| <= F'(|N|)+s")
bad=0;par=0.
for s in (0,s0):
    for _ in range(3000):
        b=10**rng.uniform(-3,1); c=10**rng.uniform(-3,1); d1=rng.normal(size=3); d1/=np.linalg.norm(d1); d2=rng.normal(size=3); d2/=np.linalg.norm(d2)
        P=b*d1; N=P+c*d2; n,p=np.linalg.norm(N),np.linalg.norm(P)
        U=lambda y,u:Fc(np.linalg.norm(y,axis=-1))+F(np.linalg.norm(y,axis=-1)+np.linalg.norm(u,axis=-1))+s*np.linalg.norm(u,axis=-1)-(y@N)-(u@P)
        if p<=Fp(n)+s: y,u=N,0*N
        else:
            T=law(p-s); k=n-p+s
            if k<=0: y=0*N; yy=0
            else: yy=k/(1-k); y=yy*N/n
            u=(T-yy)*P/p if T>yy else None
            if u is None: bad+=1; continue
            if k<=0: # y=0: corner of |y|; still a minimum if |N| <= F'(T)
                u=T*P/p
        e0=U(y,u); q=10**rng.uniform(-4,1,(400,1)); z=U(y+q*rng.normal(size=(400,3))*max(n,1e-3),u+q*rng.normal(size=(400,3))*max(n,1e-3))
        if (z<e0-1e-10*(1+abs(e0))).any(): bad+=1
print("   6000 random cases (3D, any angle): states beaten by a random trial state:",bad)
# 2. parallel rule by brute grid
w=0
for s in (0,s0):
    for _ in range(60):
        b=10**rng.uniform(-3,1);c=10**rng.uniform(-3,1); lo=np.array([0,0.]);hi=np.array([3*(b+c)+3*law(b)]*2)
        for it in range(40):
            Y,Ug=np.meshgrid(np.linspace(lo[0],hi[0],41),np.linspace(lo[1],hi[1],41),indexing="ij"); E=Fc(Y)+F(Y+Ug)+s*Ug-(b+c)*Y-b*Ug; i=np.unravel_index(E.argmin(),E.shape); cen=np.array([Y[i],Ug[i]]); h=(hi-lo)*0.3; lo=np.maximum(cen-h/1.0,0); hi=lo+2*h
        w=max(w,abs((cen.sum())/max(law(max(b-s,0)),b+c)-1))
print(f"== 2. parallel rule max(law(b-s), b+c) by grid descent: worst {w:.1e}")
T=np.geomspace(1e-5,1e3,2000001); print(f"== 3. least threshold: max over T of f T - F'(T) = {np.max(f*T-Fp(T)):.8f}, formula {s0:.8f}, at T = {T[np.argmax(f*T-Fp(T))]:.4f}; mix opens below {f/(1-f):.4f}")
print("== 4. THE FORK. Dual energy H*(N,P) convex; y = dH*/dN, u = dH*/dP; ordinary matter feels y+u, share_fork bounds u only.")
# counterexample: H* = max(N^2/2 smooth, plane) -> smooth it: H* = N^2/2 + softplus. Check mix exactly Newton at EVERY N, total > N for smaller share.
# H itself = convex conjugate of H*: H(y,u) = |y|^2/2 for u=0 (Newton line) and one more allowed state (y1,u1) with cost h1; hull taken.
def ce(p,Nq):
    d=Nq*(f-p)/(1-f); beta=-d*d/(2*Nq*(f-p))*(1+1e-6); y1=Nq+d-beta*f; return y1,beta,(Nq+d)**2/2
for p in (0.038,0.08):
    Nq=0.03; y1,u1,h1=ce(p,Nq)
    # energies: H(y,0)=y^2/2, H(y1,u1)=h1, +inf elsewhere (or any larger number)
    Ns=np.linspace(0,1,200001); gap=(Ns*y1+f*Ns*u1-h1)-Ns**2/2; e_other=Nq*y1+p*Nq*u1-h1-Nq**2/2
    print(f"   share {p}: extra state y = {y1:.5f}, u = {u1:.5f} (pull N = {Nq}); cosmic mix: gain of that state over Newton, largest over all N = {gap.max():.1e} (<= 0: mix is Newton at every pull); smaller share: gain {e_other:+.1e} > 0, so it is picked; ordinary matter then feels {y1+u1:.5f} = {(y1+u1)/Nq:.4f} N although u < 0")
    print(f"   bound for any energy that leaves the mix to Newton at EVERY pull: total <= N (1 + (f-p)/(2(1-f))) = {1+(f-p)/(2*(1-f)):.4f} N")
print("   with the mix Newtonian at ONE pull only (the premise as Lean and RESULT have it): state (y1,u1) = (3N, -tiny): ")
N=0.03;p=0.04;y1,u1=3*N,-0.2*N; h1=N*y1+p*N*u1-N*N/2-1e-9; g_mix=N*y1+f*N*u1-h1-N*N/2; print(f"   at N: smaller share gains {N*y1+p*N*u1-h1-N*N/2:+.1e} -> picks y+u = {(y1+u1)/N:.2f} N; mix gains {g_mix:+.1e} -> stays Newton at that N; mix at 1.2 N gains {1.2*N*y1+f*1.2*N*u1-h1-(1.2*N)**2/2:+.1e} (leaves Newton at other pulls)")
print("== 5. the law read by the SUM (u = 0 always) meets the Lean premise 'mix feels no extra pull' although the mix is NOT Newtonian: law(0.03)/0.03 =",round(law(0.03)/0.03,2))
# how strong is what the fork forbids: law over N in outskirts
