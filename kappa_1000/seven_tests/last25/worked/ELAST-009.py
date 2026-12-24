"""ELAST-009: Greenhill's number, the stiffness a thread gets from its own 1/r force, and the pull it bears."""
import numpy as np
from scipy.special import jv
from scipy.optimize import brentq
from scipy.linalg import eigh
np.seterr(all="ignore")
END="Adopts nothing. kappa = 1/2 FITTED; not theory closed."
j=brentq(lambda x:jv(-1/3,x),1.5,2.2); g1=2.25*j*j
# second way: energy with slope t(z)=sum c_n sin((n-1/2) pi z), clamped at 0, free at 1
M=12; z=(np.arange(20000)+.5)/20000; n=np.arange(1,M+1)-.5
S=np.sin(np.pi*np.outer(n,z)); C=np.pi*n[:,None]*np.cos(np.pi*np.outer(n,z))
g2=eigh(C@C.T,(S*(1-z))@S.T,eigvals_only=True)[0]
print(f"Greenhill: weight x L^3/stiffness = {g1:.4f} (Bessel root {j:.5f}), {g2:.4f} (energy)")
# self-force of a gently curved thread, energy change / (G mu^2 k^2 L^3)
def dU(k,N=4000):
    s=(np.arange(N)+.5)/N  # separations; pairs weight (1-s)
    return np.mean((1-s)*(1/(2/k*np.sin(k*s/2))-1/s))/k**2
for k in (.2,.05): print(f"sum over pairs of (1/chord-1/s), over k^2 L^3: {dU(k):.6f}  (1/144 = {1/144:.6f})")
print("attracting thread: stiffness = -G mu^2 L^2/72 (negative: it folds up); repelling: +G mu^2 L^2/72")
p=g1/72; K=np.sqrt(8*np.pi/3)
print(f"repelling thread, mu = rho_DE A, L = c/H_L: g = {p:.4f} G rho_DE A/L")
for nme,A in (("A = L^2",1),("A = pi L^2",np.pi),("A = 4 pi L^2",4*np.pi),("A = pi (L/100)^2",np.pi/1e4)):
    q=p*A*3/(8*np.pi); print(f"  {nme:18s} q {q:.3e}  kappa {K*q:.3e} / {K*q/1.21:.3e}")
print(f"  kappa = 1/2 asks A = {.5/K/(p*3/(8*np.pi)):.2f} L^2")
print(f"stiffness from the thread's own width, about rho_DE c^2 A^2: q = {g1:.3f} A/L^2; kappa = 1/2 asks A = {.5/K/g1:.4f} L^2")
print(f"weight not cancelled, tension rho_DE c^2 A, no stiffness: folds at g L = c^2, q = 1, kappa {K:.3f}/{K/1.21:.3f}")
print("weight per length of a thread with energy e and tension T: g (e - T)/c^2; vacuum thread e = T: 0")
print(END)
