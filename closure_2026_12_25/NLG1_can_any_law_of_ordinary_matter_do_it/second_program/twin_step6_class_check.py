"""Is MOND inside class 1?  Exact QUMOND monopole for a Plummer body in a uniform outside pull:
 g(r) = < nu(|gN+gNe|/a0) (gN+gNe).rhat > over the sphere (Gauss's law on div(nu gN)); S^2 = (1/3) int rho r g dV / M (1D, virial).
 The outside pull is the Newtonian pull of a Milky Way of stars and gas (exponential disc in its plane + bulge), not a flat curve."""
import numpy as np
from scipy.special import iv, kv
G = 4.30091e-3; A0U = 1e-10*3.0857e16/1e6
NU = {"simple": lambda y: .5+np.sqrt(.25+1/y), "standard": lambda y: np.sqrt(.5+np.sqrt(.25+1/y**2)), "exp": lambda y: 1/(-np.expm1(-np.sqrt(y))),
      "deep": lambda y: 1/np.sqrt(np.minimum(y, 1)), "n=3": lambda y: (.5+np.sqrt(.25+y**-3.))**(1/3)}
c, wc = np.polynomial.legendre.leggauss(24); u, wu = np.polynomial.legendre.leggauss(48); m = .5*(u+1); wu = wu*.5       # m = mass share
q = m**(1/3); s = q/np.sqrt(1-q*q)                                                                                          # Plummer radius / a
def gNe(R):                                                       # R in kpc; pc-based units
    Md, Rd, Mb, ab = 5.5e10, 3.0e3, 1.0e10, 500.; x = R*1e3/(2*Rd)
    return G*Md/(2*Rd**3)*R*1e3*(iv(0, x)*kv(0, x)-iv(1, x)*kv(1, x))+G*Mb/(R*1e3+ab)**2
def S2(M, a, R, nu, a0):
    gi = G*M[:, None]*m/(s*a[:, None])**2/a0; ge = (gNe(R)/a0)[:, None, None]; gi_ = gi[:, :, None]
    y = np.sqrt(gi_**2+ge**2+2*gi_*ge*c); f = (NU[nu](y)*(gi_+ge*c)*wc*.5).sum(-1)
    return (f*a0*s*a[:, None]*wu).sum(-1)/3
rng = np.random.default_rng(6); N = 20000
def draw(): return np.exp(rng.uniform(np.log(300), np.log(4e7), N)), np.exp(rng.uniform(np.log(1), np.log(2500), N)), np.exp(rng.uniform(np.log(.7), np.log(400), N))
P, Q = draw(), draw(); near = [p*np.exp(.3*rng.standard_normal(N)) for p in P]
for nu in NU:
    for a0 in (.6, 1.2, 2.4):
        o = []
        for q2 in (Q, near):
            L = .5*np.log(S2(*P, nu, a0*A0U)/S2(*q2, nu, a0*A0U)); d = .5*(np.maximum(np.log(P[0]/q2[0]), 0)+np.maximum(np.log(q2[1]/P[1]), 0)+np.maximum(np.log(P[2]/q2[2]), 0))
            o.append(((L-d) > 1e-4).mean()); o.append((L-d).max())
        print(f"{nu:9s} a0 {a0}: far pairs broken {o[0]:.4f}, largest excess in ln S {o[1]:+.4f}; near pairs broken {o[2]:.4f}, largest {o[3]:+.4f}", flush=True)
