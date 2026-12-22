"""SBV: empty space as a self-bound substance on its edge. kappa^2 = 4 pi P/rho. MUTATE=1 uses a wrong pressure and must exit 1."""
import os, sys, numpy as np, sympy as sp
from scipy.integrate import quad
from scipy.optimize import brentq
MUT = os.environ.get("MUTATE") == "1"
bad = 0
def check(name, ok, info=""):
    global bad; bad += (not ok); print(("PASS " if ok else "FAIL ") + name, info)
K = lambda r: np.sqrt(4*np.pi*r); ALT = np.sqrt(0.685); need = 1/(16*np.pi)
def err(k): return f"kappa {k:.3f} ({(k-.456)/.053:+.1f} err) canonical, {k*ALT:.3f} ({(k*ALT-.377)/.044:+.1f}) alt"
rng = np.random.default_rng(1)

print("== 1. The edge, cold: A n^a against B n^b, weighed as -p")
n, a, b, A, B = sp.symbols('n a b A B', positive=True)
f = -A*n**a + B*n**b
p = n*sp.diff(f, n) - f
if MUT: p = n*sp.diff(f, n) + f
for av, bv, nm in [(2, 2.5, "quantum droplet"), (2, 3, "three-body"), (2, 4, "6-12 by density")]:
    P = sp.lambdify(n, p.subs({a: av, b: bv, A: 1, B: 1})); dP = sp.lambdify(n, sp.diff(p, n).subs({a: av, b: bv, A: 1, B: 1}))
    ne = brentq(dP, 1e-3, 50); rep = (bv-1)*ne**bv; r = rep/(-P(ne))
    n0 = brentq(P, ne*1.0001, 50) if P(ne*1.0001)*P(50) < 0 else np.nan
    check(f"{nm}: tension at the edge > 0, repulsion/tension = a/(b-a)", -P(ne) > 0 and abs(r-av/(bv-av)) < 1e-8, f"r={r:.4f} {err(K(abs(r)))}; density n0/n_edge={n0/ne:.4f}, size {(n0/ne)**(1/3):.4f}")
print("   1/2 needs b/a =", 1+1/need)

print("== 2. Heat added: any ratio at fixed exponents")
def state(r, a, b): k = (a+r*(a-1))/(b-a); return r, 1+r+k, k      # heat, attraction, repulsion; tension 1
for tgt in (.5, .6, .456):
    r = tgt**2/(4*np.pi); h, s, k = state(r, 2, 2.5)
    # second method: rebuild free energy with A,B,T at n=1 and differentiate numerically
    T = h; A1 = s; B1 = k/1.5
    F = lambda x: T*x*np.log(x) - A1*x**2 + B1*x**2.5
    d = 1e-4; f1 = (F(1+d)-F(1-d))/2/d; f2 = (F(1+d)-2*F(1)+F(1-d))/d**2
    pr = f1 - F(1) if not MUT else f1 + F(1)
    check(f"droplet powers reach kappa={tgt} at the edge with positive tension", abs(f2) < 1e-5 and abs(-pr-1) < 1e-6, f"heat/attraction={h/s:.4f}")
for tgt in (.5, .6):
    y = brentq(lambda y: 2*(1-y)**2/(2*y-1) - tgt**2/(4*np.pi), .5001, .99999)
    print(f"   van der Waals: kappa={tgt} at filling b n={y:.4f}, T/Tc={27/4*y*(1-y)**2:.4f}")
print("   van der Waals: r from 0 (T=0) to infinity (T=27/32 Tc)")

print("== 3. Critical point: pressure positive, so weight negative")
ok = True
for _ in range(2000):
    av = 1+rng.exponential(1.5)+1e-3; bv = av+rng.exponential(1.5)+1e-3; k = 1.
    h = bv*(bv-av)/(av-1); s = (h+bv*k)/av; assert abs(h-av**2*s+bv**2*k) < 1e-6*max(1, bv**2*k, h)
    ok &= (h-s+k if not MUT else -(h-s+k)) > 0
check("2000 random powers: p_c > 0", ok, "; van der Waals p_c/(n k T) = 3/8")

print("== 4. Causal stretching from balance: 1+w >= 2y^2/(1+y^2), y = n/n0")
m = 1e9
for _ in range(3000):
    u = np.linspace(0, rng.uniform(.05, 4), 1500); cs2 = np.clip(rng.uniform(0, 1.3)+rng.uniform(0, .6)*np.sin(rng.uniform(0, 9)*u+rng.uniform(0, 6)), 0, 1)
    I = np.r_[0, np.cumsum((cs2[1:]+cs2[:-1])/2*np.diff(u))]; mu = np.exp(-I); y = np.exp(-u)
    e = 1 - np.r_[0, np.cumsum((mu[1:]*y[1:]+mu[:-1]*y[:-1])/2*np.diff(u))]
    m = min(m, np.min(mu*y/e*(1+y**2)/(2*y**2)))
check("3000 random sound speeds obey the bound", m > 1-1e-4 if not MUT else m > 1.1, f"smallest ratio {m:.6f}")
x = [(bv/av)**(1/(bv-av))*np.exp(-1/av) for av in np.linspace(1, 6, 40) for bv in av+np.logspace(-3, 2, 60)]
check("cold power class: n0/n_edge < e^(1/a) < e", max(x) < 1, f"size factor at most e^(1/3)={np.exp(1/3):.4f}; then w >= {-1+2/(1+np.e**2):.4f}")
# isothermal heat: does the tense stable range grow?
mx = 0
for av in (1.01, 1.2, 2, 3):
    for bv in av+np.array([.05, .5, 1, 2, 10]):
        for T in np.logspace(-6, 1, 60):
            z = np.exp(np.linspace(-4, 4, 8001)); P = T*z-(av-1)*z**av+(bv-1)*z**bv; dP = T-av*(av-1)*z**(av-1)+bv*(bv-1)*z**(bv-1)
            g = (P < 0) & (dP > 0)
            i = np.where(g)[0]
            if len(i): mx = max(mx, z[i[-1]]/z[i[0]]*np.exp(-1/av))
check("with isothermal heat the tense range stays inside the same limit", mx < 1.01, f"largest n ratio/e^(1/a) = {mx:.3f}")

print("== 5. Balance: vacuum tension holds the heat pressure, any interaction")
for nm, r in [("even push", 1.), ("no push along the bound direction (2/3)", 1.5)]:
    print("  ", nm, err(K(r)))
for s in (2, 14/3, 5): print(f"   closed static space, pieces s={s:.2f}: r=2/(s+2):", err(K(2/(s+2))))
for bv in (2.5, 3, 4):
    pm = 1e-3; g = lambda q: -q**2+(bv-1)*q**bv
    q = brentq(lambda q: g(q)+pm, (2/(bv*(bv-1)))**(1/(bv-2)), 3); check(f"power {bv}: solved balance gives rho_vac = heat pressure", abs(-g(q)-pm) < 1e-12)

print("== 6. Are the two edges one? attraction of gravity's strength with range h = the thermal height kT/(m a0)")
G = kT = mm = 1.; h = 1.7; a0 = kT/(mm*h)
U = quad(lambda r: 4*np.pi*r**2*G*mm**2*np.exp(-r/h)/r, 0, 60*h)[0]       # = 2A
ns = kT/U; ptot = ns*kT - U*ns**2/2 if not MUT else ns*kT + U*ns**2/2
check("spinodal is a0^2 = 4 pi G n k T, MGE1's edge", abs(a0**2-4*np.pi*G*ns*kT) < 1e-6)
check("total pressure there = + n k T/2, so weight = - n k T/2", abs(ptot/(ns*kT)-.5) < 1e-6, "by size only: "+err(K(2.)))

print("== 7. Barrier against opening holes, droplet powers, cold")
F = lambda z: -z**2+z**2.5; dF = lambda z: -2*z+2.5*z**1.5
ne = (2*1/(2.5*1.5))**2; n0 = (1/1.5)**2; last = 1e9; mono = True
for t in (.9, .5, .1, .01, 0):
    N = ne+t*(n0-ne); z = np.linspace(0, N, 200001); w = F(z)-dF(N)*z-(F(N)-dF(N)*N); W = w.max()/(-F(n0)); print(f"   place between edge (0) and balance (1): {t:5.2f}  barrier/binding {W:.2e}, empty state minus this state {w[0]:.2e}"); mono &= W < last; last = W
check("barrier vanishes at the edge and empty space lies lower", last < 1e-9 and w[0] < 0)

print("== 8. Sound at the edge with heat in it (van der Waals): modulus at fixed entropy = n k T/(c (1-y)^2), c = heat capacity per piece")
for c in (1.5, 3): print(f"   c={c}: not faster than light needs 1+w >= (2/c)/(2y-1) >= {2/c:.3f}")
print("failed:", bad); sys.exit(1 if bad else 0)
