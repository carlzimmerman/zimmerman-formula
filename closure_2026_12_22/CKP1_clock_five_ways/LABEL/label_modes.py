"""CKP1 LABEL P2: is a halo on the law, with all directions n agreeing, a bottom or a top of the push energy?
Small turn theta(x) of n. Energy change dW = -(1/2) int rho theta (Y0 theta - Z), div(m grad Z) = -4 pi G rho theta, m = D/E = 1/(1+E/a0), Y0 = int_r^inf E dr.
K = stiffness of n per mass: energy (1/2) rho K |grad n|^2. Kc = largest of int rho theta (Y0 theta - Z) / int rho |grad theta|^2: the least K that holds the halo. I = inertia of n (length^2): growth rate^2 = eigenvalue / I.
python3 -B label_modes.py [mutate]   (mutate: push turned round, like attracts like; must read STABLE everywhere, exit 1)"""
import sys, os, numpy as np
from scipy.linalg import eigh
MUT = "mutate" in sys.argv; sg = -1. if MUT else 1.; HERE = os.path.dirname(os.path.abspath(__file__)); L = []
G = 4.30091e-6; CV = 1e6 / 3.0856776e19; A0 = dict(canonical=9.3603e-11 / CV, alt=1.1312e-10 / CV)   # (km/s)^2/kpc
ERG = 1.98841e33 * 1e10; GY = 1.0227                                      # Msun (km/s)^2 -> erg; km/s -> kpc/Gyr
def P(s): print(s, flush=True); L.append(s)
def law(Mb, ah, a0, x): gN = G * Mb / (x + ah) ** 2; return (gN + np.sqrt(gN ** 2 + 4 * a0 * gN)) / 2, gN
def run(Mb, ah, a0, R, n=260, rmin=.05, far=3e4):
    r = np.exp(np.linspace(np.log(rmin), np.log(R), n)); dl = np.log(r[1] / r[0]); r = np.r_[r, np.exp(np.arange(np.log(R) + dl, np.log(far), dl))]
    def Mh(x): y = np.minimum(x, R); g, gN = law(Mb, ah, a0, y); return (g - gN) * y ** 2 / G              # charge inside x; none beyond the edge R
    def Df(x): return G * Mh(x) / x ** 2
    def E(x): D = Df(x); return D / (1 - D / a0)
    rm = np.sqrt(r[1:] * r[:-1]); h = np.diff(r); Em = E(rm); Y0 = np.r_[np.cumsum((Em * h)[::-1])[::-1], 0] + E(r[-1:]) * r[-1]
    N = len(r); m = 1 / (1 + Em / a0); dM = np.diff(Mh(r[:n])); w = np.zeros(n); w[:-1] += dM / 2; w[1:] += dM / 2; w[0] += Mh(r[0]); y0 = Y0[:n]; out = {}
    g, gN = law(Mb, ah, a0, r[:n]); out["bal"] = np.max(np.abs(E(r[:n]) / g - 1))                          # rest: push = whole pull
    i = np.arange(N - 1); j = np.arange(n - 1)
    for l in (0, 1, 2, 3):
        S = np.zeros((N, N)); c = m * rm ** 2 / h; S[i, i] += c; S[i + 1, i + 1] += c; S[i, i + 1] -= c; S[i + 1, i] -= c
        q = l * (l + 1) * m * h / 2; S[i, i] += q; S[i + 1, i + 1] += q; S[-1, -1] += (l + 1) * r[-1]      # beyond the grid Z ~ r^-(l+1)
        B = np.zeros((N, n)); B[np.arange(n), np.arange(n)] = w; Z = G * np.linalg.solve(S, B)[:n]
        Q = np.diag(w * y0) - w[:, None] * Z; Q = sg * (Q + Q.T) / 2
        if l == 0: out["zero"] = abs(Q.sum()) / (w * y0).sum()
        T = np.zeros((n, n)); c = dM / h[:n - 1] ** 2; T[j, j] += c; T[j + 1, j + 1] += c; T[j, j + 1] -= c; T[j + 1, j] -= c; T[np.arange(n), np.arange(n)] += l * (l + 1) * w / r[:n] ** 2
        e = eigh(Q, np.diag(w), eigvals_only=True); k = 1 if l == 0 else 0                                 # l = 0: the turn of the whole halo costs nothing, so theta(r0) = 0
        out[l] = (eigh(Q[k:, k:], T[k:, k:], eigvals_only=True)[-1], e[-1])
    D = Df(rm); Wp = ((Em * D - (a0 * Em - a0 ** 2 * np.log1p(Em / a0))) * rm ** 2 * h).sum() / G; out.update(v=np.sqrt(g[-1] * R), Mh=float(Mh(R)), Y0=Y0[0], Ym=(w * y0).sum() / w.sum(), W=Wp * ERG); return out
BAD = 0; KK = {}
for f, a0 in A0.items():
    for Mb, ah in ((1e9, 1.), (2e10, 2.5), (1e11, 4.)):
        for R in (50., 100., 200.):
            o = run(Mb, ah, a0, R); K = max(o[l][0] for l in range(4)); ei = max(o[l][1] for l in range(4)); KK[f, Mb, R] = K; un = K > 1e-3 * (o["v"] * R) ** 2; BAD += un
            P(f"{f} Mb {Mb:.0e} edge {R:.0f} kpc: v {o['v']:.0f} km/s, charge {o['Mh']:.2e} Msun, push energy {o['W']:.1e} erg, rest to {o['bal']:.0e}, sqrt Y0 centre {np.sqrt(o['Y0']):.0f}, mean {np.sqrt(o['Ym']):.0f} km/s; whole turn {o['zero']:.0e}; growth times sqrt I {np.sqrt(max(ei, 0)):.0f} km/s; Kc for l = 0..3 in (v R)^2: " + " ".join(f"{o[l][0] / (o['v'] * R) ** 2:.3f}" for l in range(4)) + f"; sqrt Kc {np.sqrt(max(K, 0)):.3g} km/s kpc -> {'SCRAMBLES' if un else 'STABLE'}")
if not MUT:
    a, b = run(2e10, 2.5, A0["canonical"], 100.), run(2e10, 2.5, A0["canonical"], 100., 520); P("twice the grid, 2e10, 100 kpc, canonical: Kc ratio for l = 0..3 " + " ".join(f"{b[l][0] / a[l][0]:.4f}" for l in range(4)))
    P("\nWhat the least stiffness means, edge 100 kpc, one K for all three galaxies")
    for f in A0:
        s = np.sqrt(max(KK[f, M, 100.] for M in (1e9, 2e10, 1e11))); P(f"{f}: sqrt K at least {s:.3g} km/s kpc")
        for cn in (10., 30., 100., 300., 299792.458): P(f"   waves of n at {cn:g} km/s: sqrt I {s / cn:.3g} kpc; 100 kpc lined up after {100 / (cn * GY):.3g} Gyr at best; reach in 3 and 13 Gyr {cn * GY * 3:.0f}, {cn * GY * 13:.0f} kpc")
        for z, xi in ((3000, 1.), (3000, .1), (100, 1.), (20, 1.), (3, 1.)): x = xi * 1e3 / (1 + z); P(f"   directions differing over {xi:g} Mpc (comoving) at redshift {z}: gradient energy over rest energy {s ** 2 / 2 / (x * 299792.458) ** 2:.2g}")
P(f"{BAD} of 18 halos scramble by their own push" + (" (CONTROL with the push turned round: must be 0, exit 1)" if MUT else "")); P("Termination line: CKP1 LABEL; information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.")
open(HERE + ("/label_modes_mutate.out" if MUT else "/label_modes.out"), "w").write("\n".join(L) + "\n"); sys.exit((1 if BAD == 0 else 2) if MUT else 0)
