"""Audit of HBI1: the law applied to the Sun's own motion. Own code; nothing imported. Information only; footings never pooled.
B1 speaks of every body and its own pull. The Sun is pulled by Jupiter at 2.1e-7 m/s^2, far weaker than any planet, so a tail that falls as 1/g is largest
there. Question: after a Newtonian ephemeris fit has absorbed what it can, how much is left in the measured distance Earth-Mars?
Method: Newtonian orbits of Sun, Venus, Earth+Moon, Mars, Jupiter, Saturn for 35 years, with the response of every position to 36 starting values, six
masses and the extra pull carried along (variational equations). Then weighted least squares, and a check with full orbits.
Mars distance every 10 days for 30 years, 1.5 m; Saturn distance every 30 days in 2004.5 to 2017.7, 25 m (the record's own choices, agentE_solar_reflex.py).
Run: python3 audit_sun_reflex.py > audit_sun_reflex.out
"""
import os, sys, math
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[k] = "1"
import warnings; warnings.filterwarnings("ignore")
import numpy as np
from scipy.integrate import solve_ivp
AU, DAY, YR = 1.495978707e11, 86400., 365.25; SI = DAY**2/AU                 # m/s^2 -> AU/day^2
NAME = ["Sun", "Venus", "Earth", "Mars", "Jupiter", "Saturn"]
GM = np.array([1.32712440018e20, 3.24858592e14, 4.0350323563e14, 4.2828375816e13, 1.267127641e17, 3.79405848418e16])*DAY**2/AU**3
EL = [(.72333566, .00677672, 3.39467605, 181.9790995, 131.60246718, 76.67984255), (1.00000261, .01671123, -.00001531, 100.46457166, 102.93768193, 0.),
      (1.52371034, .0933941, 1.84969142, -4.55343205, -23.94362959, 49.55953891), (5.202887, .04838624, 1.30439695, 34.39644051, 14.72847983, 100.47390909),
      (9.53667594, .05386179, 2.48599187, 49.95424423, 92.59887831, 113.66242448)]     # JPL approximate elements, J2000: a, e, i, L, varpi, node
def start():
    r, v = np.zeros((6, 3)), np.zeros((6, 3))
    for k, (a, e, i, L, w, O) in enumerate(EL, 1):
        i, L, w, O = map(math.radians, (i, L, w, O)); M = (L - w) % (2*math.pi); E = M
        for _ in range(50): E -= (E - e*math.sin(E) - M)/(1 - e*math.cos(E))
        m = GM[0] + GM[k]; n = math.sqrt(m/a**3); q = math.sqrt(1 - e*e); u = w - O; rr = a*(1 - e*math.cos(E))
        x = np.array([a*(math.cos(E) - e), a*q*math.sin(E), 0]); y = np.array([-math.sin(E), q*math.cos(E), 0])*n*a*a/rr
        Rz = lambda t: np.array([[math.cos(t), -math.sin(t), 0], [math.sin(t), math.cos(t), 0], [0, 0, 1]]); Rx = np.array([[1, 0, 0], [0, math.cos(i), -math.sin(i)], [0, math.sin(i), math.cos(i)]])
        Q = Rz(O)@Rx@Rz(u); r[k], v[k] = Q@x, Q@y
    return r - (GM@r)/GM.sum(), v - (GM@v)/GM.sum()
def pulls(r, gm):
    d = r[None] - r[:, None]; s2 = (d**2).sum(-1) + np.eye(6); s3 = s2**-1.5*(1 - np.eye(6)); return d, s2, s3, np.einsum("j,ij,ijk->ik", gm, s3, d)
def orbit(r0, v0, gm, T, t, who=(0,)):                                       # full equations; T = tail strength (extra pull = T/g along g) for the bodies in who
    def f(_, z):
        r = z[:18].reshape(6, 3); a = pulls(r, gm)[3]
        if T:
            for b in who: a[b] = a[b]*(1 + T/(a[b]@a[b]))
        return np.concatenate([z[18:], a.ravel()])
    return solve_ivp(f, (0, t[-1]), np.concatenate([r0.ravel(), v0.ravel()]), method="DOP853", rtol=1e-13, atol=1e-16, t_eval=t).y[:18].T.reshape(-1, 6, 3)
VS = .01                                                                     # unit for starting speeds, AU/day
def linear(r0, v0, gm, t, T1):                                               # columns: 18 positions, 18 speeds, 6 masses (relative), tail on the Sun, tail on all
    K = 44
    def f(_, z):
        r = z[:18].reshape(6, 3); X = z[36:36 + 18*K].reshape(18, K); d, s2, s3, a = pulls(r, gm)
        blk = np.einsum("j,ij,kl->ijkl", gm, s3, np.eye(3)) - 3*np.einsum("j,ij,ijk,ijl->ijkl", gm, s3/s2, d, d); J = blk.copy()
        for i in range(6): J[i, i] = -blk[i].sum(0)
        A = J.transpose(0, 2, 1, 3).reshape(18, 18)@X; B = np.einsum("j,ij,ijk->ikj", gm, s3, d).reshape(18, 6); A[:, 36:42] += B
        tail = T1*a/(a**2).sum(1)[:, None]; A[:3, 42] += tail[0]; A[:, 43] += tail.ravel()
        return np.concatenate([z[18:36], a.ravel(), z[36 + 18*K:], A.ravel()])
    X0, V0 = np.zeros((18, K)), np.zeros((18, K)); X0[:, :18] = np.eye(18); V0[:, 18:36] = np.eye(18)*VS
    y = solve_ivp(f, (0, t[-1]), np.concatenate([r0.ravel(), v0.ravel(), X0.ravel(), V0.ravel()]), method="DOP853", rtol=1e-11, atol=1e-13, t_eval=t).y.T
    return y[:, :18].reshape(-1, 6, 3), y[:, 36:36 + 18*K].reshape(len(t), 18, K)
print(__doc__.split("\n")[0]); r0, v0 = start(); tM, tS = np.arange(5*YR, 35*YR, 10.), np.arange(4.5*YR, 17.7*YR, 30.); t = np.unique(np.concatenate([tM, tS])); iM, iS = np.searchsorted(t, tM), np.searchsorted(t, tS)
rng_ = lambda R: np.concatenate([np.linalg.norm(R[iM, 3] - R[iM, 2], axis=1), np.linalg.norm(R[iS, 5] - R[iS, 2], axis=1)])*AU
sig = np.concatenate([np.full(len(tM), 1.5), np.full(len(tS), 25.)]); nM = len(tM)
REF = (9.36e-11*SI)**2/2                                                     # the record's tail, a0^2/(2 g), canonical
BIG = 1e6; R, X = linear(r0, v0, GM, t, REF*BIG)                             # the tail column is carried a million times enlarged
def cols(b, idx): d = R[idx, b] - R[idx, 2]; u = d/np.linalg.norm(d, axis=1)[:, None]; return np.einsum("nk,nkp->np", u, X[idx, 3*b:3*b+3] - X[idx, 6:9])*AU
C = np.vstack([cols(3, iM), cols(5, iS)]); sun, every = C[:, 42]/BIG, C[:, 43]/BIG
g = np.linalg.norm(pulls(R.reshape(-1, 6, 3)[0], GM)[3], axis=1)/SI; print("  own pull of each body at the start, m/s^2: " + ", ".join(f"{n} {x:.2e}" for n, x in zip(NAME, g)))
asun = np.array([np.linalg.norm(pulls(q, GM)[3][0]) for q in R[::20]])/SI; print(f"  the Sun over 30 years: {asun.min():.2e} to {asun.max():.2e}, mean {asun.mean():.2e}")
full = rng_(orbit(r0, v0, GM, REF, t)) - rng_(orbit(r0, v0, GM, 0, t)); print(f"  check of the response: full orbits with the extra pull on the Sun, less without: largest change of the Mars distance {abs(full[:nM]).max():.0f} m, linear {abs(sun[:nM]).max():.0f} m, largest difference {abs(full - sun)[:nM].max():.2f} m")
print(f"  tail on all six bodies against the Sun alone: Mars signal differs by {100*abs(every - sun)[:nM].max()/abs(sun[:nM]).max():.2f} %")
seg = lambda idx, n, off, N: np.array([(np.arange(N) - off >= a)*(np.arange(N) - off < b) for a, b in zip(*(lambda e: (e[:-1], e[1:]))(np.linspace(0, len(idx), n + 1).astype(int)))], float).T
N = len(sig); POS = list(range(36))
SETS = {"A: masses of Sun and Jupiter, 36 starting values": (C[:, POS + [36, 40]], None), "B: as A, Jupiter's mass fixed (Juno)": (C[:, POS + [36]], None),
        "C: as A, all six masses": (C[:, POS + list(range(36, 42))], None), "D: as C, plus a free offset of the Mars distance in each of 6 spans and of Saturn's in 3": (np.hstack([C[:, POS + list(range(36, 42))], seg(iM, 6, 0, N), seg(iS, 3, nM, N)]), None)}
def fit(M, y, rc=1e-13):
    s = np.linalg.norm(M/sig[:, None], axis=0); p = np.linalg.lstsq(M/sig[:, None]/s, y/sig, rcond=rc)[0]/s; e = y - M@p; return p, e
rms = lambda x: math.sqrt(np.mean(x**2)); BASE = {}
print("\n  LEFT AFTER THE FIT, for the record's tail a0^2/(2 g), canonical (the record: 8.0 m by a linear fit, 12.7 m by its iterated fit, 9.3 m with everything free)")
for n, (M, _) in SETS.items():
    p, e = fit(M, sun); BASE[n[0]] = (rms(e[:nM]), rms(e[nM:])); print(f"    {n}: Mars {rms(e[:nM]):.2f} m (budget 1.5), Saturn {rms(e[nM:]):.1f} m (budget 25)" + (f"; wanted shift of Jupiter's mass {p[37]:.1e}" if n[0] == "A" else ""))
# full-orbit check of fit A: start values and masses moved by the fitted shifts, orbits computed again, three rounds
M = SETS["A: masses of Sun and Jupiter, 36 starting values"][0]; y = rng_(orbit(r0, v0, GM, REF, t)); q0, w0, gm = r0.copy(), v0.copy(), GM.copy(); out = []
for it in range(4):
    e = y - rng_(orbit(q0, w0, gm, 0, t)); out.append((rms(e[:nM]), rms(e[nM:]), ((e/sig)**2).sum())); p, _ = fit(M, e, 1e-11)
    q0 = q0 + p[:18].reshape(6, 3); w0 = w0 + VS*p[18:36].reshape(6, 3); gm = gm.copy(); gm[0] *= 1 + p[36]; gm[4] *= 1 + p[37]
print("  full orbits, fit A repeated: Mars " + " -> ".join(f"{a:.2f}" for a, b, c in out) + " m; Saturn " + " -> ".join(f"{b:.1f}" for a, b, c in out) + " m")
print("\n  HBI1. Extra pull on the Sun = (mean t^2)(c H)^2/g; the left-over scales with its strength")
cH = {"canonical": 299792458.0*67.4e3/3.0856775814913673e22*math.sqrt(.6847), "alt": 299792458.0*67.4e3/3.0856775814913673e22}; M2 = {"scalar": .1, "spinor": .120515, "light": .134199, "waves": .151309}
lo, hi = min(v[0] for v in BASE.values()), max(v[0] for v in BASE.values())
for ft, h in cH.items():
    for n, m in M2.items():
        k = m*(h*SI)**2/REF; print(f"    {ft:9s} {n:7s} {k:5.2f} times the record's tail: Mars {lo*k:.0f} to {hi*k:.0f} m, {lo*k/1.5:.0f} to {hi*k/1.5:.0f} times the budget; with the record's own fits (9.3 to 12.7 m) {9.32*k:.0f} to {12.74*k:.0f} m, {9.32*k/1.5:.0f} to {12.74*k/1.5:.0f} times")
print("  Reading: with each body taken by its own pull, as B1 is written, the law fails the Solar System without a screen on every field and both footings.")

# ---------------------------------------------------------------- the Galaxy's tide near Saturn, the other reading
print("\nTHE GALAXY'S TIDE NEAR SATURN (RESULT section 4, item 6 says it cannot be computed)")
G, MS, a9 = 6.67430e-11, 1.98892e30, 9.58*AU
for ft, h in cH.items():
    print(f"  {ft}: each body by its own pull: extra pull at Saturn over its distance, the bound used in ARA4 S3: scalar {.1*h*h/(G*MS/a9**2)/a9:.1e}, waves {M2['waves']*h*h/(G*MS/a9**2)/a9:.1e} s^-2, limit 5.2e-27: passes")
from scipy.special import digamma
from scipy.interpolate import CubicSpline
def J(y): return np.where(y > 25, 1/(24*y**2) - 1/(240*y**4) + 1/(504*y**6), (np.log(y) - 1/(2*y) - digamma(np.minimum(y, 1e8)))/2)
LAW = {"scalar": (lambda y: 24*y*y*J(y), 1/6), "waves": (lambda y: np.where(y > 25, 1 - M2["waves"]/y**2, y*y*(1/240 + (5 - y*y)/24 + (1 - y*y)*(4 - y*y)*J(y))*1008/191), 191/1008)}
def nus(n):
    if n == "simple": return lambda s: (1 + np.sqrt(1 + 4/s))/2
    m, A = LAW[n]; x = np.exp(np.linspace(-9, 12, 3000)); mu = m(x*A); c = CubicSpline(np.log(x*mu), -np.log(mu)); return lambda s: np.exp(c(np.log(np.clip(s, 1e-3, 1e5))))
def quad(n, a0, ge):                                 # quasi-linear field equation: Q2 = -(3/2) a0^1.5/sqrt(GM) q, q = (3/2) int dv int dxi (nu - 1)[eta (3 xi - 5 xi^3) + v^2 (1 - 3 xi^2)] (Milgrom 2009)
    f = nus(n); eta = ge/a0
    for _ in range(200): eta = eta + .5*(ge/a0/float(f(np.array(eta))) - eta)
    v = np.exp(np.linspace(math.log(1e-3), math.log(150), 4001)); X, W = np.polynomial.legendre.leggauss(300); vv, xx = v[:, None], X[None]
    n1 = f(np.sqrt(eta**2 + vv**4 + 2*eta*vv**2*xx)) - 1; I = (n1*(eta*(3*xx - 5*xx**3) + vv**2*(1 - 3*xx**2))*W[None]).sum(1)*v; q = 1.5*((I[1:] + I[:-1])/2).sum()*math.log(v[1]/v[0])
    return -1.5*a0**1.5/math.sqrt(G*MS)*q, eta
q0, e0 = quad("simple", 1.2e-10, 1.9e-10); print(f"  check of the formula, simple law, a0 = 1.2e-10, Galaxy 1.9e-10: {q0:.2e} s^-2 (the record's own integral, sho12.out: 2.97e-26 on its grid)")
def recs(ye, NT, NH):                                # the record's way (source taken by finite differences), to see where the 6 % comes from
    t = np.linspace(math.log(1e-3), math.log(300), NT); h = (np.arange(NH) + .5)*np.pi/NH; r = np.exp(t)[:, None]; gr, gt = -1/r**2 + ye*np.cos(h), -ye*np.sin(h)*np.ones_like(r); nu = nus("simple")(np.hypot(gr, gt))
    S = -(gr*np.gradient(nu, t, axis=0)/r + gt*np.gradient(nu, h, axis=1)/r); F = (S*(1.5*np.cos(h)**2 - .5)*np.sin(h)).sum(1)*np.pi/NH*2*np.pi; return 3/(4*np.pi)*((F[1:] + F[:-1])/2*np.diff(t)).sum()*1.2e-10/math.sqrt(G*MS/1.2e-10)
print(f"    same integral by finite differences: {recs(e0, 3001, 400):.2e} on the record's grid, {recs(e0, 9001, 1600):.2e} on a finer one, so the closed integral is right")
KH = {"scalar": 1/6, "waves": 191/1008}
for ft, h in cH.items():
    for n in KH:
        q2, e = quad(n, KH[n]*h, 2.32e-10); print(f"  {ft:9s} {n:7s} put into the standard quasi-linear field equation (a premise the lane does not make): {q2:.1e} s^-2 against (1.6 +- 1.8)e-27 (arXiv 2602.17884): {(q2 - 1.6e-27)/1.8e-27:.0f} sigma")
print("  So both readings fail the Solar System without a screen: body by body through the Sun, as a field through the tide.")
