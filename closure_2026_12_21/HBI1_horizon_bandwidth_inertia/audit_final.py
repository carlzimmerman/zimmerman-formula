"""Audit of HBI1, second pass: the numbers of hbi1_after.py and three sentences of the final RESULT.md. Own code; nothing imported from the lane.
The lane's numbers are read from hbi1_after.out only to be compared. kappa = 1/2 stays FITTED; footings never pooled; information only.
Run: python3 audit_final.py > audit_final.out     (about 1 s)"""
import os, re, sys, math
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[k] = "1"
import warnings; warnings.filterwarnings("ignore", message=".*encountered in matmul")            # false alarms of the machine's matrix library; results are tested with isfinite below
import numpy as np, mpmath as mp
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
bad = 0
def ck(name, ok, note=""):
    global bad
    bad += not ok; print(("  ok    " if ok else "  BAD   ") + name + (f"  [{note}]" if note else ""))
LANE = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "hbi1_after.out")).read(); F4 = ("scalar", "spinor", "light", "waves")
H0 = 67.4e3/3.0856775814913673e22; OL = .6847; OM = 1 - OL; HL = H0*math.sqrt(OL); GYR = 3.15576e16; c = 299792458.; G, MS = 6.67430e-11, 1.98892e30; CH = {"canonical": c*HL, "alt": c*H0}
print(__doc__.split("\n")[0])

# ---------------------------------------------------------------- spectra on Gauss points (times in 1/H, frequencies in H)
gx, gw = np.polynomial.legendre.leggauss(40); ed = np.concatenate([[0], 10.**np.arange(-7, -1), np.arange(.05, 14.01, .05)]); ed = np.unique(ed)
t = np.concatenate([(b - a)/2*gx + (a + b)/2 for a, b in zip(ed[:-1], ed[1:])]); W = np.concatenate([(b - a)/2*gw for a, b in zip(ed[:-1], ed[1:])])
bose = t/np.expm1(2*np.pi*t); S = {"scalar": bose, "spinor": (t*t + .25)/(np.exp(2*np.pi*t) + 1), "light": bose*(t*t + 1), "waves": bose*(t*t + 1)*(t*t + 4)}
Z0 = {"scalar": 1/(2*np.pi), "spinor": 1/8, "light": 1/(2*np.pi), "waves": 4/(2*np.pi)}; AR = {n: (S[n]*W).sum() for n in F4}; A = {n: AR[n]/(np.pi/2*Z0[n]) for n in F4}; M2 = {n: (t*t*S[n]*W).sum()/AR[n] for n in F4}
def mu(n, y): return (S[n]*W*y*y/(t*t + y*y)).sum()/AR[n]
def mucut(n, y, X):                                    # weight y e^{-yx}/(1 - e^{-yX}) on 0 < x < X: |transform|^2 written with real functions only
    e = math.exp(-y*X); return (S[n]*W*y*y*((1 - e)**2 + 4*e*np.sin(t*X/2)**2)/((t*t + y*y)*(1 - e)**2)).sum()/AR[n]

print("\nA. THE AGE")
AGE = 2/(3*H0*math.sqrt(OL))*math.asinh(math.sqrt(OL/OM)); X, Xa = AGE*HL, AGE*H0
print(f"   age {AGE/GYR:.2f} Gyr. 1/H = {1/HL/GYR:.2f} Gyr with the dark energy alone (canonical), {1/H0/GYR:.2f} Gyr with today's rate (alt). Age x H = {X:.4f} and {Xa:.4f}: both below 1, so too_young applies on either footing.")
print(f"   it would stop applying for a dark-energy share above {brentq(lambda o: 2/3*math.asinh(math.sqrt(o/(1-o))) - 1, .5, .95):.3f} (canonical) or {brentq(lambda o: 2/(3*math.sqrt(o))*math.asinh(math.sqrt(o/(1-o))) - 1, .5, .95):.3f} (alt); measured {OL}")
def corr(n):                                           # correlation of the noise, by cosine transform
    x = np.linspace(0, 1.0, 81); return CubicSpline(x, [(S[n]*W*np.cos(t*v)).sum()/AR[n] for v in x])
RHO = {n: corr(n) for n in F4}; ux, uw = np.polynomial.legendre.leggauss(24)
def double(n, y, X):                                   # the same share as a double average of the correlation: second way
    u = (ux + 1)*X/2; w = uw*np.exp(-y*u); w = w/w.sum(); return float(w@RHO[n](abs(u[:, None] - u[None]))@w)
worst = 0
for n in F4:
    m = re.search(rf"^  {n}\s+memory cut at the age ([\d. ]+?)\s+endless memory ([\d. ]+?)\s+Lean floor ([\d.]+)", LANE, re.M); lc, lf, fl = [float(v) for v in m[1].split()], [float(v) for v in m[2].split()], float(m[3])
    a1 = [mucut(n, A[n]*p, X) for p in (.001, .1, 1, 10)]; a2 = [double(n, A[n]*p, X) for p in (.001, .1, 1, 10)]; e1 = [mu(n, A[n]*p) for p in (.001, .1, 1, 10)]; f = 1 - M2[n]*X*X/4
    worst = max(worst, max(abs(np.array(a1) - lc)), max(abs(np.array(a2) - lc)), max(abs(np.array(e1) - lf)), abs(f - fl)); alt = [mucut(n, A[n]*p, Xa) for p in (.001, 10)]
    print(f"   {n:7s} cut at the age " + " ".join(f"{v:.4f}" for v in a1) + "; by the correlation " + " ".join(f"{v:.4f}" for v in a2) + f"; floor {f:.4f}; least share for ANY average {.5 + .5*RHO[n](X):.4f}; alt {alt[0]:.4f} to {alt[1]:.4f}, floor {1 - M2[n]*Xa*Xa/4:.4f}")
ck("all 16 cut values, 16 endless values and 4 floors of hbi1_after.out, two ways", worst < 1.01e-4, f"largest difference {worst:.1e}")
ck("least share of any average is near Lean's floor, so 1/4 cannot be improved much", all(0 <= .5 + .5*RHO[n](X) - (1 - M2[n]*X*X/4) < 1e-3 for n in F4), "two equal weights, now and at the start")
ck("why two end points are the least: the correlation is concave up to 0.95/H, and no average has a mean spacing above half its length", all((S[n]*W*t*t*np.cos(t*v)).sum() > 0 for n in F4 for v in np.linspace(0, Xa, 200)))
print("   correlation of the noise with itself 13.8 Gyr ago: " + ", ".join(f"{n} {RHO[n](X):.3f}" for n in F4))
hf = {n: brentq(lambda x: (S[n]*W*np.cos(t*x)).sum()/AR[n] - .5, 1, 9) for n in F4}; print("   it falls to half only after " + ", ".join(f"{n} {v:.2f}/H = {v/HL/GYR:.0f} Gyr" for n, v in hf.items()) + ": slower than the universe is old")
for p, tol in ((.1, 1.1), (1., 1.1)):
    T = {n: brentq(lambda L: mucut(n, A[n]*p, math.exp(L)) - tol*mu(n, A[n]*p), 0, 8) for n in F4}; T = {n: math.exp(v) for n, v in T.items()}
    print(f"   time before mu at g = {p:g} a0 is within 10 per cent of the endless law: " + ", ".join(f"{n} {T[n]:.0f}/H = {T[n]/X:.0f} ages" for n in F4))
    if p == .1:
        l = [float(v) for v in re.findall(r"=\s+(\d+) times the age", LANE)]; ck("the lane's 231, 217, 210, 203 ages", max(abs(T[n]/X - v) for n, v in zip(F4, l)) < 1)
sil = [(1 - math.exp(-A[n]*X))**2*mucut(n, A[n], X) for n in F4]; print("   missing past counted as silence, mu at a0: " + ", ".join(f"{v:.4f}" for v in sil)); ck("below 0.02", max(sil) < .02)
print("   IS 'WHATEVER THE MEMORY'S FORM' RIGHT? Only for averages. Weights that add up to one but may be negative, on the same 13.8 Gyr (scalar):")
mp.mp.dps = 60; rho = lambda x: mp.mpf(1) if abs(x) < mp.mpf(10)**-15 else 12*(1/x**2 - 1/(4*mp.sinh(x/2)**2)); low = {}
for k in (2, 3, 5, 9):
    u = [mp.mpf(X)*(1 - mp.cos(mp.pi*j/(k - 1)))/2 for j in range(k)]; w = mp.lu_solve(mp.matrix([[rho(a - b) for b in u] for a in u]), mp.ones(k, 1)); s = mp.fsum(w); low[k] = float(1/s)
    print(f"     best {k} samples: share {low[k]:.3f}, largest weight {mp.nstr(max(abs(v) for v in w)/s, 2)}")
ck("with negative weights the floor of Lean's theorem is broken, so 'never negative' must be said", low[3] < 1 - M2["scalar"]*X*X/4)
z0 = brentq(lambda z: OL - 2*OM*(1 + z)**3, 0, 1)
print(f"   the real past had other noise: flat-subtracted scalar noise goes as 2 a''/a - H^2 = H0^2 [OL - 2 OM (1 + z)^3]: today {OL - 2*OM:.3f} H0^2 against {OL:.3f} H0^2 for the dark energy alone, zero at z = {z0:.3f}, negative before (NXI1's number)")
def var(tt, eps=2e-3):                                 # check of that formula: -(1/4 pi^2)[1/(a a' (eta - eta')^2) - 1/s^2] x 48 pi^2, from a(t) of the real expansion (time in 1/H0)
    a = lambda v: (OM/OL)**(1/3)*math.sinh(1.5*math.sqrt(OL)*v)**(2/3); u = (ux + 1)/2*eps + tt - eps/2; de = (uw/2*eps/np.array([a(v) for v in u])).sum(); return -12*(1/(a(tt - eps/2)*a(tt + eps/2)*de**2) - 1/eps**2)
tz = lambda z: 2/(3*math.sqrt(OL))*math.asinh(math.sqrt(OL/OM)*(1 + z)**-1.5)
ck("that formula, from the correlation itself at z = 0, 0.5, 2", max(abs(var(tz(z)) - (OL - 2*OM*(1 + z)**3))/abs(OL - 2*OM*(1 + z)**3) for z in (0, .5, 2)) < .01, ", ".join(f"{var(tz(z)):.3f}" for z in (0, .5, 2)))

print("\nB. THE GALAXY'S TIDE AT SATURN, standard quasi-linear equation, own integral, spline of own curve")
vg = np.exp(np.linspace(math.log(1e-4), math.log(400), 6001)); vx, vw = np.polynomial.legendre.leggauss(200)
def Q(nu, a0, ge=2.32e-10):
    eta = ge/a0; e = brentq(lambda s: s*float(nu(np.array(s))) - eta, 1e-4, 1e3); v = vg[:, None]; s = np.sqrt(e*e + v**4 + 2*e*v*v*vx)
    I = ((nu(s) - 1)*(e*(3*vx - 5*vx**3) + v*v*(1 - 3*vx**2))*vw).sum(1)*vg; q = 1.5*((I[1:] + I[:-1])/2).sum()*math.log(vg[1]/vg[0]); return -1.5*a0**1.5/math.sqrt(G*MS)*q, q
us = lambda s: -1/np.expm1(-np.sqrt(s)); ck("usual relation, a0 = 1.02e-10: the published 3.387e-26 as quoted in the record", abs(Q(us, 1.02e-10)[0]/3.387e-26 - 1) < 2e-3, f"{Q(us, 1.02e-10)[0]:.4e}")
ck("the record's -0.27484 and -0.22697", abs(Q(us, 2.32e-10/2.4785)[1] + .27484) < 1e-4 and abs(Q(us, 2.32e-10/2.0509)[1] + .22697) < 1e-4)
gr = np.exp(np.linspace(-13, 13, 1200)); NU = {}
for n in F4: m = np.array([mu(n, A[n]*x) for x in gr]); NU[n] = CubicSpline(np.log(gr*m), -np.log(m))
nu = lambda n: lambda s: np.exp(NU[n](np.log(np.clip(s, 1e-5, 3e5)))); L = [float(v) for v in re.findall(r"Q2 ([\d.e+-]+) ", LANE)]; mine = [Q(nu(n), A[n]*CH[f])[0] for f in CH for n in F4]
print("   mine: canonical " + ", ".join(f"{v:.2e}" for v in mine[:4]) + "; alt " + ", ".join(f"{v:.2e}" for v in mine[4:])); print(f"   canonical above (1.6 +- 1.8)e-27 by {(mine[0]/1e-27 - 1.6)/1.8:.1f} to {(mine[3]/1e-27 - 1.6)/1.8:.1f} sigma, above (3 +- 3)e-27 by {(mine[0]/1e-27 - 3)/3:.1f} to {(mine[3]/1e-27 - 3)/3:.1f}")
ck("the lane's eight values", max(abs(a/b - 1) for a, b in zip(mine, L)) < .005, f"largest difference {100*max(abs(a/b - 1) for a, b in zip(mine, L)):.2f} %")

print("\nC. THE SUN'S OWN MOTION, the lane's set-up (flat orbits, five bodies, 23 free numbers) with own equations: the response is carried along the orbit, not differenced")
AU, DAY = 1.495978707e11, 86400.; SI = DAY**2/AU; GM = np.array([1.32712440018e20, 4.0350323563e14, 4.2828375816e13, 1.267127641e17, 3.79405848418e16])*DAY**2/AU**3
EL = [(1.00000261, .01671123, 100.46457166, 102.93768193), (1.52371034, .0933941, -4.55343205, -23.94362959), (5.202887, .04838624, 34.39644051, 14.72847983), (9.53667594, .05386179, 49.95424423, 92.59887831)]
r, v = np.zeros((5, 2)), np.zeros((5, 2))
for k, (a, e, Lm, w) in enumerate(EL, 1):
    M = math.radians(Lm - w) % (2*math.pi); w = math.radians(w); E = brentq(lambda E: E - e*math.sin(E) - M, -1, 8); f = 2*math.atan2(math.sqrt(1 + e)*math.sin(E/2), math.sqrt(1 - e)*math.cos(E/2)); R = a*(1 - e*math.cos(E)); q = math.sqrt((GM[0] + GM[k])/(a*(1 - e*e)))
    r[k] = R*math.cos(f + w), R*math.sin(f + w); v[k] = -q*(math.sin(f + w) + e*math.sin(w)), q*(math.cos(f + w) + e*math.cos(w))
r -= GM@r/GM.sum(); v -= GM@v/GM.sum(); K = 24; ts = np.arange(0, 30*365.25, 20.); T1 = 1e6*(1e-10*SI)**2                # tail carried a million times enlarged, unit (1e-10 m/s^2)^2/g
def rhs(_, z):
    p = z[:10].reshape(5, 2); Y = z[20:20 + 10*K].reshape(10, K); d = p[None] - p[:, None]; s2 = (d**2).sum(-1) + np.eye(5); s3 = s2**-1.5*(1 - np.eye(5)); a = np.einsum("j,ij,ijk->ik", GM, s3, d)
    B = np.einsum("j,ij,kl->ikjl", GM, s3, np.eye(2)) - 3*np.einsum("j,ij,ijk,ijl->ikjl", GM, s3/s2, d, d)
    for i in range(5): B[i, :, i, :] -= B[i].sum(1)
    D = B.reshape(10, 10)@Y; m = np.einsum("j,ij,ijk->ikj", GM, s3, d).reshape(10, 5); D[:, 20:23] += m[:, [0, 3, 4]]; D[:2, 23] += T1*a[0]/(a[0]@a[0]); return np.concatenate([z[10:20], a.ravel(), z[20 + 10*K:], D.ravel()])
P0, V0 = np.zeros((10, K)), np.zeros((10, K)); P0[:, :10] = np.eye(10); V0[:, 10:20] = np.eye(10)*.01
y = solve_ivp(rhs, (0, ts[-1]), np.concatenate([r.ravel(), v.ravel(), P0.ravel(), V0.ravel()]), method="DOP853", rtol=1e-11, atol=1e-13, t_eval=ts).y.T; p, Y = y[:, :10].reshape(-1, 5, 2), y[:, 20:20 + 10*K].reshape(-1, 10, K)
def row(b): d = p[:, b] - p[:, 1]; u = d/np.linalg.norm(d, axis=1)[:, None]; return np.einsum("nk,nkp->np", u, Y[:, 2*b:2*b + 2] - Y[:, 2:4])*AU
rM, rS = row(2), row(4); rms = lambda x: math.sqrt(np.mean(x**2))
def left(late=None):
    keep = np.ones(len(ts), bool) if late is None else (ts > late[0]*365.25)*(ts < late[1]*365.25); Mx = np.vstack([rM/1.5, rS[keep]/25]); s = np.linalg.norm(Mx[:, :23], axis=0); sol = np.linalg.lstsq(Mx[:, :23]/s, Mx[:, 23], rcond=1e-10); e = rM[:, 23] - rM[:, :23]@(sol[0]/s); assert np.isfinite(e).all(); return rms(e)/1e6, sol[2], sol[3]
(u1, rk, sv), (u2, _, _) = left(), left((4.5, 17.7)); st = lambda n, f: M2[n]*CH[f]**2/1e-20
print(f"   the record's tail a0^2/(2 g): {u1*.5*.936**2:.2f} m left (lane 9.8); with Saturn ranged for 13 years only {u2*.5*.936**2:.2f} m; before any fit {rms(rM[:, 23])/1e6*.5*.936**2:.0f} m")
L = [(float(a), float(b)) for a, b in re.findall(r"distance off by (\d+) m, after refitting ([\d.]+) m", LANE)]; me = [(rms(rM[:, 23])/1e6*st(n, f), u1*st(n, f)) for f in CH for n in F4]
print(f"   {rk} of the 23 directions matter (singular value {rk}: {sv[rk - 1]/sv[0]:.0e} of the largest, {rk + 1}: {sv[rk]/sv[0]:.0e}); the other five shift, boost or turn the whole system. The lane's fit keeps those five, where its differenced")
print("   columns hold only rounding noise, and lets them absorb 2 per cent. Cutting them in a scratch copy of its code gives 10.0 m, as here. So its printed numbers are slightly kind; nothing changes.")
print("   left in the Earth-Mars distance, m: canonical " + ", ".join(f"{b:.1f}" for _, b in me[:4]) + "; alt " + ", ".join(f"{b:.1f}" for _, b in me[4:]) + f"   (canonical {me[0][1]/1.5:.0f} to {me[3][1]/1.5:.0f} times 1.5 m)")
ck("the lane's sixteen values, before and after refitting", max(max(abs(a/x - 1), abs(b/y_ - 1)) for (a, b), (x, y_) in zip(me, L)) < .03, f"largest difference {100*max(max(abs(a/x - 1), abs(b/y_ - 1)) for (a, b), (x, y_) in zip(me, L)):.1f} %")

print("\nD. THE NOISE ON THE BODY'S OWN ACCELERATED PATH (B2 moves the body, B3 keeps the clock at rest): mu(y) becomes mu(y/sqrt(1 + y^2)). Direct integration at y = 1000 and 1e-6")
own = lambda n, y: (lambda al: ((W*al)*S[n]*y*y/((al*t)**2 + y*y)).sum()/(AR[n]*al))(math.sqrt(1 + y*y)); FR = math.sqrt(8*math.pi/3); hi = {n: own(n, 1e3) for n in F4}; kp = {n: hi[n]*1e-6/own(n, 1e-6)*FR for n in F4}
print("   strong pull: mu levels off at " + ", ".join(f"{n} {hi[n]:.3f}" for n in F4) + "; kappa with G measured there: " + ", ".join(f"{kp[n]:.3f}" for n in F4))
ck("0.447 to 0.494 (the first part of the audit rounded 0.4945 up to 0.495)", abs(kp["scalar"] - .447) < 1e-3 and abs(kp["waves"] - .4945) < 1e-3)
print(f"\n{bad} disagreements"); sys.exit(1 if bad else 0)
