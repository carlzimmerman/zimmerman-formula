"""DSW1 D2'(iii) counter fidelity (FROZEN_CRITERIA.md, sha256 in FROZEN_SHA256.txt): one element's label-carried order
parameter sigma on a tilted washboard V = B (1 - cos 2 pi sigma)/2 - tau sigma (wells at the integers, unit inertia),
kicked by impulses p at t = T, 2T, 3T (the crossing pulses). COUNTS if sigma sits in well j after kick j and stays there
until the next kick, for j = 1, 2, 3. Grid 20 x 20: p in [0.2, 4] x p_b(tau) (p_b = sqrt(2 x forward barrier)),
tau / tau_crit in [0, 0.9] (tau_crit = pi B: the tilt at which the barriers vanish). Conservative arm gamma = 0;
MUTATE (M3) gamma = 0.5 omega_0. Fidelity = fraction of the grid that COUNTS; COUNTS if >= 0.5.
Usage: nice -n 19 python3 -I -B dsw1_counter.py OUT.json [MUTATE]
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import sys, os, json, math, time
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

T0 = time.time(); LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
OUTF = sys.argv[1]; MUT = len(sys.argv) > 2 and sys.argv[2] == "MUTATE"
B = 1.0; omega0 = math.pi * math.sqrt(2 * B); gamma = 0.5 * omega0 if MUT else 0.0
Tper = 20 * 2 * math.pi / omega0; tau_crit = math.pi * B
def dV(s, tau): return B * math.pi * math.sin(2 * math.pi * s) - tau
def Vf(s, tau): return B * (1 - math.cos(2 * math.pi * s)) / 2 - tau * s
def well_and_barrier(tau):
    smin = math.asin(tau / (math.pi * B)) / (2 * math.pi)                       # V' = 0, V'' > 0
    smax = 0.5 - smin                                                             # the forward barrier top
    return smin, smax, Vf(smax, tau) - Vf(smin, tau)
def rhs(t, y, tau): return [y[1], -dV(y[0], tau) - gamma * y[1]]
res = {"lane": "DSW1", "criteria_sha256": open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "FROZEN_SHA256.txt")).read().split()[0],
       "mutate_M3": MUT, "gamma_over_omega0": gamma / omega0, "grid": []}
taus = np.linspace(0, 0.9, 20) * tau_crit; pf = np.linspace(0.2, 4.0, 20)
ncount = 0; ntot = 0
for tau in taus:
    smin, smax, Vb = well_and_barrier(tau); pb = math.sqrt(2 * Vb)
    for f in pf:
        p = f * pb; y = [smin, 0.0]; ok = True; path = []
        for j in (1, 2, 3):
            y = [y[0], y[1] + p]                                                 # kick j at t = j T
            sol = solve_ivp(rhs, (0, Tper), y, args=(tau,), rtol=1e-9, atol=1e-11, max_step=0.05, dense_output=False)
            ss = sol.y[0]; tt = sol.t
            late = ss[tt >= Tper / 2]
            target = j + smin
            inwell = bool(np.all(np.abs(late - target) < 0.5))
            path.append(dict(j=j, final=float(ss[-1]), late_min=float(late.min()), late_max=float(late.max()), in_well=inwell))
            ok = ok and inwell
            y = [sol.y[0][-1], sol.y[1][-1]]
            if not np.isfinite(y[0]) or abs(y[0]) > 1e4:
                ok = False; break
        ncount += ok; ntot += 1
        res["grid"].append(dict(tau_over_crit=float(tau / tau_crit), p_over_pb=float(f), counts=bool(ok), path=path))
fid = ncount / ntot
word = "COUNTS" if fid >= 0.5 else "DOES NOT COUNT"
res.update(fidelity=fid, n_counts=ncount, n=ntot, word=word)
# a short reading: what happens at gamma = 0
ex = [g for g in res["grid"] if abs(g["tau_over_crit"]) < 1e-12]
P(f"counter, gamma = {gamma:.3f} ({gamma / omega0:.2f} omega_0), T = {Tper:.2f}: fidelity {ncount}/{ntot} = {fid:.3f} -> {word}")
for g in ex[::4]:
    P(f"   tau 0, p/p_b {g['p_over_pb']:.2f}: after kicks " + ", ".join(f"j{q['j']}: sigma_end {q['final']:+.2f} (late {q['late_min']:+.2f}..{q['late_max']:+.2f})" for q in g["path"]))
res["log"] = LOG; res["seconds"] = round(time.time() - T0, 1)
json.dump(res, open(OUTF, "w"), indent=1)
P(f"done in {res['seconds']} s. Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
