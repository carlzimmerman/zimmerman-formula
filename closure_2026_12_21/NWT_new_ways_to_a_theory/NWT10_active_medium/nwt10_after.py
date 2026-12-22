#!/usr/bin/env python3
"""NWT10 after-checks (written AFTER the first run; they try to break its word). Information only."""
import json, os, sys
import mpmath as mp, numpy as np
mp.mp.dps = 50
D = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "nwt10.json"))); ok = []
def say(*a): print(*a, flush=True)
say("== 1. High-gain hand-made media, rebuilt as matrices: is the gain real? (band edge W0 = 1) ==")
def build(x, kf, P, Vs):                                   # coordinates: probe, hill pair, optional spring
    B = mp.mpf(2*x); K = B*B*kf; n = len(Vs)
    g = lambda V: (K+V)/((K+V)**2-V*B*B); A = mp.matrix(n, n); r = mp.matrix(n, 1)
    for i, V in enumerate(Vs):
        A[i, 0] = 1; A[i, 1] = g(V); r[i] = V
        if n == 3: A[i, 2] = -1/(P-V)
    z = mp.lu_solve(A, r)
    if min(z[j] for j in range(1, n)) <= 0: return None
    m = n+1; Km = mp.zeros(m, m); Bm = mp.zeros(m, m); Km[0, 0] = z[0]; c = mp.sqrt(z[1])
    Km[0, 1] = Km[1, 0] = c; Km[1, 1] = Km[2, 2] = -K; Bm[1, 2] = B; Bm[2, 1] = -B
    if n == 3: Km[3, 3] = P; Km[0, 3] = Km[3, 0] = mp.sqrt(z[2])
    return Km, Bm
def test(Km, Bm, name):
    m = Km.rows; J = mp.zeros(2*m, 2*m)
    for i in range(m):
        J[i, m+i] = 1
        for j in range(m): J[m+i, j] = -Km[i, j]; J[m+i, m+j] = Bm[i, j]
    lam, X = mp.eig(J); gr = max(abs(mp.re(v)) for v in lam); c0 = mp.inverse(Km)[0, 0]; O, s = [], []
    for i, v in enumerate(lam):
        if mp.im(v) < 0:
            q = X[:m, i]; nq = mp.norm(q); q = q/nq; o = -mp.im(v)
            a = mp.re(sum(mp.conj(q[j])*1j*Bm[j, k]*q[k] for j in range(m) for k in range(m))); O.append(o); s.append(2*o*abs(q[0])**2/(2*o-a))
    S = sum(s); W = min(O); b = max(abs(Bm[1, 2]), 0); N = -sum(t for t, o in zip(s, O) if t < 0 and o > W*(1-mp.mpf(10)**-12))
    keep = min(mp.re(mp.lu_solve(Km-(W*i/60)**2*mp.eye(m)+1j*(W*i/60)*Bm, mp.matrix([1]+[0]*(m-1)))[0])/c0 for i in range(60))
    R = mp.mpf('.9')*c0*W**2/2; t2 = max([2*o/b for t, o in zip(s, O) if t < 0]+[0])
    good = gr < mp.mpf(10)**-20 and abs(S-1) < mp.mpf(10)**-15 and keep > .9 and R <= 1+N and t2 <= 1; ok.append(bool(good))
    say(f"  {name}: growth {mp.nstr(gr, 2)}, f-sum {mp.nstr(S, 8)}, kept >= {mp.nstr(keep, 4)}, gain {mp.nstr(R, 4)}, N/S {mp.nstr(N, 4)}, 2 O_neg/b {mp.nstr(t2, 3)}, all good {good}")
    # tuning: how much may the probe's static spring change (upward gravity pull) before the medium is unstable
    say(f"      static stiffness left: {mp.nstr(1/c0, 3)} W0^2; a loss of that much makes it collapse")
rng = np.random.default_rng(3)
for x, n in ((100, 3), (20, 4), (40, 4)):
    top = None
    for _ in range(3000):
        kf = mp.mpf(rng.uniform(.02, .2499)); P = mp.mpf(10**rng.uniform(.2, 2)*x**rng.uniform(0, 1.5)); Vs = [mp.mpf(1), mp.mpf('1.01'), mp.mpf('1.03')][:n-1]
        q = build(x, kf, P, Vs)
        if q is None: continue
        c0 = mp.inverse(q[0])[0, 0]
        if c0 <= 0 or (top and c0 <= top[0]): continue
        m = q[0].rows; J = np.block([[np.zeros((m, m)), np.eye(m)], [-np.array(q[0].tolist(), float), np.array(q[1].tolist(), float)]])
        J = mp.matrix(J.tolist()); 
        for i in range(m):
            for j in range(m): J[m+i, j] = -q[0][i, j]; J[m+i, m+j] = q[1][i, j]
        ev = mp.eig(J, left=False, right=False)
        if max(abs(mp.re(v)) for v in ev) < mp.mpf(10)**-20 and min(abs(mp.im(v)) for v in ev) > 1-mp.mpf(10)**-12: top = (c0, q)
    if top: test(*top[1], f"rate/W0 {x}, {n} coordinates")
    else: ok.append(False); say(f"  rate/W0 {x}, {n}: none")
say("== 2. Every cell of the grid, not only 30 kpc ==")
bad = [(t["foot"], t["logM"], t["r"], t["w"], k) for t in D["cells"] for k, f in t["fails"].items() if not f]
m = {}
for t in D["cells"]:
    for k, v in t["rates"].items(): m[k] = max(m.get(k, 0), v/t["need_rate"])
say("  drivers that reach the rate anywhere:", bad or "none", "; best rate/needed:", {k: float(f"{v:.2g}") for k, v in m.items()}); ok.append(not bad)
rot = [(t["foot"], t["logM"], t["r"], t["w"]) for t in D["cells"] if 1.5*t["vc"] >= t["w"]]
say(f"  a medium in full circular rotation about the galaxy would reach the rate in {len(rot)} of {len(D['cells'])} cells; it is bound to the galaxy, so it is not the medium asked about")
say("== 3. Rescue: a medium stirred only late (the z = 3 line does not see it) ==")
u0 = np.sqrt(4*np.pi*6.6743e-11*5.41*.0224*1.87834e-26)
for k in (1., .5, .3): say(f"  z = 0 Jeans line at k = {k}/Mpc: u <= {u0*3.0856776e22/k/1e3:.0f} km/s; kindest need 67 (w 100), 133 (w 200), 400 (w 600)")
u = 100e3; H0 = 67.4e3/3.0856776e22
say(f"  so late stirring at 100 km/s is only barred by data on scales above k ~ {u0*3.0856776e22/u:.2f}/Mpc; it then has to beat needs of 7e3 to 5e6 with rate/W0 about 1")
say("  gain at rate/W0 = 2 (search): ", D["gain"]["2.0"], "-> stirring at a few times w does not supply the gain either")
say("== 4. Density change that undoes a fixed tuning: rho_mean/(nu-1) ==")
for t in D["cells"]:
    if t["r"] == 30 and t["w"] == 100: say(f"  {t['foot'][:5]} logM {t['logM']}: overdensity {1/(t['nu']-1):.2f} of the mean flips the static stiffness; the law's halo there is {t['rho']/2.2795e-27:.1e} x the mean")
sys.exit(0 if all(ok) else 1)
