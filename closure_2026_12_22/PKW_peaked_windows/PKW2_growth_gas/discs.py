#!/usr/bin/env python3
"""PKW2 part 4a: pull at 10 kpc of a galaxy's ordinary matter (a point) in an even medium, over the full law; J1, J2 beside it inside a cold halo. discs.py [MUTATE] -> discs[_MUTATE].out"""
from law import *
OUT, BAD = [], []
def P(s=""): print(s, flush=True); OUT.append(str(s))
ls = np.linspace(math.log(1e-3), math.log(3e2), 260); q = np.linspace(0, 6, 241)[1:]; dq = q[1] - q[0]; T = {m: Tab(m) for m in (3, 4)}
class Seg:
    """y(u) = u(2e+e'), both branches, for 'the stronger pull wins'"""
    def __init__(s, m):
        s.L = np.linspace(math.log(1e-9), math.log(1e8), 40000); e, e1 = T[m].e(np.exp(s.L)); s.F = np.exp(2 * s.L) * e; s.y = np.exp(s.L) * (2 * e + e1); s.y[s.L > math.log(1e3)] = np.interp(math.log(1e3), s.L, s.y); s.i = int(np.argmax(s.y))
    def on(s, u, k):
        """bounds of the part of (0,u) where y > k"""
        i = s.i; lo = np.where(k > 0, np.exp(np.interp(k, s.y[:i + 1], s.L[:i + 1], left=-60)), 0); hi = np.where(k <= s.y[-1], np.inf, np.exp(np.interp(-k, -s.y[i:], s.L[i:]))); dead = k >= s.y[i]; lo = np.where(dead, np.inf, lo); return lo, np.minimum(u, hi), (u > lo) & ~dead
    def f(s, u): L = np.log(np.maximum(u, 1e-30)); return np.where(L < s.L[0], s.F[0] * np.exp(1.5 * (L - s.L[0])), np.interp(L, s.L, s.F))
SEG = {m: Seg(m) for m in (3, 4)}
def pull(M, d, bg, a0, m, J=None, cold=None):
    """extra pull (m/s^2) at d (m) on ordinary matter; M kg, bg even density kg/m^3; cold: (radii, shell masses) and even cold density"""
    sg = d * np.exp(ls); s = sg ** 2; r0 = M * (2 * math.pi * s)[:, None] ** -1.5 * np.exp(-q * q / 2); b = r0 + bg; p = r0 * (1 - q * q / 3); c = np.maximum(p, 0) / b; be = G * sg[:, None] / a0; u = be * b; e, e1 = T[m].e(u); w, w1 = c ** m, m * c ** (m - 1)
    if J is None: Wb = b * ((2 - m) * e + e1) * w; Wp = b * e * w1
    else:
        ks = np.empty_like(b); kp = np.empty_like(b)
        for i in range(len(sg)): x_, y_ = PK.shells(q * sg[i], cold[0], cold[1], s[i]); ks[i], kp[i] = x_ + cold[2], -s[i] / 3 * y_
        K = np.maximum(ks if J == "J1" else kp, 0); wn = np.where(w > 0, w, 1); lo, hi, on = SEG[m].on(u, 2 * K * be / wn); on &= w > 0; lo = np.where(on, lo, 0); hi = np.where(on, hi, 0)
        I = (SEG[m].f(hi) - np.where(lo > 0, SEG[m].f(lo), 0)) / be ** 2; Vb = np.where(on & (hi >= u * (1 - 1e-12)), b * (2 * e + e1) * w - 2 * K, 0); Vc = w1 * I * on; Wb = Vb - c / b * Vc; Wp = Vc / b
    P_ = (d / sg)[:, None]; aa = q * P_; g1, g2 = np.exp(-(q - P_) ** 2 / 2), np.exp(-(q + P_) ** 2 / 2); d0 = ((q - P_) * g1 + (q + P_) * g2) / (2 * aa) - (g1 - g2) / (2 * aa) / P_; n2 = ((q - P_) ** 2 - 1) * g1 - ((q + P_) ** 2 - 1) * g2; d2 = ((q - P_) * ((q - P_) ** 2 - 3) * g1 + (q + P_) * ((q + P_) ** 2 - 3) * g2) / (2 * aa) - n2 / (2 * aa) / P_
    vol = (2 * math.pi) ** -1.5 * 4 * math.pi * q * q * dq; return float(-(2 * math.pi * G * (vol * (d0 * Wb - d2 * Wp / 3)).sum(1) * sg).sum() * 2 * (ls[1] - ls[0]))
kpc = MPC / 1e3; P(f"PKW2 discs{' MUTATE (e times 2/3)' if MUT else ''}: extra pull at 10 kpc over the full law's extra (line 0.90). Even medium = n times the mean ordinary density at that z")
wst = 0
for f, a0 in FOOT.items():
    for m in (3, 4):
        for M in (1e8, 1e10, 1e12): gN = G * M * MS / (10 * kpc) ** 2; wst = max(wst, abs(pull(M * MS, 10 * kpc, 0, a0, m) / ((nu(gN / a0) - 1) * gN) - 1))
ok = wst < .01; P(f"{'PASS' if ok else 'FAIL'} point_mass: in empty space the law comes back, worst {wst:.1e}"); BAD += [] if ok else ["point_mass"]
def nfw(M, z, c=4.):
    rho = 3 * H0 ** 2 * E2(1 / (1 + z)) / (8 * math.pi * G); R = (3 * M * MS / (4 * math.pi * 200 * rho)) ** (1 / 3); x = np.geomspace(1e-3, 1, 160); mu = lambda t: np.log(1 + t) - t / (1 + t); mm = M * MS * mu(c * x) / mu(c); return np.sqrt(x[1:] * x[:-1]) * R, np.diff(mm), R
WORD = {}
for f, a0 in FOOT.items():
    for m in (3, 4):
        L = []
        for z in (1, 2.5):
            for M in (1e10, 1e11):
                gN = G * M * MS / (10 * kpc) ** 2; full = (nu(gN / a0) - 1) * gN; v = [pull(M * MS, 10 * kpc, n * RHOB * (1 + z) ** 3, a0, m) / full for n in (1, 10, 100, 1000)]; L.append(v[0]); P(f"[{f:9s}] m = {m} z {z:<3} {M:.0e}: {v[0]:.3f}   medium 10 / 100 / 1000 times the mean: " + " / ".join(f"{x:.3f}" for x in v[1:]))
        WORD[f, m] = min(L); P(f"[{f:9s}] m = {m}: discs {'hold' if min(L) >= .9 else 'FAIL'} (least {min(L):.3f})")
P("\nInformation for PKW5: whole pull at 10 kpc over the law's whole pull of the ordinary matter alone; cold halo NFW, 200 times critical, c = 4, 5e11 Msun round 1e10 and 3e12 round 1e11 (PROVISIONAL), mean matter outside")
for f, a0 in FOOT.items():
    for z in (1, 2.5):
        for M, Mh in ((1e10, 5e11), (1e11, 3e12)):
            r, dm, R = nfw(Mh * (1 - fb), z); d = 10 * kpc; gN = G * M * MS / d ** 2; law = nu(gN / a0) * gN; gc = G * np.interp(d, r, np.cumsum(dm)) / d ** 2; bg = RHOB * (1 + z) ** 3; v = [gN + gc] + [gN + gc + pull(M * MS, d, bg, a0, 3, J, (r, dm, bg * (1 - fb) / fb)) for J in ("J1", "J2")] + [gN + gc + pull(M * MS, d, bg, a0, 3)]
            P(f"[{f:9s}] z {z:<3} {M:.0e}: Newton with halo {v[0]/law:.3f}, J1 {v[1]/law:.3f}, J2 {v[2]/law:.3f}, plain sum {v[3]/law:.3f}")
P(f"controls failed: {BAD}"); open(os.path.join(HERE, f"discs{'_MUTATE' if MUT else ''}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
