"""BLW3 parts (a) and (c): what a neighbour does inside a system, forces on finite bodies, composites, a star in its galaxy, and the Sun. python3 -B blw3_a.py -> blw3_a.out (BLW3_MUTATE=1: blw3_a_MUTATE.out, must exit 1)"""
from blw3_lib import *
HERE = os.path.dirname(os.path.abspath(__file__)); O = open(HERE + f"/blw3_a{'_MUTATE' if MUT else ''}.out", "w"); BAD = 0
def P(*a): print(*a, flush=True); print(*a, file=O, flush=True)
def ck(ok, m):
    global BAD; P(("PASS " if ok else "FAIL ") + m); BAD += not ok
n, dw = sphere(); z = np.array([0, 0, 1.]); o3 = np.zeros(3)
def inner(d, m, X, M, a0, L=0.0):
    """own pull alone; change of the mean inward pull at distance d from m at the origin through masses X, M beyond their own field; the same in the algebraic outside-field law; mean inward pull of their own field"""
    t, wt = np.polynomial.legendre.leggauss(6); dirs = [(np.array([math.sqrt(1 - c * c) * math.cos(f), math.sqrt(1 - c * c) * math.sin(f), c]), w / 12) for c, w in zip(t, wt) for f in np.arange(6) * np.pi / 3 + .3]; al = lo = ef = td = 0.0
    N = lambda x, X_, M_: sum(G * Mk * (Xk - x) / np.linalg.norm(Xk - x) ** 3 for Xk, Mk in zip(X_, M_)); nu = lambda v: v * law(np.linalg.norm(v) / a0) / (np.linalg.norm(v) / a0); X = np.asarray(X, float)
    for e, w in dirs:
        x = d * e; A = field(x, [o3], [m], a0, n, dw, L); B = field(x, X, M, a0, n, dw, L); T = field(x, np.vstack([o3, X]), np.append(m, M), a0, n, dw, L); al -= w * A @ e; lo -= w * (T - A - B) @ e; td -= w * B @ e
        q, p = N(x, [o3], [m]), N(x, X, M); ef -= w * (nu(q + p) - nu(q) - nu(p)) @ e
    return al, lo / al, ef / al, td / al
for f, a0 in FOOT.items():
    P(f"\n==== {f} ====")
    # controls
    d = 10 * KPC; e = max(abs(-field(z * d, [o3], [M * MS], a0, n, dw)[2] / a0 / law(G * M * MS / d ** 2 / a0) - 1) for M in (1e7, 1e9, 1e11, 1e13)); ck(e < 3e-3, f"one point mass gives the law: worst {e:.1e}")
    r_ = np.random.default_rng(5); sz = 2500; rr = (r_.random(sz) ** (-2 / 3) - 1) ** -.5; vv = r_.normal(size=(sz, 3)); pts = rr[:, None] * vv / np.linalg.norm(vv, axis=1)[:, None]; n3, dw3 = sphere(24, 24); a_ = 3 * KPC; m_ = .1 * a0 * a_ ** 2 / G; dd = sphere(3, 6)[0]
    for r in (4 / 3, 10): p1 = -np.mean([field(e * r * a_, pts * a_, np.full(sz, m_ / sz), a0, n3, dw3) @ e for e in dd]) / a0; p2 = plummer_window([r], .1)[0, 0]; ck(abs(p1 / p2 - 1) < .05, f"Plummer sphere (y 0.1) at {r:.2f} a: {sz} points {p1:.5f}, closed form {p2:.5f}; the law on its Newton pull {law(.1*r/(1+r*r)**1.5):.5f}")
    m1, m2, D = 1e11 * MS, 1e10 * MS, 3e3 * KPC; Q = lambda M: a0 * np.trapz(law(G * (t := np.linspace(0, 1, 200001) ** 2 * M) / D ** 2 / a0), t); F1 = field(o3, [z * D], [m2], a0, n, dw, self_m=m1)[2] * m1; F2 = -field(z * D, [o3], [m1], a0, n, dw, self_m=m2)[2] * m2; Fq = Q(m1 + m2) - Q(m1) - Q(m2); Fd = 2 / 3 * math.sqrt(G * a0) * ((m1 + m2) ** 1.5 - m1 ** 1.5 - m2 ** 1.5) / D
    ck(abs(F1 / F2 - 1) < 1e-4, f"momentum: force on body 1 over minus force on body 2 = {F1/F2:.6f}"); ck(abs(F1 / Fq - 1) < 3e-3 and abs(F1 / Fd - 1) < 6e-2, f"two bodies: force over Q(m1+m2) - Q(m1) - Q(m2), Q = Int law dM: {F1/Fq:.5f}; over the deep formula {F1/Fd:.4f}")
    # composite falls as one
    P("COMPOSITE. Body of mass m split into two halves s apart, near a neighbour of mass Mn at D: its fall against an unsplit body, and that fall against a feather's")
    for m, Mn, D in ((1e10, 1e11, 200), (1e11, 1e11, 200), (1e8, 6e10, 100)):
        r = []; one = field(o3, [z * D * KPC], [Mn * MS], a0, n, dw, self_m=m * MS)[2]; te = field(o3, [z * D * KPC], [Mn * MS], a0, n, dw)[2]
        for s in (.02, .1, .3):
            for ax in (z, np.array([1., 0, 0])): h = ax * s * D * KPC / 2; r.append((field(h, [-h, z * D * KPC], [m * MS / 2, Mn * MS], a0, n, dw, self_m=m * MS / 2)[2] + field(-h, [h, z * D * KPC], [m * MS / 2, Mn * MS], a0, n, dw, self_m=m * MS / 2)[2]) / 2 / one - 1)
        P(f"   m {m:.0e} Mn {Mn:.0e} D {D} kpc: split s/D 0.02, 0.1, 0.3 (along, across): " + " ".join(f"{v:+.4f}" for v in r) + f"; body over feather {one/te:.4f}")
    # inner pull
    P("INNER PULL of a system with a neighbour: change of the mean own pull (window law) | the same with the outside field put in the law | the neighbour's own mean inward tide. Share of the pull alone")
    rng = np.random.default_rng(3); v = rng.normal(size=(4, 3)); v /= np.linalg.norm(v, axis=1)[:, None]; grp = v * np.array([150, 200, 250, 300])[:, None] * KPC
    for nm, m, X, M, ds in (("equal masses 1e11, D 200", 1e11, [z * 200 * KPC], [1e11], (2, 10, 20, 40)), ("1e10 by 1e12, D 200", 1e10, [z * 200 * KPC], [1e12], (2, 10, 20)), ("dwarf 1e6 in a Milky Way 6e10, D 80", 1e6, [z * 80 * KPC], [6e10], (.05, .2, 1)), ("dwarf 1e8 beside 1e11, D 80", 1e8, [z * 80 * KPC], [1e11], (.5, 2.7, 8)), ("group: 5e10 with 1e11, 5e10, 3e10, 3e10 at 150 to 300", 5e10, grp, [1e11, 5e10, 3e10, 3e10], (5, 15, 40))):
        for d in ds: a = inner(d * KPC, m * MS, X, np.array(M) * MS, a0); P(f"   {nm:55s} d {d:5} kpc: own pull {a[0]/a0:.4f} a0; {a[1]:+.4f} | {a[2]:+.4f} | {a[3]:+.4f}")
    # order in d/D, dependence on the neighbour
    L1 = [inner(x * 200 * KPC, 1e9 * MS, [z * 200 * KPC], [1e11 * MS], a0)[1] for x in (.0125, .025, .05, .1)]; P("ORDER: change at d/D 0.0125, 0.025, 0.05, 0.1: " + " ".join(f"{v:+.5f}" for v in L1) + f"; slope {math.log(L1[2]/L1[0])/math.log(4):.3f} (1 = first order, 3 would be a tide)")
    L2 = [inner(.05 * 200 * KPC, 1e9 * MS, [z * 200 * KPC], [q * 1e9 * MS], a0)[1:3] for q in (.1, 1, 10, 100, 1e3, 1e4)]; P("SIZE at d/D 0.05 for neighbours of 0.1 to 1e4 times the own mass, window law | outside field in the law: " + "; ".join(f"{a:+.4f} | {b:+.4f}" for a, b in L2)); ck(max(abs(a) for a, b in L2) < 1.5 * .05 / 2 * 1.1, "it stays below (3/4) d/D, the share of the balls that can hold both")
    L3 = [inner(20 * KPC, 1e10 * MS, [z * D * KPC], [1e12 * MS * (D / 200) ** 2], a0)[1:3] for D in (200, 800, 3200, 12800)]; P("STEADY OUTSIDE PULL (Newton pull of the neighbour held fixed), D 200, 800, 3200, 12800 kpc: " + "; ".join(f"{a:+.5f} | {b:+.4f}" for a, b in L3)); ck(abs(L3[3][0]) < .002 and abs(L3[3][1]) > .05, "a perfectly even outside pull does nothing inside: the window law's change dies, the other law's stays")
    # uniform medium
    P("EVEN MEDIUM around a Plummer dwarf (scale a): change of its own pull at 4/3 a against Rc = radius at which a ball of medium weighs as much as the dwarf")
    for yv in (1e-3, 1e-1): P(f"   y {yv}: " + "; ".join(f"Rc/a {rc}: {plummer_window([4/3], yv, rho=3/(4*np.pi*rc**3))[0,0]/plummer_window([4/3], yv)[0,0]-1:+.4f}" for rc in (3, 10, 30, 100, 300)))
    # star in a galaxy
    rho0, l = 0.10 * MS / PC ** 3, 300 * PC; R = np.exp(np.linspace(math.log(1e-3 * PC), math.log(100 * PC), 4000)); c, w = np.polynomial.legendre.leggauss(40)
    def fall(m, Lc=0.0):
        M = 4 / 3 * np.pi * R[:, None] ** 3 * rho0 * (1 + R[:, None] * c / l); Wf = lambda M_: (lambda u: a0 ** 2 / (np.pi * G * R[:, None]) * (u * K(u) - 2 * u * g_(u / 4)))(G * M_ / (a0 * R[:, None] ** 2)); W_M = G * M / (np.pi * R[:, None] ** 5) * H(G * M / (a0 * R[:, None] ** 2)); W_N = G * M / (np.pi * R[:, None] ** 5)
        s = (Wf(M + m) - Wf(M) - Wf(np.full_like(M, m))) / m if m else W_M; s = np.where(R[:, None] < Lc, W_N, s); return np.trapz((s * c * w).sum(1) * 2 * np.pi * R ** 3, np.log(R))
    P(f"STAR IN THE DISC (0.10 Msun/pc^3 falling by 1/e in 300 pc, balls to 100 pc): fall of a 1 and 10 Msun star less a feather's: P {fall(MS)-fall(0):+.2e}, {fall(10*MS)-fall(0):+.2e} m/s^2; L {fall(MS,24*PC)-fall(0,24*PC):+.2e}, {fall(10*MS,24*PC)-fall(0,24*PC):+.2e}; the disc pulls with about 1e-10")
    # (c) the Sun
    LL = 24 * PC; mars, sat = 1.523679 * AU, 9.5826 * AU; lim = 3.72e-14; GMs = G * MS; al_ = -field(z * mars, [o3], [MS], a0, n, dw, LL)[2] - GMs / mars ** 2; xx = np.exp(np.linspace(math.log(LL), math.log(1e4 * LL), 4000)); alone = GMs * np.trapz(xx ** -2 * (H(GMs / (a0 * xx ** 2)) - 1), np.log(xx)); hand = .75 * math.sqrt(GMs * a0) / LL
    P(f"SUN, L 24 pc, nothing else in the balls: extra pull toward the Sun {alone:.3e} m/s^2 (hand {hand:.3e}); limit at Mars {lim:.2e}: {alone/lim:.2f} times, {'FAILS' if alone > lim else 'PASSES'}; no cut (P): {(law(GMs/mars**2/a0)*a0-GMs/mars**2):.2e}, {(law(GMs/mars**2/a0)*a0-GMs/mars**2)/lim:.0f} times, FAILS. Least L alone {alone*24/lim:.0f} pc")
    ck(abs(alone / hand - 1) < .01, "alone: the integral is the hand formula (3/4) sqrt(G M a0)/L")
    c2, w2 = np.polynomial.legendre.leggauss(40); ph = (np.arange(48) + .5) / 48 * 2 * np.pi; R2 = LL * np.exp(np.linspace(0, math.log(1000), 200)); tz, wz = np.polynomial.legendre.leggauss(60)
    def env(rho, hz, sdir, z0=0.0, Lc=LL):
        """extra pull toward the Sun on a body in direction sdir from which the Sun is seen; layer rho sech^2(z/hz), Sun z0 above its middle"""
        Rr = R2[:, None] * Lc / LL; zz = Rr[..., None] * tz; dens = lambda zc: np.pi * (Rr[..., None] ** 2 - zz ** 2) / np.cosh(np.clip((zc[..., None] + zz + z0) / hz, -200, 200)) ** 2; M = rho * (dens(Rr * c2) * wz).sum(-1) * Rr + MS; ex = (C(G * M / (a0 * Rr ** 2)) - 1) * GMs / np.pi * Rr ** -2; T = np.trapz(ex, np.log(Rr[:, 0]), axis=0)                                       # [cos]
        nn = np.stack([np.sqrt(1 - c2[:, None] ** 2) * np.cos(ph), np.sqrt(1 - c2[:, None] ** 2) * np.sin(ph), c2[:, None] * np.ones(48)], -1); on = (nn @ sdir) > 0; return (nn * (on * T[:, None] * w2[:, None] * 2 * np.pi / 48)[..., None]).sum((0, 1))
    xh = np.array([1., 0, 0]); KG = MS / PC ** 3; WORD = True
    for rho in (.05, .10, .20):
        a, b = env(rho * KG, 300 * PC, xh, 20 * PC), env(rho * KG, 300 * PC, z, 20 * PC); m0 = max(np.linalg.norm(a), np.linalg.norm(b)); q2 = abs(a @ xh - b @ z) / sat; WORD &= m0 < lim and q2 < 5.2e-27
        P(f"SUN with stars, {rho:.2f} Msun/pc^3: mass in a ball of 24 pc {rho*4/3*math.pi*24**3:.0f} Msun; extra pull {a@xh:.2e} (in the plane), {b@z:.2e} (toward the pole) m/s^2, {lim/m0:.0f} times below the limit; uneven part over Saturn's distance {q2:.1e} s^-2 against 5.2e-27")
    lo = [np.linalg.norm(env(.1 * KG, 300 * PC, xh, 20 * PC, Lc * PC)) for Lc in (1.5, 2, 3, 5, 10, 24)]; P("   the same at 0.10 for L 1.5, 2, 3, 5, 10, 24 pc: " + " ".join(f"{v:.1e}" for v in lo))
    P(f"WORD (c) {f}: L alone in empty space FAILS by {alone/lim:.1f}; in the real surroundings {'PASSES' if WORD else 'FAILS'}")
P("ALL PASS" if not BAD else f"{BAD} FAIL"); sys.exit(BAD > 0)
