#!/usr/bin/env python3
"""KHR1B: the program's own checks (RULES.md section 8, C1 to C6), at small size.

  python3 -B check_khr1b.py [C0 C1 C2 C3 C4 C5 C6]      (default: all)

Prints one PASS/FAIL line per check, with the numbers behind it.
"""
import os, sys, math, time, random
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import khr1b as K

LINES = []


def say(name, ok, msg):
    line = f"{name}: {'PASS' if ok else 'FAIL'}  {msg}"
    LINES.append(line)
    print(line, flush=True)


# ------------------------------------------------------------------ C0: the laid bodies
def C0():
    for g, Mx, rx in (("3e10", 3.15e12, 229.0), ("1e11", 3.29e12, 233.0)):
        b = K.cold_body(g)
        ok = abs(b["Mcold"] / Mx - 1) < 0.01 and abs(b["re"] / rx - 1) < 0.01
        say(f"C0 body {g}", ok, f"laid cold mass {b['Mcold']:.4e} (brief ~{Mx:.3g}), edge {b['re']:.2f} kpc (brief ~{rx:g})")


# ------------------------------------------------------------------ C1: push and gravity against slopes
def C1():
    sim = K.Sim("P", "3e10", "round500", 6000, 11, quiet=True)
    rng = np.random.default_rng(5)
    ns = sim.ns
    rel = sim.pos[ns:] - sim.mid
    r = np.linalg.norm(rel, axis=1)
    pick = (r > 40) & (r < 200) & (rng.uniform(0, 1, sim.N) < 0.3)
    sim.state[pick] = K.ST_C
    # give the bits some motion so the configuration is not special
    sim.pos[ns:] += rng.normal(0, 0.5, (sim.N, 3))
    mid = sim.mid.copy()
    sim.fields(sim.pos, mid)
    parts = sim._parts
    isG, isC = parts["isG"], parts["isC"]
    rr = np.linalg.norm(sim.pos - mid, axis=1)
    # bits that would cross a level's edge within the shift are left out of the groups: there
    # the grid that holds a bit changes and F jumps (said in PLAN.md)
    ainf = np.max(np.abs(sim.pos - mid), axis=1)
    edges = np.array([sim.nest.W[l] - 2 * sim.nest.h[l] for l in range(sim.nest.L)])
    clear = np.min(np.abs(ainf[:, None] - edges[None, :]), axis=1) > 0.1
    groups = {
        "G, 20-80 kpc, x>0": clear & isG & (rr > 20) & (rr < 80) & (sim.pos[:, 0] - mid[0] > 0),
        "G, 5-15 kpc, y>0": clear & isG & (rr > 5) & (rr < 15) & (sim.pos[:, 1] - mid[1] > 0),
        "G, inside 5 kpc": clear & isG & (rr < 5),
        "C bits, x>0": clear & isC & (sim.pos[:, 0] - mid[0] > 0),
        "C bits, all": clear & isC,
    }
    worst = 0.0
    for name, S in groups.items():
        key = "yC" if "C bits" in name else "yG"
        fpush = (sim.mass[S][:, None] * parts[key][S]).sum(0)
        slope = np.zeros(3)
        d = 0.001      # smaller than the finest cell (0.078 kpc): a larger step lets bits cross cells
        for ax in range(3):
            Fv = []
            for sgn in (+1, -1):
                p2 = sim.pos.copy()
                p2[S, ax] += sgn * d
                _, F = sim.fields(p2, mid, want_F=True)
                Fv.append(F["g"] + F["c"])
            slope[ax] = (Fv[0] - Fv[1]) / (2 * d)
        err = np.linalg.norm(fpush + slope) / max(np.linalg.norm(slope), 1e-300)
        worst = max(worst, err)
        say(f"C1 push, {name} ({int(S.sum())} bits)", err < 0.01,
            f"force sum {np.array2string(fpush, precision=4)} vs -dF/dx {np.array2string(-slope, precision=4)}, rel. diff {err:.2e}")
    # gravity: grid force on an off-centre group against direct softened sums from all other bits
    sim.fields(sim.pos, mid)
    parts = sim._parts
    Dall = parts["Dall"]
    for name, S in (("stars, x>0", (np.arange(len(rr)) < ns) & (sim.pos[:, 0] - mid[0] > 0)),
                    ("G, 20-80 kpc, x>0", groups["G, 20-80 kpc, x>0"]),
                    ("C bits, x>0", groups["C bits, x>0"])):
        fg = -K.A0 * (sim.mass[S][:, None] * Dall[S]).sum(0)
        idxS = np.nonzero(S)[0]
        oth = np.nonzero(~S)[0]
        fd = np.zeros(3)
        for k in range(0, len(idxS), 400):
            a = idxS[k:k + 400]
            dx = sim.pos[oth][None, :, :] - sim.pos[a][:, None, :]
            r2 = (dx ** 2).sum(-1) + K.SOFT ** 2
            fd += (K.G * sim.mass[a][:, None, None] * sim.mass[oth][None, :, None] * dx / r2[..., None] ** 1.5).sum((0, 1))
        err = np.linalg.norm(fg - fd) / np.linalg.norm(fd)
        say(f"C1 gravity, {name}", err < 0.01,
            f"grid {np.array2string(fg, precision=4)} vs direct {np.array2string(fd, precision=4)}, rel. diff {err:.2e}")
    # round body alone: grid push against a0 [E - b S'] on spheres
    sim2 = K.Sim("P", "3e10", "alone", 6000, 12, quiet=True)
    sim2.fields(sim2.pos, sim2.mid)
    p2 = sim2._parts
    sp = sim2.spheres()
    rel = sim2.pos - sim2.mid
    rr2 = np.linalg.norm(rel, axis=1)
    D1 = np.interp(rr2, K.RG, sp["D1"])
    rad = (p2["yG"] * rel).sum(1) / np.maximum(rr2, 1e-9)
    want = K.A0 * (K.Efun(D1) - K.bSp(D1))
    for lo, hi in ((3, 10), (10, 30), (30, 100), (100, 220)):
        S = p2["isG"] & (rr2 > lo) & (rr2 < hi)
        e = abs(np.median(rad[S] / want[S]) - 1)
        print(f"C1 INFO round body alone, push on spheres {lo}-{hi} kpc ({int(S.sum())} bits): median grid/sphere "
              f"{np.median(rad[S] / want[S]):.4f}; not a check: few bits, and E is steep near D0", flush=True)


# ------------------------------------------------------------------ C2: held
def C2():
    rng = np.random.default_rng(3)
    nb, Mb, ab = 20000, 1e12, 20.0
    # Plummer body at rest
    X = rng.uniform(0, 1, nb)
    rb = ab / np.sqrt(X ** (-2.0 / 3.0) - 1.0)
    rb = rb[rb < 2000]
    nb = len(rb)

    def iso(n):
        z = rng.uniform(-1, 1, n); ph = rng.uniform(0, 2 * math.pi, n); q = np.sqrt(1 - z * z)
        return np.stack([q * np.cos(ph), q * np.sin(ph), z], axis=1)
    pb = rb[:, None] * iso(nb)
    mb = np.full(nb, Mb / nb)
    nt = 100000
    rt = rng.uniform(1.0, 200.0, nt)
    pt = rt[:, None] * iso(nt)
    vesc = np.sqrt(2 * K.G * Mb / np.sqrt(rt ** 2 + ab ** 2))
    fac = np.where(rng.uniform(0, 1, nt) < 0.5, 0.97, 1.03)
    vt = (fac * vesc)[:, None] * iso(nt)
    pos = np.concatenate([pb, pt]); vel = np.concatenate([np.zeros((nb, 3)), vt])
    m = np.concatenate([mb, np.full(nt, 1e-6)])
    r = np.linalg.norm(pos, axis=1)
    held = K.held_mask(r, (vel ** 2).sum(1), m, np.zeros(len(r)))
    right = np.mean(held[nb:] == (fac < 1))
    say("C2 held, 3% under/over escape", right >= 0.99, f"{right * 100:.2f}% of 100,000 told right; body bits held {held[:nb].mean() * 100:.2f}%")
    # a clump flying past at 1000 km/s
    nc = 2000
    pc = np.array([60.0, 0, 0]) + rng.normal(0, 1.0, (nc, 3))
    vc = np.array([0, 1000.0, 0]) + rng.normal(0, 5.0, (nc, 3))
    pos = np.concatenate([pb, pc]); vel = np.concatenate([np.zeros((nb, 3)), vc])
    m = np.concatenate([mb, np.full(nc, 1e10 / nc)])
    held = K.held_mask(np.linalg.norm(pos, axis=1), (vel ** 2).sum(1), m, np.zeros(len(m)))
    say("C2 clump at 1000 km/s not held", held[nb:].sum() == 0, f"{int(held[nb:].sum())} of {nc} clump bits held")


# ------------------------------------------------------------------ C3: meetings
def make_ctx(n, setP=True, cluster=True):
    c = K.Ctx()
    c.st = [K.ST_G] * n
    c.v = [[0.0, 0.0, 0.0] for _ in range(n)]
    c.vm = [0.0, 0.0, 0.0]
    c.held = [True] * n
    c.setP = setP
    c.cluster = cluster
    c.Hg = [-1000.0] * n
    c.Hc = [-500.0] * n
    c.yg = [2000.0] * n
    c.yc = [1500.0] * n
    c.yl = [1500.0] * n
    c.vcg = [300.0] * n
    c.vcc = [1200.0] * n
    c.sig = [800.0] * n
    c.fL = [0.25] * n
    c.fC = [0.05] * n
    c.fO = 0.1
    c.movshare = 0.5
    c.reset = set()
    c.led_dw = c.led_lost = c.led_paid = c.led_err = 0.0
    return c


def C3():
    rng = np.random.default_rng(9)
    hT = 0.004 * K.GYR
    # own rates: a uniform cube of bits with a known density
    n, Lb = 40000, 20.0
    m = 1e6
    pc = rng.uniform(0, Lb, (n, 3))
    rho_true = n * m / Lb ** 3
    inner = np.all((pc > 3) & (pc < Lb - 3), axis=1)
    trials, got, exp = 30, 0, 0.0
    for _ in range(trials):
        meet, part, rho = K.own_draws(pc, m, hT, rng)
        got += inner[meet].sum()
        exp += inner.sum() * (1 - math.exp(-K.KMEET * rho_true * hT))
    say("C3 own meeting rate", abs(got / exp - 1) < 0.03,
        f"drawn {got} against 1-exp(-k rho h) with the true density: {exp:.0f} (ratio {got / exp:.4f}); density from 16 neighbours median/true {np.median(rho[inner]) / rho_true:.4f}")
    # partner among the 16 neighbours
    d = np.linalg.norm(pc[meet] - pc[part], axis=1)
    say("C3 own partner is a near neighbour", np.all(d > 0) and np.percentile(d, 99) < 3.0, f"99th pct partner distance {np.percentile(d, 99):.3f} kpc")
    # cluster rate and partner kinds / speeds
    cl = K.Cluster("P")
    R = 400.0
    rhoc = 6 / 7 * cl.rho(R)
    pcl = 1 - math.exp(-K.KMEET * rhoc * hT)
    nd = 400000
    draws = (rng.uniform(0, 1, nd) < pcl).sum()
    say("C3 cluster meeting rate", abs(draws / (nd * pcl) - 1) < 0.03, f"{draws} against {nd * pcl:.0f}")
    c = make_ctx(1)
    c.st[0] = K.ST_X
    c.v[0] = [5000.0, 0, 0]      # fast X: never changes anything, only the draws are counted
    rnd = random.Random(4)
    kinds = {"L": 0, "C": 0, "O": 0, "X": 0}
    vl, vo = [], []
    M = 200000
    for _ in range(M):
        K.cl_meet(c, 0, rnd)
        kinds[c.last_kind] += 1
        (vl if c.last_kind == "L" else vo).append(c.last_vp[0])
    want = {"L": 0.25, "C": 0.05, "O": 0.1, "X": 0.6}
    errs = {k: kinds[k] / M / want[k] - 1 for k in want}
    sl, so = np.std(vl), np.std(vo)
    ok = all(abs(e) < 0.03 for e in errs.values()) and abs(sl / (1.25 * 800) - 1) < 0.03 and abs(so / 800 - 1) < 0.03
    say("C3 cluster partner kinds and speeds", ok,
        "kind shares/wanted-1 " + ", ".join(f"{k} {e:+.4f}" for k, e in errs.items()) + f"; sigma loose {sl:.1f} (1000), others {so:.1f} (800)")

    # outcomes, one by one, against numbers worked out by hand
    out = []
    # rule 2: X meets calm G, w=200, held, H=+1000 -> w'^2 = (170)^2 - 4000, X settles
    c = make_ctx(2); c.st[0] = K.ST_X; c.v[0] = [200.0, 0, 0]; c.Hg = [1000.0, 1000.0]
    K.own_pair(c, 0, 1)
    wp = math.sqrt(170 ** 2 - 4000)
    out.append(("2 heal", c.st[0] == K.ST_G and abs((c.v[0][0] - c.v[1][0]) - wp) < 1e-9 and abs(c.v[0][0] + c.v[1][0] - 200) < 1e-9))
    c = make_ctx(2); c.st[0] = K.ST_X; c.v[0] = [200.0, 0, 0]; c.Hg = [8000.0, 0.0]
    K.own_pair(c, 0, 1)
    out.append(("2 cannot pay", c.st[0] == K.ST_X and c.v[0][0] == 200.0))
    c = make_ctx(2); c.st[0] = K.ST_X; c.v[0] = [400.0, 0, 0]
    K.own_pair(c, 0, 1)
    out.append(("2 w>=375", c.st[0] == K.ST_X and c.v[0][0] == 400.0))
    c = make_ctx(2); c.st[0] = K.ST_X; c.v[0] = [100.0, 0, 0]; c.held[0] = False
    K.own_pair(c, 0, 1)
    out.append(("2 may not join", c.st[0] == K.ST_X))
    # rule 3a: G and C, one at rest -> nothing
    c = make_ctx(2); c.st[1] = K.ST_C; c.v[0] = [100.0, 0, 0]
    out.append(("3a", K.own_pair(c, 0, 1) == "3a" and c.v[0][0] == 100.0))
    # rule 3b (set P): w^2 < 0.2 * mean depth (2000) = 400 -> w = 15 nothing
    c = make_ctx(2); c.v[0] = [15.0, 0, 0]
    out.append(("3b P limit", K.own_pair(c, 0, 1) == "3b"))
    c = make_ctx(2, setP=False); c.v[0] = [15.0, 0, 0]
    K.own_pair(c, 0, 1)
    out.append(("3b absent in J", abs(c.v[0][0] - c.v[1][0] - 0.85 * 15) < 1e-12))
    # rule 3c: G (moving) and C (moving), different halos; G not held, its fall larger -> goes to C
    c = make_ctx(2); c.st[1] = K.ST_C; c.v[0] = [200.0, 0, 0]; c.v[1] = [0, 0, 300.0]
    c.held[0] = False; c.Hg = [500.0, 0.0]; c.Hc = [-100.0, 100.0]
    K.own_pair(c, 0, 1)
    out.append(("3c over", c.st[0] == K.ST_C and c.st[1] == K.ST_C))
    # rule 4: both moving, w = 1000, costs 1000 + 0 (H=-1000 for 0, +50 for 1) -> both X, w'^2 = 1e6 - 4000
    c = make_ctx(2); c.v[0] = [600.0, 0, 0]; c.v[1] = [-400.0, 0, 0]; c.Hg = [-1000.0, 50.0]
    K.own_pair(c, 0, 1)
    out.append(("4 break", c.st == [K.ST_X, K.ST_X] and abs(c.v[0][0] - c.v[1][0] - math.sqrt(1e6 - 4000)) < 1e-9))
    c = make_ctx(2); c.v[0] = [1000.0, 0, 0]; c.vm = [1000.0, 0, 0]; c.v[1] = [0.0, 0, 0]; c.vcg = [300.0, 1.0]
    c.v[1] = [0.0, 0, 0]
    # bit 0 at rest against the middle, bit 1 moves (u = 1000 > 300/6): only 1 breaks
    c.Hg = [-1000.0, -1000.0]
    K.own_pair(c, 0, 1)
    out.append(("4 rest stays", c.st == [K.ST_G, K.ST_X]))
    # rule 5: X with a loose partner, held -> G; pays like 2
    class FixedRnd:
        def __init__(self, u, vp): self.u, self.vp, self.k = u, vp, 0
        def random(self): return self.u
        def gauss(self, a, s):
            v = self.vp[self.k % 3]; self.k += 1; return v
    c = make_ctx(1); c.st[0] = K.ST_X; c.v[0] = [100.0, 0, 0]; c.Hg = [500.0]
    K.cl_meet(c, 0, FixedRnd(0.01, [0.0, 0.0, 0.0]))
    w2 = 85.0 ** 2 - 2000.0
    out.append(("5 loose heal", c.st[0] == K.ST_G and abs(c.v[0][0] - (50 + 0.5 * math.sqrt(w2))) < 1e-9))
    c = make_ctx(1); c.st[0] = K.ST_X; c.v[0] = [100.0, 0, 0]
    K.cl_meet(c, 0, FixedRnd(0.27, [0.0, 0.0, 0.0]))       # a C partner, bit held -> cannot join C
    out.append(("5 C partner, held", c.st[0] == K.ST_X))
    # rule 6: calm bit meets X, w = 100 -> w' = 85
    c = make_ctx(1); c.v[0] = [100.0, 0, 0]
    K.cl_meet(c, 0, FixedRnd(0.99, [0.0, 0.0, 0.0]))
    out.append(("6", abs(c.v[0][0] - (50 + 42.5)) < 1e-9))
    # rule 7: G at rest, loose partner -> touch (P limit: w^2=250000 > 0.2*1750)
    c = make_ctx(1)
    K.cl_meet(c, 0, FixedRnd(0.01, [500.0, 0, 0]))
    out.append(("7 loose touch", abs(c.v[0][0] - (250 - 0.5 * 425)) < 1e-9))
    c = make_ctx(1)
    K.cl_meet(c, 0, FixedRnd(0.27, [100.0, 0, 0]))           # G at rest, C partner: no touch
    out.append(("7 no touch", c.v[0][0] == 0.0))
    c = make_ctx(1); c.v[0] = [400.0, 0, 0]; c.held[0] = False; c.Hg = [0.0]; c.Hc = [-10.0]
    K.cl_meet(c, 0, FixedRnd(0.27, [0.0, 0.0, 300.0]))       # G moves, C moves (|vp|=300 > 200): touch, then over
    out.append(("7 G over to C", c.st[0] == K.ST_C))
    # rule 8: bit moves, w >= 750, loose partner, H=-1000 -> cost 1000
    c = make_ctx(1); c.v[0] = [900.0, 0, 0]
    K.cl_meet(c, 0, FixedRnd(0.01, [0.0, 0.0, 0.0]))
    out.append(("8 loose break", c.st[0] == K.ST_X and abs(c.v[0][0] - (450 + 0.5 * math.sqrt(810000 - 4000))) < 1e-9))
    c = make_ctx(1); c.v[0] = [900.0, 0, 0]
    K.cl_meet(c, 0, FixedRnd(0.27, [0.0, 0.0, 300.0]))       # moving C partner: more than can be paid
    out.append(("8 moving C", c.st[0] == K.ST_G and c.v[0][0] == 900.0))
    bad = [k for k, ok in out if not ok]
    say("C3 outcomes, rules 2 to 8 one by one", not bad, f"{len(out) - len(bad)} of {len(out)} right" + (f"; wrong: {bad}" if bad else ""))
    # random meetings: momentum kept in own meetings, motion + height + lost warmth kept
    rnd = random.Random(1)
    n = 400
    c = make_ctx(n, setP=True)
    for i in range(n):
        c.st[i] = rnd.choice([K.ST_G, K.ST_C, K.ST_X])
        c.v[i] = [rnd.gauss(0, 400) for _ in range(3)]
        c.held[i] = rnd.random() < 0.5
        c.Hg[i] = rnd.uniform(-3000, 3000); c.Hc[i] = rnd.uniform(-3000, 3000)
    pmax = 0.0
    for _ in range(20000):
        i, j = rnd.randrange(n), rnd.randrange(n)
        if i == j:
            continue
        P0 = [c.v[i][a] + c.v[j][a] for a in range(3)]
        K.own_pair(c, i, j)
        pmax = max(pmax, max(abs(c.v[i][a] + c.v[j][a] - P0[a]) for a in range(3)))
    for _ in range(20000):
        K.cl_meet(c, rnd.randrange(n), rnd)
    say("C3 own meetings keep momentum", pmax < 1e-9, f"largest change of a pair's momentum {pmax:.1e} km/s")
    say("C3 motion + height + lost warmth kept", c.led_err < 1e-6 * max(c.led_dw, 1),
        f"w^2/4 given up {c.led_dw:.4e} = lost {c.led_lost:.4e} + paid {c.led_paid:.4e}; worst single mismatch {c.led_err:.1e}")


# ------------------------------------------------------------------ C4: set J
def C4():
    rng = np.random.default_rng(21)
    sim = K.Sim("J", "3e10", "alone", 3000, 4, quiet=True)
    ns = sim.ns
    sim.spheres()
    sim.update_shapes(set())
    pc = sim.pos[ns:]
    dd, _ = K.cKDTree(pc).query(pc, k=17)
    r16 = np.maximum(dd[:, 16], 0.3)
    sim.vol = sim.mcold / (15.0 * sim.mcold / (4.0 / 3.0 * math.pi * r16 ** 3))
    car = sim.car
    # deformed shapes and a random flow
    Q = rng.normal(0, 0.15, (len(car), 3, 3))
    sim.hmat[car] = np.eye(3) + 0.5 * (Q + np.transpose(Q, (0, 2, 1)))
    sim.vel[ns:] = rng.normal(0, 5.0, (sim.N, 3))

    def Eshape(h):
        rel = sim.pos[ns:][car] - sim.mid
        r = np.linalg.norm(rel, axis=1)
        nh = rel / r[:, None]
        D1 = np.interp(r, K.RG, sim.D1tab)
        return (sim.vol[car] * K.FPRE * K.Ufun(D1) * K.S2_of(h, nh)).sum()
    a = sim.shape_acc()
    power = (sim.mcold * a * sim.vel[ns:]).sum()
    L = sim.Lcar
    h0 = sim.hmat[car]
    dts = 1e-7
    dh = -(np.transpose(L, (0, 2, 1)) @ h0 + h0 @ L)
    dE = (Eshape(h0 + dts * dh) - Eshape(h0 - dts * dh)) / (2 * dts)
    err = abs(power + dE) / abs(dE)
    say("C4 force against the slope of the shape energy", err < 1e-3, f"power of the forces {power:.6e}, -dE/dt {-dE:.6e}, rel. diff {err:.1e}")
    ptot = (sim.mcold * a).sum(0)
    scale = (sim.mcold * np.abs(a)).sum()
    say("C4 momentum kept", np.linalg.norm(ptot) < 1e-10 * scale, f"|sum of forces| / sum |forces| = {np.linalg.norm(ptot) / scale:.1e}")
    # a body turning as a whole: positions turned exactly, shapes carried by the flow
    Om = np.array([0.0, 0.0, 30.0 / 50.0])          # 30 km/s at 50 kpc
    rel = sim.pos[ns:] - sim.mid
    sim.vel[ns:] = np.cross(Om, rel) + sim.vmid
    sim.shape_acc()
    E0 = Eshape(sim.hmat[car])
    T = 0.1 * K.GYR
    nst = 400
    dt = T / nst
    th = np.linalg.norm(Om) * dt
    Rz = np.array([[math.cos(th), -math.sin(th), 0], [math.sin(th), math.cos(th), 0], [0, 0, 1]])
    for _ in range(nst):
        sim.shape_acc()
        L1 = sim.Lcar.copy()
        rel = (sim.pos[ns:] - sim.mid) @ Rz.T
        sim.pos[ns:] = sim.mid + rel
        sim.vel[ns:] = np.cross(Om, rel) + sim.vmid
        sim.shape_acc()
        L2 = sim.Lcar
        Am = np.eye(3)[None] - 0.5 * dt * (L1 + L2)
        h = sim.hmat[car]
        sim.hmat[car] = np.einsum("pji,pjk,pkl->pil", Am, h, Am)
    E1 = Eshape(sim.hmat[car])
    rel_d = abs(E1 - E0) / abs(E0)
    say("C4 a body turning as a whole gains no shape energy", rel_d < 1e-3,
        f"shape energy before {E0:.6e}, after turning {math.degrees(np.linalg.norm(Om) * T):.0f} deg {E1:.6e}, rel. change {rel_d:.1e}")
    sim.hmat[car] = np.eye(3) + 0.5 * (Q + np.transpose(Q, (0, 2, 1)))
    aref = np.abs(sim.shape_acc()).max()
    sim.hmat[car] = np.tile(np.eye(3), (len(car), 1, 1))
    a = sim.shape_acc()
    say("C4 fresh shapes: no force", np.abs(a).max() < 1e-6 * aref,
        f"largest acceleration {np.abs(a).max():.1e} against {aref:.1e} with deformed shapes")


# ------------------------------------------------------------------ C5: orbits
def C5():
    cl = K.Cluster("P")
    for ORB, rin in (("round500", 500.0), ("o1500_300", 300.0), ("o1000_150", 150.0)):
        x, v = K.orbit_start(cl, ORB)
        dt = 0.0002 * K.GYR
        Rmin, Rmax = 1e9, 0
        for _ in range(int(3.0 / 0.0002)):
            R = np.linalg.norm(x)
            a = -K.G * cl.Mass(R) / R ** 3 * x
            v = v + 0.5 * dt * a
            x = x + dt * v
            R = np.linalg.norm(x)
            a = -K.G * cl.Mass(R) / R ** 3 * x
            v = v + 0.5 * dt * a
            Rmin, Rmax = min(Rmin, R), max(Rmax, R)
        e = abs(Rmin / rin - 1)
        say(f"C5 orbit {ORB}", e < 0.01 and (ORB != "round500" or abs(Rmax / 500 - 1) < 0.01),
            f"inner radius reached {Rmin:.2f} kpc (wanted {rin:g}), outer {Rmax:.2f}")


# ------------------------------------------------------------------ C6: half the step, twice the bits
def C6():
    T = float(os.environ.get("KHR1B_C6_T", "0.1"))
    N = int(os.environ.get("KHR1B_C6_N", "2000"))
    res = {}
    for name, n, dt in (("base", N, 0.001), ("half step", N, 0.0005), ("twice bits", 2 * N, 0.001)):
        t0 = time.time()
        sim = K.Sim("P", "3e10", "round500", n, 31, dt_gyr=dt, quiet=True)
        outs, sec = sim.run(T_gyr=T)
        res[name] = outs[-1]
        print(f"   C6 {name}: N={n} dt={dt} Gyr, {sec:.0f} s, all={['%.4e' % x for x in outs[-1]['all']]}", flush=True)
    b = res["base"]["all"][0]
    for name in ("half step", "twice bits"):
        d = abs(res[name]["all"][0] / b - 1)
        say(f"C6 {name}, mass inside 4/3 Re at {T} Gyr", d < 0.01, f"moved by {d:.4f}")


ALL = {"C0": C0, "C1": C1, "C2": C2, "C3": C3, "C4": C4, "C5": C5, "C6": C6}

if __name__ == "__main__":
    want = sys.argv[1:] or list(ALL)
    for k in want:
        t0 = time.time()
        ALL[k]()
        print(f"   ({k} took {time.time() - t0:.0f} s)", flush=True)
    print("\n".join(["", "SUMMARY"] + LINES))
