"""Known answers A1 to A6 of PLAN.md. Usage: bsp_checks.py [plant_fast | plant_noperiod]"""
import sys
import time
import bsp_model as B
import numpy as np
from scipy.special import erf

plant = sys.argv[1] if len(sys.argv) > 1 else ""
B.PLANT_FAST = plant == "plant_fast"
B.PLANT_NOPERIOD = plant == "plant_noperiod"
t0 = time.time()
res = []


def line(name, ok, text):
    res.append((name, bool(ok)))
    print(f"{name}  {'PASS' if ok else 'FAIL'}  {text}", flush=True)


print("Information only: adopts nothing. kappa = 1/2, 5.41 and L* are FITTED.")
if plant:
    print("PLANTED ERROR:", plant)

# A1: uniform Maxwellian background, Newton. The same moment and drag routines with a made-up shape of constant depth.


class Flat:
    pass


fl = Flat()
sig, rho, mu, lnL = 1.0, 0.3, 1e-3, 5.0
fl.edges = np.linspace(0, 30.0, 1500)
ce = 0.5 * (fl.edges[1:] + fl.edges[:-1])
fl.f = {"star": rho / (2 * np.pi * sig ** 2) ** 1.5 * np.exp((ce - 30.0) / sig ** 2)}
fl.moment = lambda f, p, v2, n: B.Shape.moment(fl, f, p, v2, n)


def dec_code(v):
    v2 = np.atleast_1d(v) ** 2
    H = B.Shape.Hn(fl, "star", np.full_like(v2, 30.0), v2)
    return B.drag(mu, (np.full_like(v2, lnL), 0.0, 0.0), H, v2, np.zeros_like(v2))[0]


def dec_book(v):
    X = v / np.sqrt(2) / sig
    return 4 * np.pi * mu * rho * lnL / v ** 2 * (erf(X) - 2 * X / np.sqrt(np.pi) * np.exp(-X ** 2))


worst = 0
txt = []
for v0 in (0.5, 1.0, 2.0, 3.0):
    v = np.linspace(v0 / 2, v0, 400)
    tc, tb = np.trapz(1 / dec_code(v), v), np.trapz(1 / dec_book(v), v)
    worst = max(worst, abs(tc / tb - 1))
    txt.append(f"{tc / tb:.4f}")
line("A1", worst < 0.02, "time to lose half the speed, code/textbook, from 0.5, 1, 2, 3 sigma: " + " ".join(txt))

# A2: circular orbit in a singular isothermal halo (vc = 1, G = 1)
sis = B.Shape(1.0, sis=True)
lnG, beta = B.orbit_rates(sis, "S", 1e-3, 1e-3, fixed=5.0)
beta[:] = 0.0
txt, worst = [], 0
for r0 in (4.0, 1.0, 0.4):
    want = 1.17 * r0 ** 2 * (1 - 1 / 16) / (1e-3 * 5.0)
    g = np.exp(np.array([np.interp(l, sis.lrc, lnG[:, -1]) for l in np.linspace(np.log(r0 / 4), np.log(r0), 400)]))
    got = np.trapz(1 / g, np.linspace(np.log(r0 / 4), np.log(r0), 400))
    L, _ = B.follow(sis, lnG[None], beta[None], np.array([np.log(r0)]), np.array([0.999]), [want])
    worst = max(worst, abs(got / want - 1))
    txt.append(f"{got / want:.4f} (end/start {np.exp(L[0, 0, 0]) / r0:.3f}, want 0.250)")
line("A2", worst < 0.03, "time from r to r/4, code/formula, r = 4, 1, 0.4: " + "; ".join(txt))

# A3 friction off, A4 density back
for foot in ("canonical", "alt"):
    worst3, worst4, neg = 0, 0, 0
    for logM, Re in ((6.5, 1.5), (7.5, 0.7), (8.7, 1.5)):
        a0p = B.A0[foot] * B.KMS2KPC * Re ** 2 / (B.G * 10 ** logM)
        sh = B.shape_for(a0p, 0.8)
        l0, k0, W = sh.start
        c, _ = B.project(sh, l0, k0, W)
        for i, s in enumerate(B.S_GRID):
            if s in (1.0, 2.0, 4.5):
                worst3 = max(worst3, np.abs(c[i] - B.sersic_cum(B.X_EDGES, 1.0, s)).max())
        ok = (sh.r > 0.05) & (sh.r < 5)
        for kind in ("star", "all"):
            back = 4 * np.pi * sh.moment(sh.f[kind], sh.psi, 2 * sh.psi, 2)
            worst4 = max(worst4, np.abs(back / (sh.rho[kind] * sh.taper) - 1)[ok].max())
            e_in = (sh.edges[1:] < sh.psi[ok].max()) & (sh.edges[:-1] > sh.psi[ok].min())
            neg += int((sh.f[kind][e_in] < 0).sum())
    line("A3 " + foot, worst3 < 0.01, f"largest difference of the cumulative share, friction off: {worst3:.4f}")
    line("A4 " + foot, worst4 < 0.02 and neg == 0, f"largest error of the density made from the phase-space density: {worst4:.4f}; negative cells {neg}")

if not plant:
    # A5: direction sums of L against brute force; AQUAL beside it
    a0p = B.A0["canonical"] * B.KMS2KPC * 0.49 / (B.G * 3e7)
    sh = B.shape_for(a0p, 0.8)
    cg, wg = np.polynomial.legendre.leggauss(400)
    ph = (np.arange(200) + 0.5) * 2 * np.pi / 200
    worst, worst_aq, txt = 0, 0, []
    for r in (0.1, 0.5, 1.5):
        for fv in (0.5, 1.0, 1.4):
            for C in (0.0, 0.6, 0.95):
                l = np.log(r)
                v2 = fv ** 2 * r * np.exp(sh.lng(l))
                psi = -sh.Phi(l)
                y = np.interp(l, sh.lr, sh.gN) / a0p
                nu, K = B.nu_K(y)
                H = [h[0] for h in sh.Hn("star", np.array([psi]), np.array([v2]))]
                A = (np.array(nu ** 2), np.array([2 * nu ** 2 * K]), np.array([nu ** 2 * K ** 2]))
                ap, aq = B.drag(1.0, A, H, v2, C)
                c = cg[:, None]
                q = np.sqrt(1 - c ** 2)
                S = np.sqrt(1 - C ** 2)
                m_ = c * C + q * S * np.cos(ph)
                cell = np.clip(np.searchsorted(sh.edges, psi - v2 * cg ** 2 / 2) - 1, 0, len(sh.edges) - 2)
                f = sh.f["star"][cell][:, None]
                base = 2 * np.pi * np.sqrt(v2) * np.abs(c) * f * wg[:, None] * (2 * np.pi / 200)
                sg = np.sign(c)
                for form in ("qumond", "aqual"):
                    if form == "qumond":
                        E2 = (nu * (1 + K * m_ ** 2)) ** 2
                    else:
                        g_a = nu * y
                        mu_a = g_a / (1 + g_a)
                        E2 = 1 / (mu_a * (1 + m_ ** 2 / (1 + g_a))) ** 2
                    bp = 2 * np.sum(base * E2 * sg * c)
                    bq = 2 * np.sum(base * E2 * sg * q * np.cos(ph))
                    size = np.hypot(bp, bq)
                    if form == "qumond":
                        worst = max(worst, abs(float(np.ravel(ap)[0]) - bp) / size, abs(float(np.ravel(aq)[0]) - bq) / size)
                    else:
                        worst_aq = max(worst_aq, abs(np.hypot(float(np.ravel(ap)[0]), float(np.ravel(aq)[0])) / size - 1))
    line("A5", worst < 0.01, f"direction sums against brute force, largest error {worst:.4f}; AQUAL form differs by at most {worst_aq:.3f} (information)")

    # A6: orbit averaging against direct integration, same friction
    M, Re, foot = 3e7, 0.7, "canonical"
    tu = np.sqrt(Re ** 3 / (B.G * M)) * B.GYR
    rng = np.random.default_rng(11)
    def compare(wd, m, rc):
        good, tot = 0, 0
        mu_ = m / M
        rc = np.array(rc)
        kp = np.array([0.45, 0.9])
        lnG, beta = B.orbit_rates(sh, wd, mu_, B.RH / Re)
        l0 = np.log(rc)
        T = 10.0 / tu
        L_, K_ = B.follow(sh, lnG[None], beta[None], l0, kp, [T])
        mean = (sh.w * sh.rn).sum(-1)
        pred = sh.bilin(mean, L_[0, 0], K_[0, 0])
        # direct
        E = np.interp(l0, sh.lrc, sh.Ec)
        J = kp * np.interp(l0, sh.lrc, sh.Jc)
        ra = np.exp(sh.bilin(sh.lnra, l0, kp))
        x, y_ = ra.copy(), np.zeros(2)
        vx, vy = np.zeros(2), J / ra
        kind = "all" if wd == "H" else "star"

        def acc(x, y_, vx, vy):
            r = np.maximum(np.hypot(x, y_), 2e-3)
            l = np.log(r)
            v2 = vx ** 2 + vy ** 2
            g = np.exp(sh.lng(l))
            vr = (x * vx + y_ * vy) / r
            v2 = np.maximum(v2, 1e-8)
            v = np.sqrt(v2)
            C = np.clip(vr / v, -1, 1)
            H = sh.Hn(kind, -sh.Phi(l), v2)
            A = B.coulomb(sh, wd, mu_, B.RH / Re, r, l, v2)
            ap, aq = B.drag(mu_, A, H, v2, C)
            S = np.sqrt(np.maximum(1 - C ** 2, 1e-12))
            ex, ey = (x / r - C * vx / v) / S, (y_ / r - C * vy / v) / S
            return -g * x / r - ap * vx / v - aq * ex, -g * y_ / r - ap * vy / v - aq * ey

        dt = 0.04
        n = int(np.ceil(T / dt))
        dt = T / n
        acc_r, cnt = np.zeros(2), 0
        s = np.array([x, y_, vx, vy])
        deriv = lambda s: np.array([s[2], s[3], *acc(*s)])
        for it in range(n):
            k1 = deriv(s)
            k2 = deriv(s + 0.5 * dt * k1)
            k3 = deriv(s + 0.5 * dt * k2)
            k4 = deriv(s + dt * k3)
            s = s + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            if it >= n - 200:
                acc_r += np.hypot(s[0], s[1])
                cnt += 1
        direct = acc_r / cnt
        for a, b, r0, k_ in zip(pred, direct, rc, kp):
            ok = abs(a / b - 1) < 0.10 or abs(a - b) < 0.05
            good += ok
            tot += 1
            print(f"    {wd} m {m:.0e} start rc {r0} circularity {k_}: averaged {a:.3f}, direct {b:.3f} {'ok' if ok else 'off'}", flush=True)
        return good, tot

    def several(cases):
        q = np.array([compare(*c_) for c_ in cases]).sum(0)
        return int(q[0]), int(q[1])

    good, tot = several([(w_, m_, (0.8, 1.6)) for w_, m_ in (("L", 6e4), ("L", 3e5), ("H", 2e5), ("H", 6e5), ("S", 6e5))])
    line("A6", good >= 8, f"{good} of {tot} orbits within the line")
    # added after the first run showed that most of these orbits end in the middle: orbits that end on the way
    good, tot = several([("L", 6e4, (1.9, 2.6)), ("L", 3e5, (2.6, 3.2)), ("H", 6e4, (1.3, 2.0)), ("H", 2e5, (2.6, 3.4)), ("S", 2e5, (0.7, 1.1))])
    line("A6b", good >= 8, f"{good} of {tot} orbits that end on the way within the line (added after A6 was seen)")

print(f"passed {sum(o for _, o in res)} of {len(res)}; {time.time() - t0:.0f} s")
if plant == "plant_fast":
    bad = [n for n, o in res if not o and n in ("A1", "A2")]
    print("planted error caught" if len(bad) == 2 else "PLANTED ERROR NOT CAUGHT", bad)
if plant == "plant_noperiod":
    bad = [n for n, o in res if not o and n.startswith("A3")]
    print("planted error caught" if len(bad) == 2 else "PLANTED ERROR NOT CAUGHT", bad)
