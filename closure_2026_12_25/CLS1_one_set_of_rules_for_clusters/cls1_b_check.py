"""CLS1 test B, known answers (FROZEN_CRITERIA.md section 5).   python3 -W ignore -B cls1_b_check.py -> cls1_b_check.out
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from cls1_lib import *
LG, BAD = [], []; t0 = time.time(); g = np.random.default_rng(5); D0 = .08 / 1.08; ETA = .003
def P(s): print(s, flush=True); LG.append(s)
def ok(c, s): P(("PASS " if c else "FAIL ") + s); BAD.append(s) if not c else None
def on_the_law(f, Mb, soft, pm):
    """calm charge at rest on the law round Mb of ordinary matter with softened pull: places, and the mass inside r"""
    a0 = A0[f]; E = np.geomspace(D0 / (1 - D0), 1e4, 400000); D = E / (1 + E) + ETA * E; b = E - D; r = np.geomspace(.05, 3000, 60000); bh = G * Mb * r / (r * r + soft ** 2) ** 1.5 / a0; Dr = np.interp(bh, b, D, left=0.); M = np.maximum.accumulate(Dr * a0 * r * r / G); k = (bh > b[0]) & (r > soft); e = r[k].max(); M = np.where(r <= e, M, M[r <= e].max())
    n = int(M.max() / pm); u = (np.arange(n) + .5) / n * M.max(); R = np.interp(u, M[r <= e], r[r <= e]); d = g.normal(size=(n, 3)); d /= np.linalg.norm(d, axis=1)[:, None]; return d * R[:, None], (lambda q: np.interp(q, r, M)), e
class Gal(L3.Body):
    def __init__(s, Mb, soft): q = np.geomspace(.5, 2000, 400); super().__init__(dict(r=q, m=Mb * q ** 3 / (q * q + soft ** 2) ** 1.5, Mt=Mb, z=0.)); s.M = Mb
def pushes(law, f, x, m, calm, e, bodies=True):
    """push on each calm charge, and all pull, for places at rest in a box"""
    Z = L3.Points(m, calm, np.ones(len(m))); Z.place(x, np.zeros(3)); i = np.arange(len(x)); A = law.sums(Z, i, x, np.ones(len(x)), e); ge = G * A[:, 3:]; q = np.sqrt((ge * ge).sum(1)) + 1e-30; h = -(A0[f] * L3.push(q / A0[f], D0, ETA) / q)[:, None] * ge * calm[:, None]; return h, G * A[:, :3], A
for f in FT:
    # 1, 2
    n = 6000; x = g.normal(size=(n, 3)) * 300; m = g.random(n) * 1e10; calm = g.random(n) < .7; law = Law(foot=f); law.born(n); law.kind[calm] = 1; law.up(); law.fast = False; one = Law(foot=f, onepush=True); a, b = pushes(law, f, x, m, calm, 10.), pushes(one, f, x, m, calm, 10.); z, zp = (np.abs(p[calm] - q[calm]).max() / np.abs(q[calm]).max() for p, q in zip(b[1:], a[1:]) ), 0; z = max(z); zp = np.abs(a[0][calm] - b[0][calm]).max() / np.abs(b[0][calm]).max(); ok(z < 1e-5 and zp < 1e-4, "1. %s, all charge in one halo, against LCL1's: pulls %.1e (1e-5), pushes %.1e (1e-4, D1: near its edge the push grows 333 times as fast as the pull)" % (f, z, zp))
    law.kind[calm] = g.integers(1, 4, calm.sum()); law.up(); Z = L3.Points(m, calm, np.ones(n)); Z.place(x, np.zeros(3)); i = np.flatnonzero(calm)[:400]; A = law.sums(Z, i, x[i], np.ones(400), 10.)[:, 3:]; B = np.zeros((400, 3))
    for q, j in enumerate(i): k = calm & (law.kind == law.kind[j]); d = x[k] - x[j]; B[q] = (d * (m[k] / ((d * d).sum(1) + 100.) ** 1.5)[:, None]).sum(0)
    z = np.abs(A - B).max() / np.abs(B).max(); ok(z < 1e-4, "2. %s, three halos mixed in one place: own pull by the chip against a plain sum %.1e (1e-4)" % (f, z))
    n = 90000; x = (g.normal(size=(n, 3)) * 800).astype(np.float32).astype(float); m = (g.random(n) * 1e10).astype(np.float32).astype(float); calm = g.random(n) < .7; ef = np.where(g.random(n) < .7, 1., 2.); law = Law(foot=f); law.born(n); law.kind[calm] = g.integers(1, 30, calm.sum()); law.up(); Z = L3.Points(m, calm, ef); Z.place(x, np.zeros(3)); i = np.sort(np.flatnonzero(calm)[g.permutation(calm.sum())[:45001]]); a = law.sums(Z, i, x[i], ef[i] ** 2, 10.)[::225]; law.fast = False; b = law.sums(Z, i, x[i], ef[i] ** 2, 10.)[::225]; B = np.zeros((len(a), 6))
    for q, j in enumerate(i[::225]): d = x - x[j]; w = m * ((d * d).sum(1) + 50. * (ef[j] ** 2 + ef ** 2)) ** -1.5; B[q, :3] = (d * w[:, None]).sum(0); B[q, 3:] = (d * (w * (calm & (law.kind == law.kind[j])))[:, None]).sum(0)
    e = lambda y: max(np.abs(y[:, q] - B[:, q]).max() / np.abs(B[:, q]).max() for q in (slice(0, 3), slice(3, 6))); ok(e(a) < 1e-5, "2. %s, 29 halos, 90,000 points, 201 places in double precision: the faster sum is off by %.1e (1e-5), the plain chip sum by %.1e" % (f, e(a), e(b)))
    # 3
    pm = 2e8; x, Mr, edge = on_the_law(f, 1e11, 10., pm); n = len(x); law = Law(foot=f, meanfix=L3.RCOLD, D0fix=D0); law.born(n); law.kind[:] = 1; law.next = 2; law.up(); o = run((x, np.zeros((n, 3)), np.full(n, pm), np.ones(n, bool)), "xcop", f, law, eps=4., still=True, D0=D0, t1=2 / L3.TU, body=Gal(1e11, 10.), fixed=True, span=.5, dsnap=.1)
    c = np.mean([z["c"] for z in o["last"]], 0); want = Mr(RAD); w = c[1] / want[1]; ok(abs(w - 1) < .05, "3. %s, a lone halo of %.2e Msun of calm charge (edge %.0f kpc) after 2 billion years: charge inside 50 100 150 kpc over the law's %.3f %.3f %.3f (0.05 at 100); settled %d of %d, halos %d" % (f, n * pm, edge, *(c[:3] / want[:3]), law.settled.sum(), n, law.n["halos"]))
    # 4
    xb, Mb_, eb = on_the_law(f, 3e13, 60., 1e10); y = x + np.array([400., 0, 0]); X = np.concatenate([xb, y, np.zeros((1, 3)), [[400., 0, 0]]]); m = np.r_[np.full(len(xb), 1e10), np.full(n, pm), 3e13, 1e11]; calm = np.r_[np.ones(len(xb) + n, bool), False, False]; s_ = np.arange(len(X)); s_ = (s_ >= len(xb)) & (s_ < len(xb) + n); R = []
    for law in (Law(foot=f), Law(foot=f, onepush=True)): law.born(len(X)); law.kind[calm] = 1; law.kind[s_] = 2; law.up(); h, gg, _ = pushes(law, f, X, m, calm, 10.); R.append((np.linalg.norm(h[s_].mean(0)), np.linalg.norm(gg[s_].mean(0)), np.abs(h[s_]).mean()))
    ok(R[0][0] / R[0][1] < 1e-2 and R[1][0] / R[1][1] > .3, "4. %s, that halo at 400 kpc in one of %.1e Msun: mean push on it over its pull %.1e before a halo's push on itself is taken off, nothing after; with one push for all (sabotage) %.2f, seen" % (f, len(xb) * 1e10, R[0][0] / R[0][1], R[1][0] / R[1][1]))
def meet(w, rest, kinds, calm2=True, n=200000, p=.05, **kw):
    law = Law(**kw); law.born(2 * n); law.kind[:n], law.kind[n:] = kinds; law.rest[:n], law.rest[n:] = rest; law.settled = law.rest.copy(); x = np.zeros((2 * n, 3)); v = np.zeros((2 * n, 3)); v[:n, 0] = w; calm = np.ones(2 * n, bool); calm[n:] = calm2; at = np.flatnonzero(calm); nb = np.where(at < n, at + n, at - n)[:, None]; law.once(x, v, calm, at, np.full(len(at), p), nb, None); return law.n, (~calm[:n]).sum(), (~calm[n:]).sum() if calm2 else 0, n * p
a, l, s_, w = meet(1500., (False, True), (1, 2)); ok(s_ == 0 and abs(l / w - 1) < .03, "5. a stream at 1500 km/s through a settled halo: settled that broke %d, loose %d of %.0f that met (0.03); kept %d" % (s_, l, w, a["kept"]))
a, l, s_, w = meet(1500., (True, False), (2, 1), calm2=False); ok(l == 0, "5. free charge through a settled halo: broke %d, kept %d" % (l, a["kept"]))
a, l, s_, w = meet(1500., (False, False), (1, 2)); ok(abs(l / w - 1) < .03 and abs(s_ / w - 1) < .03, "5. two streams: broke %d and %d of %.0f" % (l, s_, w))
a, l, s_, w = meet(1500., (False, True), (1, 2), hold=False); ok(abs(s_ / w - 1) < .03, "5. sabotage, settled charge may break: %d of %.0f, seen" % (s_, w))
for rest, kinds, want, t in (((False, False), (1, 2), 1, "two halos, both move"), ((True, False), (1, 2), 0, "two halos, one at rest"), ((True, True), (1, 2), 0, "two halos, both at rest"), ((True, True), (1, 1), 1, "one halo, both at rest")):
    a, l, s_, w = meet(300., rest, kinds); ok(l == s_ == 0 and abs(a["soft"] / w - want) < .03 and a["dp"] < 1e-9, "6. 300 km/s, %s: touches %d of %.0f, wanted %s" % (t, a["soft"], w, "all" if want else "none"))
# 7: LCL1's scene
pm = 8.4e9; mean = L3.RCOLD; ball = lambda n, R: (lambda e, r: e / np.linalg.norm(e, axis=1)[:, None] * r[:, None])(g.normal(size=(n, 3)), R * g.random(n) ** .8); a, b, c = 1500, 300, 60
def scene(xa, xb, xc, va, vb, vc, law, times=2):
    X = np.concatenate([xa, xb, xc, sx, xa[:300], xb[:60], xc[:12]]); n = a + b + c + 3000; cold = np.r_[np.ones(n, bool), np.zeros(372, bool)]; V = np.concatenate([va + g.normal(size=(a, 3)) * 8, vb + g.normal(size=(b, 3)) * 5, vc + g.normal(size=(c, 3)) * 3, sv, np.zeros((372, 3))]); hp = np.where(np.arange(len(X))[:, None] < a + b + c, 1., 0.) * np.ones(3)
    for _ in range(times): law.belong(X, V, np.full(len(X), pm), cold.copy(), cold, cold, hp, None, mean, pm)
    k = np.where(law.settled, law.kind, 0); return k[:a], k[a:a + b], k[a + b:a + b + c], k[a + b + c:n]
xa, xb, xc = ball(a, 350.), ball(b, 200.), ball(c, 70.); sx = (g.random((3000, 3)) - .5) * 3e4; sv = g.normal(size=(3000, 3)) * 300; e = np.array([1., 0, 0])
for J in (False, True):
    law = Law(joins=J, D0fix=D0); t = "J" if J else "N"; ma, mb, mc, ms = scene(xa, xb + 3000 * e, xc - 4000 * e, -400 * e, 400 * e, 0 * e, law); A, B, C = (np.bincount(q).argmax() for q in (ma, mb, mc)); ok(len({A, B, C}) == 3 and min(A, B, C) > 0 and min((ma == A).mean(), (mb == B).mean(), (mc == C).mean()) > .95 and (ms > 0).sum() == 0, "7. %s, two halos moving apart at 800 km/s and a small one: names %d %d %d, settled %.2f %.2f %.2f, strangers settled %d" % (t, A, B, C, (ma == A).mean(), (mb == B).mean(), (mc == C).mean(), (ms > 0).sum()))
    ma, mb, mc, ms = scene(xa, xb + 3000 * e, xc + 150 * e, -400 * e, 400 * e, 300 * e, law); ok((mc == C).mean() > .95 and (ma == A).mean() > .95, "7. %s, the small one passing through the great one at 700 km/s keeps its own: %d of %d; the great one's %d of %d; torn %d" % (t, (mc == C).sum(), c, (ma == A).sum(), a, law.n["torn"]))
    ma, mb, mc, ms = scene(xa, xb + 3000 * e, xc, -400 * e, 400 * e, -400 * e, law); w = A if J else C; ok((mc == w).mean() > .95, "7. %s, at rest in the middle of the great one it %s: %d of %d; names given out %d" % (t, "takes the great one's push" if J else "keeps its own", (mc == w).sum(), c, law.next - 1))
P("ALL PASS" if not BAD else "%d FAILED" % len(BAD)); P("%.0f s" % (time.time() - t0)); P(END); open(HERE + "/cls1_b_check.out", "w").write("\n".join(LG) + "\n"); sys.exit(1 if BAD else 0)
