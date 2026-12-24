"""JLY1, after the fact, no vote: the jelly without the small-strain shortcut (question 5d missed its line: strain 0.55 against 0.5, close to the plane at 4 kpc).
Every bit of charge is followed from its relaxed place X to where it rests, x = X + a_l(r) P_l outwards + b_l(r) dP_l/dtheta sideways; S^2 is the full form of FROZEN_CRITERIA.md with h from the whole deformation, the direction n and W taken from the push where the charge now is.
Stationary point of  int { al W S^2 dV + rho_0 [f + y + f_disc](x) } + |grad f|^2/(8 pi G) - W*; solved by Newton steps with all second derivatives. Inside 1 kpc the disc's uneven pull is faded out and the jelly is made up to 30 times stiffer, in both programs, so that the edge of the grid plays no part; the data begin at 4.5 kpc.
  python3 -W ignore -B jly1_finite.py -> jly1_finite.out / .json ("again" repeats only the fit from the stored differences).   Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import sys; ARGF = sys.argv[1:]; sys.argv = [sys.argv[0]]; from jly1_milky import *; import torch; torch.set_default_dtype(torch.float64); torch.set_num_threads(2); LOG.clear(); OK.clear()
class Finite:
    def __init__(s, p, foot, al, form="firm", eps=.003, lmax=24, nr=220, K_=28, core=1.):
        s.form = form
        d, b, g = comps(shells(nr, .2, 600.), lmax); s.J = J = Jelly(shells(nr, .2, 600.), p[1] * d(p[0]) + p[2] * b + p[3] * g, A0[foot], eps); r = J.r; n = len(r); s.n, s.ls, s.a0, s.eps, s.al = n, np.arange(0, lmax + 1, 2), A0[foot], eps, al; s.rm = np.sqrt(r[1:] * r[:-1]); s.dr = np.diff(r); mid = lambda q: np.sqrt(q[1:] * q[:-1]); s.stiff = lambda q: al * (1 + 30 / (1 + (q / core) ** 4))
        x, w = leggauss(K_); mu, wk = (x + 1) / 2, w / 2; th = np.arccos(mu); P_ = legs(lmax + 1, mu); st = np.sin(th); T = np.array([0 * mu if l == 0 else -l * (P_[l - 1] - mu * P_[l]) / st for l in s.ls]); Q_ = np.array([-l * (l + 1) * P_[l] - mu / st * T[i] for i, l in enumerate(s.ls)]); t = torch.tensor; s.P, s.T, s.Q, s.cT, s.th = t(P_[s.ls]), t(T), t(Q_), t(mu / st * T), t(th); s.w0 = t((s.rm ** 2 * s.dr)[:, None] * wk[None]); s.rho0 = t(mid(J.rc))[:, None]; s.tr, s.tm, s.tdr = t(r), t(s.rm), t(s.dr); s.lr0, s.h = math.log(r[0]), math.log(r[1] / r[0]); s.pb = t(np.array([J.pb[l] / (1 + (core / r) ** 4) if l else 0 * r for l in s.ls])); s.g0 = t(J.g0); s.K0 = s.a0 ** 2 / C4; s.x0 = t(mid(J.x))
        wn = np.zeros(n); wn[1:] += s.dr / 2; wn[:-1] += s.dr / 2; Dm = sp.diags([-1 / s.dr, 1 / s.dr], [0, 1], shape=(n - 1, n)).tocsr(); Am = sp.diags([np.full(n - 1, .5)] * 2, [0, 1], shape=(n - 1, n)).tocsr(); vm, vn = s.rm ** 2 * s.dr, r ** 2 * wn; mum, mu_ = s.stiff(s.rm) * mid(J.W), s.stiff(r) * J.W; Ca = sp.diags(vm * mid(J.rc)) @ Dm; ga = sp.diags(1 / s.rm); gb = Dm - ga @ Am; DD = Dm.T @ sp.diags(vm) @ Dm; Dy = Dm.T @ sp.diags(vm * J.along(mid(J.x))) @ Dm; s.lu = []; s.sz = []; s.bc = []
        for l in s.ls:
            L, M = l * (l + 1), (l - 1) * (l + 2); K1 = sp.diags(vm * mum * L); Cb = sp.diags(vn * L * J.rc / r); bc = np.zeros(n); bc[-1] = (l + 1) * r[-1]; bc[0] += l * r[0]; s.bc.append(bc); tt = vn * L / r ** 2 + bc
            if l: Kt = sp.bmat([[ga.T @ K1 @ ga, ga.T @ K1 @ gb, Ca, Ca], [gb.T @ K1 @ ga, gb.T @ K1 @ gb + sp.diags(vn * mu_ * L * M / r ** 2), Cb, Cb], [Ca.T, Cb.T, (DD + sp.diags(tt)) / C4, None], [Ca.T, Cb.T, None, -(Dy + sp.diags(tt * J.across(J.x))) / C4]], format="csc")
            else: Kt = sp.bmat([[None, None, Ca, Ca], [None, sp.eye(n), None, None], [Ca.T, None, (DD + sp.diags(tt)) / C4, None], [Ca.T, None, None, -(Dy + sp.diags(tt * J.across(J.x))) / C4]], format="csc")
            sc = 1 / np.sqrt(np.abs(Kt).max(1).toarray().ravel()); S_ = sp.diags(sc); s.lu.append((splu((S_ @ Kt @ S_).tocsc()), sc))
        s.bc = t(np.array(s.bc)); s.N = 4 * n - 1; s.sc = np.tile(np.r_[np.ones(2 * n - 1), np.full(2 * n, 1e-2)], len(s.ls))
    def split(s, U): U = U.reshape(len(s.ls), s.N); n = s.n; return U[:, :n - 1], U[:, n - 1:2 * n - 1] * (s.lt > 0), U[:, 2 * n - 1:3 * n - 1], U[:, 3 * n - 1:]
    def at(s, f, lr, der=False):
        """smooth spline (cubic B-splines in ln r, natural ends) through the nodal rows f at the points lr: value for every order (and d/dln r)"""
        if not hasattr(s, "Bi"): n = s.n; B = np.zeros((n + 2, n + 2)); k = np.arange(n); B[k + 1, k], B[k + 1, k + 1], B[k + 1, k + 2] = 1 / 6, 2 / 3, 1 / 6; B[0, :3] = B[-1, -3:] = 1., -2., 1.; s.Bi = torch.tensor(np.linalg.inv(B)[:, 1:-1])
        c = f @ s.Bi.T; q = (lr - s.lr0) / s.h; i = torch.clamp(torch.floor(q.detach()).long(), 0, s.n - 2); u = q - i; o = 1 - u; c0, c1, c2, c3 = c[:, i], c[:, i + 1], c[:, i + 2], c[:, i + 3]; v = (c0 * o ** 3 + c1 * (3 * u ** 3 - 6 * u ** 2 + 4) + c2 * (3 * o ** 3 - 6 * o ** 2 + 4) + c3 * u ** 3) / 6
        return (v, (-c0 * o ** 2 + c1 * (3 * u ** 2 - 4 * u) + c2 * (-3 * o ** 2 + 4 * o) + c3 * u ** 2) / (2 * s.h)) if der else v
    def energy(s, U, lam):
        a, b, f, y = s.split(U); rm = s.tm[:, None]; bm = .5 * (b[:, 1:] + b[:, :-1]); db = (b[:, 1:] - b[:, :-1]) / s.tdr; da = torch.cat([(a[:, 1:2] - a[:, :1]) / (s.tm[1] - s.tm[0]), (a[:, 2:] - a[:, :-2]) / (s.tm[2:] - s.tm[:-2]), (a[:, -1:] - a[:, -2:-1]) / (s.tm[-1] - s.tm[-2])], 1); X = lambda c, B: torch.einsum("li,lk->ik", c, B)
        xr, xt = X(a, s.P), X(bm, s.T); Frr, Frt, Ftr, Ftt, Fpp = 1 + X(da, s.P), (X(a, s.T) - xt) / rm, X(db, s.T), 1 + (xr + X(bm, s.Q)) / rm, 1 + (xr + X(bm, s.cT)) / rm; det = Frr * Ftt - Frt * Ftr; Jv = det * Fpp; s.fold = float(Jv.min()); s.Jv = Jv.detach()
        rp = torch.sqrt((rm + xr) ** 2 + xt ** 2); dl = torch.atan2(xt, rm + xr); thp = s.th[None] + dl; m = torch.cos(thp); sn = torch.sin(thp); lr = torch.log(rp); lm = int(s.ls[-1]); Pl = [torch.ones_like(m), m]
        for l in range(1, lm): Pl.append(((2 * l + 1) * m * Pl[l] - l * Pl[l - 1]) / (l + 1))
        Pe = torch.stack([Pl[l] for l in s.ls]); Te = torch.stack([0 * m if l == 0 else -int(l) * (Pl[l - 1] - m * Pl[l]) / sn for l in s.ls]); tot = s.at(lam * s.pb + f + y, lr); fm = .5 * (f[:, 1:] + f[:, :-1] + y[:, 1:] + y[:, :-1]); Eg = (s.w0 * s.rho0 * ((Pe * tot).sum(0) - X(fm, s.P))).sum()
        yv, yd = s.at(y, lr, True); g0 = s.at(torch.log(s.g0)[None], lr)[0]; er = torch.exp(g0) - (Pe * yd).sum(0) / rp; et = -(Te * yv).sum(0) / rp; e = torch.sqrt(er ** 2 + et ** 2); x = e / s.a0; W = s.K0 * (torch.log1p(x) - x / (1 + x) + s.eps * x ** 2 / 2); c, z = torch.cos(dl), torch.sin(dl); nr, nt = (er * c - et * z) / e, (er * z + et * c) / e
        gn = ((Ftt * nr - Frt * nt) / det, (-Ftr * nr + Frr * nt) / det); gt = ((-Ftt * nt - Frt * nr) / det, (Ftr * nt + Frr * nr) / det); hn, ht, hm, hp = gn[0] ** 2 + gn[1] ** 2, gt[0] ** 2 + gt[1] ** 2, gn[0] * gt[0] + gn[1] * gt[1], 1 / Fpp ** 2; S2 = .5 * ((ht - hp) / (ht + hp)) ** 2 + hm ** 2 / (hn * (ht + hp)) if s.form == "frozen" else (ht - hp) ** 2 / (8 * ht * hp) + hm ** 2 / (2 * (hn * ht - hm ** 2)); s.S2, s.sq = S2.detach(), torch.log(torch.sqrt(hp / ht)).detach(); Ee = (s.w0 * Jv * s.stiff(rm) * W * S2).sum()
        L = s.lt * (s.lt + 1); nrm = 1 / (2 * s.lt + 1); vol = s.tm ** 2 * s.tdr; fd = (f[:, 1:] - f[:, :-1]) / s.tdr; fa = .5 * (f[:, 1:] ** 2 + f[:, :-1] ** 2); Ef = ((nrm * (vol * (fd ** 2 + L * fa / s.tm ** 2))).sum() + (nrm * s.bc * f ** 2).sum()) / (2 * C4)
        yr = X((y[:, 1:] - y[:, :-1]) / s.tdr, s.P); yt = X(.5 * (y[:, 1:] + y[:, :-1]), s.T) / rm; gb = s.x0[:, None] * s.a0; xe = torch.sqrt((gb - yr) ** 2 + yt ** 2) / s.a0; x0 = s.x0[:, None]; Wd = lambda q: q - torch.log1p(q) + s.eps * q ** 2 / 2; Ey = -(s.w0 * s.K0 * (Wd(xe) - Wd(x0) + (x0 / (1 + x0) + s.eps * x0) * yr / s.a0)).sum() - (nrm * s.bc * s.across * y ** 2).sum() / (2 * C4); return Eg + Ee + Ef + Ey
    def grad(s, U, lam): u = torch.tensor(U, requires_grad=True); return torch.autograd.grad(s.energy(u, lam), u)[0].numpy().reshape(len(s.ls), s.N)
    def step(s, U, lam):
        """the first-order matrices against the full forces; the grid's own error at rest without a disc is taken off, so a round halo stays exactly at rest"""
        if not hasattr(s, "g00"): s.g00 = s.grad(0 * U, 0.)
        g = s.grad(U, lam) - s.g00; return np.concatenate([-(2 * l + 1) * q[1] * q[0].solve(q[1] * g[i]) for i, (l, q) in enumerate(zip(s.ls, s.lu))])
    def slopes(s, U, lam, w=9):
        """all second derivatives of the energy at U: products with combs of unit vectors, w grid cells apart at least, then one sparse factorisation"""
        nl, n = len(s.ls), s.n; u = torch.tensor(U, requires_grad=True); g, = torch.autograd.grad(s.energy(u, lam), u, create_graph=True); node = np.tile(np.r_[np.arange(n - 1), np.arange(n), np.arange(n), np.arange(n)], nl); kind = np.concatenate([4 * l + np.r_[np.zeros(n - 1, int), np.repeat([1, 2, 3], n)] for l in range(nl)]); tab = -np.ones((4 * nl, n), int); tab[kind, node] = np.arange(len(U)); M = 2 * w + 1; I_, J_, V_ = [], [], []; row = np.arange(len(U))
        for m in range(M):
            c = m + M * np.round((node - m) / M).astype(int); good = (c >= 0) & (c < n)
            for k in range(4 * nl):
                if k == 1: continue
                v = np.zeros(len(U)); q = tab[k, m::M]; v[q[q >= 0]] = 1; h = torch.autograd.grad(g, u, torch.tensor(v), retain_graph=True)[0].numpy(); col = np.where(good, tab[k, np.clip(c, 0, n - 1)], -1); t = (h != 0) & (col >= 0); I_.append(row[t]); J_.append(col[t]); V_.append(h[t])
        b0 = tab[1]; A = sp.csc_matrix((np.concatenate(V_ + [np.ones(n)]), (np.concatenate(I_ + [b0]), np.concatenate(J_ + [b0]))), shape=(len(U),) * 2); o = np.lexsort((kind, node)); A = A[o][:, o]; q = 1 / np.sqrt(np.abs(A).max(1).toarray().ravel() + 1e-300); D = sp.diags(q); lu = splu((D @ A @ D).tocsc(), permc_spec="NATURAL", diag_pivot_thresh=.1, options=dict(SymmetricMode=False))
        def turn(r): x = np.empty(len(r)); x[o] = q * lu.solve(q * r[o]); return x
        return turn
    def solve(s, step0=.2, tol=1e-6, talk=False):
        """the disc's weight is raised from nothing to full in steps; a step that finds no rest is halved, down to a hundredth; s.reached is the last weight at which the jelly is at rest"""
        s.lt = torch.tensor(s.ls.astype(float))[:, None]; s.across = torch.tensor(s.J.across(s.J.x)); U = np.zeros(len(s.ls) * s.N); s.first = s.step(U, 1.); big = lambda d: float(np.abs(d * s.sc).max()); two = lambda d: float(np.linalg.norm(d * s.sc)); s.path = [(0., U, 1.)]; h = step0; s.err = 0.
        while s.path[-1][0] < 1 and h > .009:
            l0, U0, _ = s.path[-1]; lam = min(1., l0 + h); U = s.first * lam if len(s.path) < 2 else U0 + (U0 - s.path[-2][1]) * (lam - l0) / (l0 - s.path[-2][0]); d = s.step(U, lam); turn, good = None, False
            for it in range(25):
                if turn is None or slow: turn = s.slopes(U, lam)
                dx = -turn((s.grad(U, lam) - s.g00).ravel()); w = 1.; n0 = two(d)
                while w > .02:
                    V = U + w * dx; dn = s.step(V, lam)
                    if np.isfinite(dn).all() and s.fold > .02 and two(dn) < (1 - 1e-3 * w) * n0: break
                    w /= 2
                else: break
                U, d, e = V, dn, big(w * dx); slow = w < 1 or two(dn) > .2 * n0
                if e < tol and big(d) < 1e-4: good = True; break
            if good: s.path.append((lam, U.copy(), s.fold)); s.err = big(d); h = min(step0, h * (1.5 if it < 7 else 1.))
            else: h /= 2
            if talk: print("  disc %.3f %s after %d Newton steps, left over %.0e, smallest volume %.2f" % (lam, "at rest" if good else "no rest", it + 1, big(d), s.fold), flush=True)
        s.reached, s.U, _ = s.path[-1]; s.path = s.path[-2:]; return s
    def read(s, U):
        n = s.n; q = U.reshape(len(s.ls), s.N)[:, 2 * n - 1:3 * n - 1]; J = s.J; o = J.out; J.out = {int(l): v for l, v in zip(s.ls, q)}; c = np.r_[J.cold(RIN, 0. * RIN)[0], np.concatenate(J.cold(ROFF, ZK + 0. * ROFF))]; J.out = o; return c
def work(a):
    p, f, al, form, kw = a; t = time.time(); s = Finite(p, f, al, form, **kw).solve(); s.energy(torch.tensor(s.U), s.reached); r = s.tm.numpy(); k = np.flatnonzero((r > 1) & (r < 30)); q = np.abs(s.sq.numpy()[k]).max(1); m = int(np.argmin(abs(r[k] - 8.12))); return dict(fi=s.read(s.U), li=s.read(s.first), reached=s.reached, err=s.err, sq=float(q.max()), at=float(r[k][q.argmax()]), sun=float(q[m]), low=float(s.Jv.numpy()[k].min()), sec=time.time() - t)
GRID, ROUGH = dict(lmax=20, nr=180, K_=24), dict(lmax=16, nr=140, K_=20)
def again(OUT, AL):
    """question 1 with the difference between the full problem and first order added at every ordinary matter tried"""
    P("\n  Question 1 again with the difference added to the jelly's pull at every ordinary matter tried:"); g = fit.__globals__; keep = g["pred"]
    for f in FT:
        for a in AL:
            if "firm %s %g" % (f, a) not in OUT: continue
            D = np.array(OUT["firm %s %g" % (f, a)]); g["pred"] = lambda kind, foot, p, q=None, eps=.003: pred(kind, foot, p, q, eps); o1 = fit(("jelly", a, 0.), f); g["pred"] = lambda kind, foot, p, q=None, eps=.003: pred(kind, foot, p, q, eps) + D; o = fit(("jelly", a, 0.), f); g["pred"] = keep; P("  %-9s stiffness %-4g full squeeze, firm: %s\n%31sfirst order %s: chi-square %.1f" % (f, a, line(o), "", o1["word"], o1["chi2"]))
def done(): P("\nchecks: %d of %d pass" % (sum(OK), len(OK))); P("JLY1; information only; adopts nothing; no gate word moves; kappa = 1/2 and 5.41 FITTED; footings never pooled"); open(os.path.join(HERE, "jly1_finite.out"), "w").write("\n".join(LOG) + "\n")
if __name__ == "__main__":
    jm = json.load(open(os.path.join(HERE, "jly1_milky.json"))); AL = (1., 3., .3)
    if ARGF[:1] == ["again"]: old = open(os.path.join(HERE, "jly1_finite.out")).read().split("\n\n  Question 1 again")[0].split("\n"); [P(x) for x in old]; OK.append("PASS  grid" in "\n".join(old)); again(json.load(open(os.path.join(HERE, "jly1_finite.json"))), AL); done(); sys.exit()
    if ARGF[:1] == ["try"]: s = Finite(tuple(jm["canonical"]["par"]), "canonical", 1., ARGF[1], **ROUGH).solve(talk=True); print(s.reached, s.read(s.U)[:3] - s.read(s.first)[:3], (s.read(s.U) - s.read(s.first))[14:] * KU); sys.exit()
    for g in (GRID, ROUGH): comps(shells(g["nr"], .2, 600.), g["lmax"])
    J_ = [(tuple(jm[f]["par"]), f, a, w, GRID) for w in ("firm", "frozen") for f in FT for a in AL] + [(tuple(jm[f]["par"]), f, 1., "firm", ROUGH) for f in FT]
    P("JLY1, after the fact, no vote: the jelly without the small-strain shortcut, at question 1's best ordinary matter\n  frozen = the full form written in FROZEN_CRITERIA.md: its resistance to a squeeze s (logarithm) goes as tanh s / cosh^2 s and peaks at 0.385, at s = 0.66; firm = the form with sinh in place of tanh, the same at small squeeze, never softening"); OUT = {}
    with ProcessPoolExecutor(7) as ex: R = list(ex.map(work, J_))
    for (p, f, a, w, g), o in zip(J_, R):
        n0 = newton(p); va, ka = show_(n0 + o["fi"]); vb, kb = show_(n0 + o["li"]); full = o["reached"] > .9999; D = (o["fi"] - o["li"]); nm = "%s %s %g%s" % (w, f, a, "" if g is GRID else " rough")
        P("  %-6s %-9s stiffness %-4g%s %s" % (w, f, a, "" if g is GRID else " (rougher grid)", "carries the whole disc: speeds %s km/s, first order %s; pull at the Sun %.2f, first order %.2f; pulls differ by %+.2f to %+.2f from 4.5 to 9 kpc" % (np.round(va, 1), np.round(vb, 1), ka(R0), kb(R0), (D[14:] * KU).min(), (D[14:] * KU).max()) if full else "GIVES WAY at %.2f of the disc's weight, about %.1f kpc from the centre" % (o["reached"], o["at"])) + "; largest squeeze %.2f at %.1f kpc, %.2f at the Sun; smallest volume %.2f; left over %.0e; %.0f s" % (o["sq"], o["at"], o["sun"], o["low"], o["err"], o["sec"]))
        if full: OUT[nm] = D.tolist()
    ck = lambda f: float(np.abs((np.array(OUT["firm %s 1" % f]) - np.array(OUT["firm %s 1 rough" % f]))[14:] * KU).max()); check("grid: the difference from first order on two grids", all("firm %s 1 rough" % f in OUT and ck(f) < .5 for f in FT), "pulls agree to %s units (errors are 3 to 6)" % " and ".join("%.2f" % ck(f) for f in FT if "firm %s 1 rough" % f in OUT))
    json.dump(OUT, open(os.path.join(HERE, "jly1_finite.json"), "w")); again(OUT, AL); done()
