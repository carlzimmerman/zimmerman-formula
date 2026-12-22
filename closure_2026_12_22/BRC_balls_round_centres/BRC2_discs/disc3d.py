"""BRC2: thin rings and one fixed centre against a real three-dimensional disc.   nice -n 10 python3 -B disc3d.py -> disc3d.out   ($BRC2_SCRATCH: sparc.py's cache)
This program knows no symmetry in angle. Matter: 60 rings of 60 points, up to 9 layers in height, the same on both sides of the plane; every maximum of the blurred matter is searched for from many starts; all count.
Maxima farther out than sqrt(s)/0.08 are left out: there the points themselves (60 angles, rings 0.13 apart in ln R) would look like lumps, and real clouds are not what is asked here.
Pull on a ring of specks = direct pull of every open ball round every peak, averaged over angle, plus the slope of the energy through D and through the peak's own shift, by differences.
Patterns: none; 20 per cent two-armed; 20 per cent lopsided. T1 only, U 0.6, canonical and alt apart. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED."""
from sparc import *
LOG = []; NF = 60; PH = 2 * math.pi * (np.arange(NF) + .5) / NF; WS = .06
def P(s=""): print(s, flush=True); LOG.append(s)
class Body:
    def __init__(s, q, U, pat, f, cold):
        g, C = matter(q, Q8.GRID); w = wt(U); m = 2 * sum(a * C[k] for a, k in zip(w, KEYS)); rc = np.exp(g.xc); tc = .5 * (g.tf[1:] + g.tf[:-1]); R, z = (rc[:, None] * np.sin(tc)[None]).ravel(), (rc[:, None] * np.cos(tc)[None]).ravel(); m = m.ravel(); k = m > 0; R, z, m = R[k], z[k], m[k]
        Rl = q["R"][-1]; er = np.concatenate([[0], np.geomspace(.004 * Rl, max(R.max(), .03 * Rl) * 1.001, 60)]); ez = np.concatenate([[0], np.geomspace(.02, max(z.max(), .03) * 1.001, 9)]); H = lambda v: np.histogram2d(R, z, bins=(er, ez), weights=v)[0]; M = H(m); ok = M > 0; s.Rr = np.sqrt(H(m * R * R).sum(1) / np.maximum(M.sum(1), 1e-300)); s.zz = np.sqrt(np.where(ok, H(m * z * z) / np.where(ok, M, 1), 0)); s.M = M; s.keep = M.sum(1) > 0
        s.f, s.a0 = f, A0K[f]; s.Mt = M.sum(); s.pat = np.ones(NF) + (0 if pat is None else .2 * np.cos(pat * PH)); s.R0 = q["R"]; Rr = s.Rr[s.keep]; s.x, s.y = (Rr[:, None] * np.cos(PH)[None]).ravel(), (Rr[:, None] * np.sin(PH)[None]).ravel(); s.wp = (s.pat[None] / NF * np.ones((len(Rr), 1))); s.cold = cold
        s.last = s.key = None; s.r2h = (s.x ** 2 + s.y ** 2) / 2; s.ball0 = (M.sum(1)[s.keep][:, None] * s.wp).ravel(); s.sph = np.sqrt(H(m * (R * R + z * z)).sum(1) / np.maximum(M.sum(1), 1e-300))[s.keep] if True else None; s.hz2 = (M * s.zz ** 2).sum(1)[s.keep] / M.sum(1)[s.keep]
        Mk, zk = s.M[s.keep], s.zz[s.keep]; s.zmax = zk[Mk > 0].max(); s.lay = (Mk[:, None, :] * s.wp[:, :, None]).reshape(-1, Mk.shape[1]); s.lz2 = np.repeat(zk ** 2, NF, 0)
        if cold: M2 = float(L6.m200(s.Mt)); s.sh = L6.shells(M2, 0., 160)
    def col(s, s2): e = np.exp(-s.zz ** 2 / 2 / s2) * s.M; return (e.sum(1)[s.keep][:, None] * s.wp).ravel(), ((e * s.zz ** 2).sum(1)[s.keep][:, None] * s.wp).ravel()
    def blur(s, p, s2, w, wz, add):                                                          # one matrix product; moments are taken about the origin and shifted to p
        if s.last is not w: s.last = w; s.B = np.stack([w, w * s.x, w * s.y, w * s.x * s.x, w * s.x * s.y, w * s.y * s.y, wz], 1)
        k = np.exp((s.x[None] * p[:, :1] + s.y[None] * p[:, 1:] - s.r2h[None] - (p ** 2).sum(1)[:, None] / 2) / s2) @ s.B
        if add is not None: R, mu = add; X, Y = R * np.cos(PH), R * np.sin(PH); k = k + np.exp((X[None] * p[:, :1] + Y[None] * p[:, 1:] - R * R / 2 - (p ** 2).sum(1)[:, None] / 2) / s2) @ (np.stack([1 + 0 * X, X, Y, X * X, X * Y, Y * Y, 0 * X], 1) * mu / NF)
        px, py = p[:, 0], p[:, 1]; S, X, Y = k[:, 0], k[:, 1], k[:, 2]; return [S, X - px * S, Y - py * S, k[:, 3] - 2 * px * X + px * px * S, k[:, 4] - px * Y - py * X + px * py * S, k[:, 5] - 2 * py * Y + py * py * S, k[:, 6]]
    def peaks(s, r2F, start=None, add=None, its=60):
        if s.key != r2F: s.key, s.cw = r2F, s.col(r2F)
        w, wz = s.cw
        if start is None and math.sqrt(r2F) > 1.5 * s.R0[-1]: start = np.zeros((1, 2)) + 1e-3 * s.R0[-1]
        if start is None:
            rg = np.concatenate([[0.], np.geomspace(.05, 1.2, 14) * s.R0[-1]]); rg = rg[rg < math.sqrt(r2F) / .08]; an = 2 * math.pi * np.arange(16) / 16 + .1; pp = np.array([[a * math.cos(b), a * math.sin(b)] for a in rg for b in (an if a > 0 else [0.])]); S = s.blur(pp, r2F, w, wz, add)[0]; pk = pp[S > .02 * S.max()]; so = S[S > .02 * S.max()]; g = [0] + [i for i in range(len(pk)) if so[i] >= np.max(so[np.hypot(*(pk - pk[i]).T) < max(.35 * math.sqrt(r2F), 0) + .12 * np.hypot(*pk[i])], initial=0)]; start = np.vstack([[[0., 0.]], pk[sorted(set(g))]])
        p = start.copy()
        for it in range(its):
            a = s.blur(p, r2F, w, wz, add); gx, gy = a[1] / a[0], a[2] / a[0]; hx, hy, hc = 1 - a[3] / a[0] / r2F + (gx * gx) / r2F, 1 - a[5] / a[0] / r2F + gy * gy / r2F, -a[4] / a[0] / r2F + gx * gy / r2F; det = hx * hy - hc * hc; newt = (hx > .02) & (det > 4e-4); dx = np.where(newt, (hy * gx - hc * gy) / np.where(newt, det, 1), gx); dy = np.where(newt, (hx * gy - hc * gx) / np.where(newt, det, 1), gy); st = np.hypot(dx, dy); lim = np.minimum(1, .7 * math.sqrt(r2F) / np.maximum(st, 1e-300)); p = p + np.stack([dx * lim, dy * lim], 1)
            if st.max() < 1e-9 * s.R0[-1]: break
            if its > 20 and it in (5, 12, 25) and len(p) > 1:                             # starts that have run together are followed once
                k_ = []; [k_.append(i) for i in range(len(p)) if all(np.hypot(*(p[i] - p[j])) > .02 * math.sqrt(r2F) for j in k_)]; p = p[k_]
        a = s.blur(p, r2F, w, wz, add); S = a[0]; Axx, Ayy, Axy, Az = 1 - a[3] / S / r2F, 1 - a[5] / S / r2F, -a[4] / S / r2F, 1 - a[6] / S / r2F; tr, det = Axx + Ayy, Axx * Ayy - Axy ** 2; lo = tr / 2 - np.sqrt(np.maximum(tr * tr / 4 - det, 0)); good = (lo > 2e-3) & (Az > 0) & (np.hypot(*p.T) < math.sqrt(r2F) / .08 + 1e-6 * s.R0[-1]) & (np.hypot(a[1], a[2]) / S < 1e-3 * math.sqrt(r2F)); out = []
        for i in np.where(good)[0]:
            if all(np.hypot(*(p[i] - o[0])) > .02 * math.sqrt(r2F) for o in out): b = S[i] * (2 * math.pi * r2F) ** -1.5; out.append((p[i], math.sqrt(det[i] * Az[i]) * (b / (b + XB * RHOB)) ** 1.5))
        return out
    def inside(s, p, r):                                                                     # every layer at its own height; above 12 times the largest height the ring's mean height does
        h = (s.x - p[0]) ** 2 + (s.y - p[1]) ** 2; tn = lambda d2: .5 * (1 + np.tanh((math.log(r) - .5 * np.log(np.maximum(d2, 1e-18))) / WS))
        if r > 12 * s.zmax: return float((s.ball0 * tn(h + np.repeat(s.hz2, NF))).sum())
        return float((s.lay * tn(h[:, None] + s.lz2)).sum())
    def inhalo(s, p, r):
        if not s.cold: return 0.
        c = max(math.hypot(*p), 1e-6); a, m = s.sh; return float((m * np.clip((r * r - (a - c) ** 2) / (4 * a * c), 0, 1)).sum())
    def formula(s, r, Rt, kb):
        """sparc.py's formula on these same rings, centre only"""
        R = s.Rr[:, None] * np.ones_like(s.zz); d = np.sqrt(R ** 2 + s.zz ** 2); Mb = np.array([(s.M * .5 * (1 + np.tanh((math.log(x) - np.log(np.maximum(d, 1e-9))) / WS))).sum() for x in r]); C = np.array([s.inhalo((0., 0.), x) for x in r]); return Term(r, Mb, C, moments(R, s.zz, s.M, r), kb, s.a0, XB, RHOB).pull(Rt)[0]
    def run(s, r, Rt, kb):
        """energy slope and direct pull at the ring radii Rt"""
        w = wts(r); direct = np.zeros((len(Rt), NF)); tab = []; slope = np.zeros(len(Rt)); npk = np.zeros(len(r), int); off = np.zeros(len(r)); Dm = np.zeros(len(r)); h = .02; mu = 1e-4 * s.Mt; Z = {}
        def VP(p, x, i): Mb, C = s.inside(p, x), s.inhalo(p, x); pp, v = kb.beside(G * Mb / x ** 2 / s.a0, G * C / x ** 2 / s.a0); return float(pp) * s.a0, float(v) * s.a0 ** 2 * x * x / G
        for i, x in enumerate(r):
            s2 = x * x / F3; pk = s.peaks(s2); npk[i] = len(pk)
            if not pk: continue
            q = np.array([a for a, _ in pk]); D = np.array([b for _, b in pk]); Dm[i] = D.max(); off[i] = np.hypot(*q[np.argmax(D)]); vp = [VP(a, x, i) for a, _ in pk]
            for (a, d), (pp, v) in zip(pk, vp):                                # direct: ball r counts for a speck at distance below r; pull = D P at r = distance, so sum -d/dr is taken as a surface term
                ux, uy = Rt[:, None] * np.cos(PH)[None] - a[0], Rt[:, None] * np.sin(PH)[None] - a[1]; dist = np.sqrt(ux * ux + uy * uy); k = np.exp(-.5 * ((np.log(dist) - math.log(x)) / .06) ** 2) / (.06 * math.sqrt(2 * math.pi)); direct += w[i] / x * k * d * pp * (ux * np.cos(PH)[None] + uy * np.sin(PH)[None]) / np.maximum(dist, 1e-9)
            for j, R in enumerate(Rt):
                if R > 6 * math.sqrt(s2) + np.hypot(*q.T).max(): continue
                E = []
                for sg in (1, -1): k2 = s.peaks(s2, q, (R * (1 + sg * h), mu), 12); E.append(-sum(d * (VP(a, x, i)[1]) for a, d in k2))
                slope[j] += w[i] * (E[0] - E[1]) / (2 * h * R * mu)
        return direct.mean(1), slope, npk, off, Dm
if __name__ == "__main__":
    GG = Q8.load_sparc(); nm = [q["name"] for q in GG]; kb = kernels()[0]; c = []
    for q in GG:
        y = np.sign(q["Vgas"]) * q["Vgas"] ** 2
        if len(q["R"]) >= 12 and 1.33 * q["meta"]["MHI"] > .5 * q["meta"]["L36"] and y.min() < 0: c.append((float(y.min() / np.abs(y).max()), q["name"]))
    c.sort(); hol = [b for _, b in c[:2]]; P("BRC2 real three-dimensional discs. T1 as in the main member; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); P("Gas-rich galaxies with a central gas hole, deepest first: " + ", ".join(f"{b} ({a:+.2f})" for a, b in c[:5]) + f"; the first two are used"); f0 = sys.argv[1] if len(sys.argv) > 1 else "canonical"; ALLD = {}
    P("Added after grade.out, because those holes are shallow: UGC00634 and NGC3992, whose blurred centre is no peak up to the largest ball radii among discs of low and high mass"); 
    for name in hol + ["NGC3198", "NGC2403", "DDO154", "UGC00634", "NGC3992"]:
        q = GG[nm.index(name)]; b = pickle.load(open(os.path.join(SC, f"b{nm.index(name):03d}.pkl"), "rb"))["base"]; idx = np.unique(np.linspace(0, len(q["R"]) - 1, 6).round().astype(int)); Rt = np.asarray(q["R"], float)[idx]; r = rgrid(max(.25 * Rt[0], .1), 20 * q["R"][-1], .08)
        for cold in (True, False):
            fm = pulls(b, .6, f0, cold=cold); base = (fm["N"] + fm["c"])[idx]; form = fm["T1"][idx]; res = {}; Bc = Body(q, .6, None, f0, cold); fc = Bc.formula(r, Rt, kb)
            for pat in (None, 2, 1): B = Body(q, .6, pat, f0, cold); d, s, npk, off, Dm = B.run(r, Rt, kb); res[pat] = d + s; res[(pat, "i")] = (npk, off, Dm)
            dx = lambda a, b_: np.log10(np.maximum(base + a, 1e-9) / np.maximum(base + b_, 1e-9)); P(f"\n{name}, {f0}, {'beside a halo' if cold else 'no halo'}; radii " + " ".join(f"{v:.1f}" for v in Rt) + " kpc"); P("   added pull, formula (one centre, full cells): " + " ".join(f"{v:.0f}" for v in form) + " (km/s)^2/kpc; Newton" + (" and halo" if cold else "") + ": " + " ".join(f"{v:.0f}" for v in base))
            P("   the same formula on this program's 60 rings: " + " ".join(f"{v:.0f}" for v in fc) + "; dex: " + " ".join(f"{v:+.3f}" for v in dx(fc, form)))
            ALLD.setdefault((cold, "code"), []).append(np.abs(dx(res[None], fc))); ALLD.setdefault((cold, "two-armed against round"), []).append(np.abs(dx(res[2], res[None]))); ALLD.setdefault((cold, "lopsided against round"), []).append(np.abs(dx(res[1], res[None])))
            for pat, l in ((None, "round disc"), (2, "two-armed 20 per cent"), (1, "lopsided 20 per cent")):
                e = dx(res[pat], form); n_, o_, D_ = res[(pat, "i")]; ALLD.setdefault((cold, pat), []).append(np.abs(e)); P(f"   3D, {l:<22}: " + " ".join(f"{v:.0f}" for v in res[pat]) + "; whole pull against the formula, dex: " + " ".join(f"{v:+.3f}" for v in e) + f"; more than one peak at {int((n_ > 1).sum())}, none at {int((n_ == 0).sum())} of {len(r)} ball sizes; strongest peak off centre by up to {o_.max():.2f} kpc")
    P(f"\nAll seven, {f0}, |dex| of the whole pull against the one-centre formula (lines 0.02 median, 0.05 at 95 per cent)")
    for (cold, pat), v in ALLD.items(): v = np.concatenate(v); P(f"   {'halo' if cold else 'no halo':<8} { {None: 'round disc against the formula', 2: 'two-armed against the formula', 1: 'lopsided against the formula', 'code': 'the two programs on the same rings'}.get(pat, pat):<36} median {np.median(v):.4f}, 95 per cent {np.percentile(v, 95):.4f}, largest {v.max():.3f} -> {'SAFE' if np.median(v) <= .02 and np.percentile(v, 95) <= .05 else 'UNSAFE'}")
    open(os.path.join(HERE, f"disc3d_{f0}.out"), "w").write("\n".join(LOG) + "\n")
