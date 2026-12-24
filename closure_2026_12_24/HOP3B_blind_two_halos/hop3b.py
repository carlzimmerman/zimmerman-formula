"""HOP3B: round galaxies whose calm charge is split between two pushes at 7 Gyr (HOP3 FROZEN_CRITERIA.md section 3). python3 -W ignore -B hop3b.py check | sabotage | run N | grade. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, time, ctypes as C, subprocess, numpy as np; sys.dont_write_bytecode = True; from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE + "/../HOP1B_blind_own_push"); import hop1b_lib as B; Q, TU, T0 = B.Q, B.TU, B.T0; BIG = HERE + "/../../_external_data/hop3b"; os.makedirs(BIG + "/gal", exist_ok=True)
c, so = HERE + "/hop3b_gal.c", BIG + "/gal%d.dylib" % B.FINE
if not os.path.exists(so) or os.path.getmtime(so) < os.path.getmtime(c): t_ = so + str(os.getpid()); subprocess.check_call(["clang", "-O3", "-ffast-math", "-mcpu=native", "-DFINE=%d" % B.FINE, "-shared", "-fPIC", "-o", t_, c, "-lm"]); os.replace(t_, so)
class Par(C.Structure): _fields_ = [(k, C.c_double) for k in B.KS + ["vs", "noover", "sm2", "tmax"]]
X = C.CDLL(so)
for k in ("start", "run", "books", "depths", "box"): getattr(X, k).argtypes = [C.POINTER(Par) if a is B.PP else a for a in getattr(B.X_, k).argtypes]
X.run.restype = C.c_long; num = lambda k: C.c_double.in_dll(X, k).value; FLAT = lambda f, M: (Q.G * M * Q.A0[f]) ** .25
class Late(Exception): pass
def galaxy(f, M, Xc, i, share=.5, part=1 / 6., tm=7., tmax=900., seed=1, rec=False, **k):
    """as HOP1B's galaxy(), one mark until tm; then a random share of all calm charge takes the second mark"""
    B.Par, B.X_ = Par, X; w = time.time(); o = B.halo(f, M, Xc, i, s=0., seed=seed, vs=part * FLAT(f, M), tmax=tmax, **k); R = Q.edge(M, f, .08); rr = np.unique(np.concatenate([np.geomspace(2., R, 40), [R / 4, R / 2]])); te = T0 - 1. / TU; tk = []; k2 = (rr <= R / 2 * 1.001) | (rr == rr[-1]); lw = Q.A0[f] * Q.law(Q.gb(M, rr) / Q.A0[f])
    def go(t):
        B.go(o, t)
        if num("dead"): raise Late
    def note():
        I = o.R < R; H = o.R < R / 2; d = np.log10(B.pull(o, rr) / lw); j = int(np.argmax(np.abs(np.where(k2, d, 0)))); tk.append([round(o.t * TU, 2)] + [float("%.4g" % x) for x in ([o.m[q & (o.mk == j_)].sum() / max(o.m[q].sum(), 1) for q in (H, I) for j_ in (1, 3, 2)] + [d[j], rr[j]])])
    out = dict(foot=f, M=M, X=Xc, i=i, R=R, rr=rr.tolist())
    try:
        for t in np.append(np.arange(1., te * TU, 1.) / TU, te):
            go(t); note()
            if share and abs(t * TU - tm) < 1e-9: s2 = np.random.default_rng(500 + seed).random(len(o.m)) < share; o.mk[s2 & (o.mk == 1)] = 3; o.p.sm, o.p.sm2 = 1 - share, share; note()
        G = [B.pull(o, rr)]
        for t in np.linspace(te, T0, 26)[1:]: go(t); G.append(B.pull(o, rr))
        note(); d = np.log10(np.mean(G, 0) / lw); j = int(np.argmax(np.abs(np.where(k2, d, 0)))); out.update(on=bool((np.abs(d[k2]) <= .1).all()), worst=float(d[j]), at=float(rr[j]), d=d.tolist(), edge=float(d[-1]), half=float(d[np.argmin(abs(rr - R / 2))]), late=False)
    except Late: out.update(on=False, late=True, stopped=num("dead") * TU, worst=float("nan"), at=0., half=float("nan"), edge=float("nan"))
    out.update(track=tk, over=num("nover"), paid=num("paid"), nbrk=num("nbrk"), touch=num("ntouch"), steps=num("nstep"), sec=time.time() - w); return out
MS = (1e10, 1e11, 3e11, 1e9); HX = [(x, i) for x in (20., 34.) for i in (1, 2, 4, 5)]; path = lambda a: BIG + "/gal/%s_%s_%g_%g_%d.json" % a
def job(a):
    if os.path.exists(path(a)): return a, None
    r = galaxy(*a[1:]); q = path(a) + ".tmp"; json.dump(r, open(q, "w")); os.replace(q, path(a)); return a, r
def tell(r): z = r["track"][-1]; return ("stopped by the 15 minutes at %.1f Gyr" % r["stopped"] if r["late"] else "%s %+.3f at %.0f, R/2 %+.3f, R %+.3f" % ("on" if r["on"] else "OFF", r["worst"], r["at"], r["half"], r["edge"])) + "; inside R/2 marks %.2f %.2f free %.2f; inside R %.2f %.2f free %.2f; %.0f s" % (*z[1:7], r["sec"])
def ball(f, cdt=.2, n=6000, T=12., noover=0.):
    rs = np.random.default_rng(1); Mt = 1e12; m = np.full(n, Mt / n); R = 250 * ((np.arange(n) + .5) / n) ** (1 / 3); sg = np.sqrt(.12 * Q.G * Mt / 250); v = sg * rs.standard_normal(n); L2 = R ** 2 * sg ** 2 * (rs.standard_normal(n) ** 2 + rs.standard_normal(n) ** 2); mk = np.where(rs.random(n) < .5, 1, 3).astype(np.int32); W = np.zeros(n); tr = np.ones(n, np.int32); B.Par = Par; p = B.par(f, cdt=cdt, noover=noover); X.start(1); E = []; o = np.zeros(4)
    for k in range(int(T * 4) + 1):
        if k: X.run(C.byref(p), (k - 1) * .25 / TU, k * .25 / TU, n, R, v, m, mk, L2, W, tr)
        X.books(C.byref(p), k * .25 / TU, n, R, v, m, mk, L2, W, o); E.append(o.copy())
    E = np.array(E); t = E.sum(1); return dict(f=f, stray=float(np.abs(t - t[0]).max() / max(E[:, 2].max(), E[:, 3].max())), strayfield=float(np.abs(t - t[0]).max() / E[:, 2].max()), over=num("nover") / Mt, first=float((mk == 1).mean()), least=num("minw"), paid=num("paid") / max(E[-1, 3], 1), free=float((mk == 2).mean()))
def ck(a):
    k, f = a
    return a, (ball(f) if k == "ball" else galaxy(f, 1e11, 20., 1, noover=1.))
if __name__ == "__main__":
    a = sys.argv[1:]; L = []
    if a[0] == "check":
        ok = True
        with Pool(2) as p: Z = dict(p.map(ck, [(k, f) for k in ("ball", "sab") for f in Q.A0], chunksize=1))
        for f in Q.A0:
            b = Z["ball", f]; s = Z["sab", f]; h = b["stray"] < .01 and b["least"] >= 0
            L += ["%s(2) lone ball of two marks, %s: books stray by %.4f of the largest field energy or warmth (%.4f of the field's alone); lowest purse %.1e; %.2f of the charge changed its mark, paid %.2f of the warmth left; at the end %.2f first, %.2f free" % ("pass  " if h else "FAIL  ", f, b["stray"], b["strayfield"], b["least"], b["over"], b["paid"], b["first"], b["free"]), "%s(3) and sabotage, going over switched off, %s: %s; %s" % ("pass  " if not s["on"] else "FAIL  ", f, tell(s), "refused" if not s["on"] else "NOT REFUSED")]; ok &= h and not s["on"]
        L.append("(1) is in hop3b_same.py"); L.append("ALL PASS" if ok else "FAULT"); print("\n".join(L)); open(HERE + "/hop3b_known.out", "w").write("\n".join(L) + "\n"); sys.exit(0 if ok else 1)
    if a[0] == "run":
        with Pool(int(a[1])) as p:
            for b, r in p.imap_unordered(job, [("vote", f, M, x, i) for M2 in (MS[:2], MS[2:]) for i in (1, 4, 2, 5) for x in (20., 34.) for M in M2 for f in Q.A0]):
                if r: print(*b, tell(r), flush=True)
