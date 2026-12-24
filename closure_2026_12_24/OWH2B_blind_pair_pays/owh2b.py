"""OWH2B: two halos on one centre get the energy of their merger; the pair pays for going over (PLAN.md). python3 -W ignore -B owh2b.py check | run N main|heavy|light | grade. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, time, ctypes as C, subprocess, numpy as np; sys.dont_write_bytecode = True; from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE + "/../HOP1B_blind_own_push"); import hop1b_lib as B; Q, TU, T0 = B.Q, B.TU, B.T0; BIG = HERE + "/../../_external_data/owh2b"; os.makedirs(BIG + "/gal", exist_ok=True); SPLIT = 1 - 2 ** -.5
KS = B.KS + ["vs", "noover", "sm2", "tmax", "Rin", "two"]; SRC = HERE + "/owh2b_gal.c"
class Par(C.Structure): _fields_ = [(k, C.c_double) for k in KS]
def lib(src, strict=False):
    so = BIG + "/%s%d%s.dylib" % (os.path.basename(src)[:-2], B.FINE, "s" if strict else "")
    if not os.path.exists(so) or os.path.getmtime(so) < os.path.getmtime(src): t = so + str(os.getpid()); subprocess.check_call(["clang", "-O3"] + (["-ffp-contract=off"] if strict else ["-ffast-math", "-mcpu=native"]) + ["-DFINE=%d" % B.FINE, "-shared", "-fPIC", "-o", t, src, "-lm"]); os.replace(t, so)
    X = C.CDLL(so)
    for k in ("start", "run", "books", "depths", "box"): getattr(X, k).argtypes = [C.POINTER(Par) if hasattr(getattr(a, "_type_", None), "_fields_") else a for a in getattr(OLD, k).argtypes]
    X.run.restype = C.c_long; return X
OLD = B.X_; X = lib(SRC); num = lambda k: C.c_double.in_dll(B.X_, k).value; FLAT = lambda f, M: (Q.G * M * Q.A0[f]) ** .25
class Late(Exception): pass
def books(o): e = np.zeros(4); B.X_.books(C.byref(o.p), o.t, len(o.m), o.R, o.v, o.m, o.mk, o.L2, o.W, e); return e
def merge(o, Rin, rs, share=.5, energy=1.):
    """the marks are laid by lot and the calm charge inside Rin gets the energy of the merger; everything told in the returned dictionary"""
    p = o.p; s2 = p.soft ** 2; I = (o.R < Rin) & ((o.mk == 1) | (o.mk == 3)); m, R, v = o.m[I], o.R[I], o.v[I]; b = R * R + s2; t = np.sqrt(np.maximum(o.L2[I], 0) / b); k = np.argsort(R); q = np.empty(len(R)); q[k] = np.cumsum(m[k]) - .5 * m[k]
    x = (o.t - p.tc) / p.dt + .5; w = 1. if not p.expand else 0. if x <= 0 else 1. if x >= 1 else .5 * (1 - np.cos(np.pi * x)); ride = (1 - w) / p.ratio if p.ratio > 0 else 0
    K = .5 * (m * (v * v + t * t)).sum(); g = -p.G * (m * q / np.sqrt(b)).sum(); gb = -p.G * w * p.Mb * (m / (R + p.ah)).sum() + g * ride; u1 = books(o)[2]; e0 = K + g + gb + u1
    if share: s_ = rs.random(len(o.m)) < share; o.mk[s_ & (o.mk == 1)] = 3; p.sm, p.sm2 = 1 - share, share; p.two = 1.
    np.ctypeslib.as_array((C.c_int * 80000).in_dll(B.X_, "seen"))[:len(o.m)][o.R < Rin] = 1  # inside at the merger: no latecomers
    e1 = books(o); drop = u1 - e1[2]; dE = SPLIT * abs(e0) * energy + drop * (energy > 0); sg = 0.
    if dE > 0:
        a = rs.standard_normal((3, len(m))); c2, c1 = .5 * (m * (a ** 2).sum(0)).sum(), (m * (a[0] * v + a[1] * t)).sum(); sg = (-c1 + np.sqrt(c1 * c1 + 4 * c2 * dE)) / (2 * c2); o.v[I] = v + sg * a[0]; o.L2[I] = b * ((t + sg * a[1]) ** 2 + (sg * a[2]) ** 2); o.tr[I] = 1
    e2 = books(o); return dict(motion=K, own=g, ordinary=gb, field=u1, binding=e0, drop=drop, meant=dE, got=float(e2.sum() - e1.sum()), sigma=float(sg), purse=float((m * o.W[I]).sum()))
def galaxy(f, M, Xc, i, share=.5, energy=1., part=1 / 6., tm=7., tmax=900., seed=1, late=True, **k):
    w = time.time(); R = Q.edge(M, f, .08); o = B.halo(f, M, Xc, i, s=0., seed=seed, vs=part * FLAT(f, M), tmax=tmax, Rin=R if late else 0., **k); rr = np.unique(np.concatenate([np.geomspace(2., R, 40), [R / 4, R / 2]])); te = T0 - 1. / TU; tk = []; k2 = (rr <= R / 2 * 1.001) | (rr == rr[-1]); lw = Q.A0[f] * Q.law(Q.gb(M, rr) / Q.A0[f]); rs = np.random.default_rng(500 + seed)
    def go(t):
        B.go(o, t)
        if num("dead"): raise Late
    def note():
        d = np.log10(B.pull(o, rr) / lw); j = int(np.argmax(np.abs(np.where(k2, d, 0)))); tk.append([round(o.t * TU, 2)] + [float("%.4g" % x) for x in ([o.m[q & (o.mk == j_)].sum() / max(o.m[q].sum(), 1) for q in (o.R < R / 2, o.R < R) for j_ in (1, 3, 2)] + [d[j], rr[j]])])
    out = dict(foot=f, M=M, X=Xc, i=i, R=R, rr=rr.tolist())
    try:
        for t in np.unique(np.append(np.arange(1., te * TU, 1.), te * TU)) / TU:
            go(t); note()
            if abs(t * TU - tm) < 1e-9 and (share or energy): out["merger"] = merge(o, R, rs, share, energy); note()
        G = [B.pull(o, rr)]
        for t in np.linspace(te, T0, 26)[1:]: go(t); G.append(B.pull(o, rr))
        note(); d = np.log10(np.mean(G, 0) / lw); j = int(np.argmax(np.abs(np.where(k2, d, 0)))); out.update(on=bool((np.abs(d[k2]) <= .1).all()), worst=float(d[j]), at=float(rr[j]), d=d.tolist(), edge=float(d[-1]), half=float(d[np.argmin(abs(rr - R / 2))]), late=False)
    except Late: out.update(on=False, late=True, stopped=num("dead") * TU, worst=float("nan"), at=0., half=float("nan"), edge=float("nan"))
    out.update(track=tk, sec=time.time() - w, warm=float((o.m * o.W)[o.R < R].sum()), **{a: num(a) for a in "nover paid nslow nlate given nbrk ntouch nstep minw".split()}); return out
SET = dict(vote={}, one=dict(share=0.), seed2=dict(seed=2), many=dict(n1=16000), fine=dict(cdt=.1), seed3=dict(seed=3)); HX = [(x, i) for i in (1, 4, 2, 5) for x in (20., 34.)]; path = lambda a: BIG + "/gal/%s_%s_%g_%g_%d.json" % a
def job(a):
    if os.path.exists(path(a)): return a, None
    r = galaxy(*a[1:], **SET[a[0]]); q = path(a) + ".tmp"; json.dump(r, open(q, "w")); os.replace(q, path(a)); return a, r
def tell(r): z = r["track"][-1]; return ("stopped by the 15 minutes at %.1f Gyr" % r["stopped"] if r["late"] else "%s %+.3f at %.0f, R/2 %+.3f, R %+.3f" % ("on" if r["on"] else "OFF", r["worst"], r["at"], r["half"], r["edge"])) + "; inside R/2 marks %.3f %.3f free %.3f; inside R %.3f %.3f free %.3f; %.0f s" % (*z[1:7], r["sec"])
def ball(f, share=.5, n=6000, T=12., tm=3., **k):
    """a lone ball at rest in its own field; at tm the marks and the energy"""
    rs = np.random.default_rng(1); o = B.S(); Mt = 1e12; o.m = np.full(n, Mt / n); o.R = 250 * ((np.arange(n) + .5) / n) ** (1 / 3); sg = np.sqrt(.12 * Q.G * Mt / 250); o.v = sg * rs.standard_normal(n); o.L2 = o.R ** 2 * sg ** 2 * (rs.standard_normal(n) ** 2 + rs.standard_normal(n) ** 2); o.mk = np.ones(n, np.int32); o.W = np.zeros(n); o.tr = np.ones(n, np.int32); o.t = 0.; o.p = B.par(f, vs=FLAT(f, 5e10) / 6, **k); B.X_.start(1); E = [books(o)]; J = None
    for j in range(1, int(T * 4) + 1):
        B.go(o, j * .25 / TU)
        if abs(j * .25 - tm) < 1e-9: a = books(o); J = merge(o, 1e9, rs, share); E.append(a); cut = len(E)
        E.append(books(o))
    E = np.array(E); t = E.sum(1); s = max(np.abs(t[:cut] - t[0]).max(), np.abs(t[cut:] - t[cut]).max()); return dict(f=f, stray=float(s / E[:, 2].max()), strayb=float(s / abs(J["binding"])), jump=J["got"] / J["meant"] - 1, bind=J["binding"], meant=J["meant"], drop=J["drop"], sigma=J["sigma"], over=num("nover") / Mt, slow=num("nslow") / Mt, least=num("minw"), first=float((o.mk == 1).mean()), free=float((o.mk == 2).mean()), warm=E[-1, 3] / E[:, 2].max())
B.Par, B.X_ = Par, X; H3 = HERE + "/../HOP3B_blind_two_halos/hop3b_gal.c"
def ck(a):
    k, f = a
    if k in "nh": B.X_ = lib(H3 if k == "h" else SRC, True); r = galaxy_plain(f); return a, r
    return a, ball(f) if k == "ball" else galaxy(f, 1e11, 20., 1, noover=1.)
def galaxy_plain(f):
    global num; o = B.halo(f, 1e11, 20., 1, s=0.); B.go(o, T0); return o.R.copy(), o.v.copy(), o.L2.copy(), o.W.copy(), num("ntouch"), num("nstep")
if __name__ == "__main__":
    a = sys.argv[1:]; L = []
    if a[0] == "check":
        ok = True; lib(H3, True); lib(SRC, True)
        with Pool(int(a[1]), maxtasksperchild=1) as p: Z = dict(p.map(ck, [(k, f) for k in ("n", "h", "ball", "sab") for f in Q.A0], chunksize=1))
        for f in Q.A0:
            n, h = Z["n", f], Z["h", f]; e = all((x == y).all() for x, y in zip(n[:4], h[:4])) and n[4:] == h[4:]; b = Z["ball", f]; s = Z["sab", f]; g = b["stray"] < .01 and b["least"] >= 0 and abs(b["jump"]) < 1e-3
            L += ["%s(1) no second mark, no energy, 1e11 Msun, X 20, history 1, %s: every shell where HOP3B's program without its clause puts it, to the last digit; touches %d and %d, steps %d and %d" % ("pass  " if e else "FAIL  ", f, n[4], h[4], n[5], h[5]), "%s(2) lone ball, two marks and the energy at 3 Gyr, %s: books stray by %.5f of the field's energy, %.5f of the binding; energy got over energy meant less one %.1e; meant %.3f of the binding, of it %.3f from the split; motion added %.0f km/s each way; lowest purse %.1e; gone over in touches %.2f, slow %.2f of the charge; at the end %.3f first, %.3f free" % ("pass  " if g else "FAIL  ", f, b["stray"], b["strayb"], b["jump"], b["meant"] / abs(b["bind"]), b["drop"] / abs(b["bind"]), b["sigma"], b["least"], b["over"], b["slow"], b["first"], b["free"]), "%s(3) sabotage, nobody may go over, %s: %s; %s" % ("pass  " if not s["on"] else "FAIL  ", f, tell(s), "refused" if not s["on"] else "NOT REFUSED")]; ok &= e and g and not s["on"]
        L.append("ALL PASS" if ok else "FAULT"); print("\n".join(L)); open(HERE + "/owh2b_known.out", "w").write("\n".join(L) + "\n"); sys.exit(0 if ok else 1)
    if a[0] == "run":
        J = [(t, f, M, x, i) for g in a[2:] for (x, i) in HX for t, M in dict(main=[("vote", 1e10), ("vote", 1e11), ("one", 1e10), ("one", 1e11)], heavy=[("vote", 3e11)], light=[("vote", 1e9)], seed2=[("seed2", 1e10), ("seed2", 1e11)], many=[("many", 1e10), ("many", 1e11)], fine=[("fine", 1e10), ("fine", 1e11)])[g] for f in Q.A0]
        with Pool(int(a[1])) as p:
            for b, r in p.imap_unordered(job, J):
                if r: print(*b, tell(r), flush=True)
