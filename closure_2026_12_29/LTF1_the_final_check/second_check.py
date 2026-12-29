#!/usr/bin/env python3
"""Checks C1 to C6 of RULES.md section 8 for second.py. python3 -B second_check.py [C1 ... C6]; writes second_check.out"""
import sys, os
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from second import *
OUT = []
def say(c, ok, t): OUT.append(f"{'PASS' if ok else 'FAIL'} {c} {t}"); print(OUT[-1], flush=True)
sp3 = lambda s, *k: [s.sp[i] for i in k]

def c1():
    from scipy.optimize import brentq
    from scipy.integrate import quad
    L = lib(); e = 0
    Ei = lambda D: 0 if D <= D0 else min((D-D0)/EPS, brentq(lambda q: q/(1+q)+EPS*q-D, 0, 1e5))
    for D in (.07415, .0745, .1, .5, .95, 1.1): e = max(e, abs(L.fE(D)/Ei(D)-1), abs(L.fU(D)/quad(Ei, D0, D, points=[D0+EPS*E1], epsabs=1e-13, limit=200)[0]-1))
    say("C1a", e < 1e-5, f"E and U against root finder and quadrature: {e:.1e} (line 1e-5)")
    def mk(g):
        s = Sim("P", "3e10", "round500", 80000, 1, grid=g); i = np.flatnonzero(np.random.default_rng(5).random(s.n) < .3); s.st[i[i >= s.ns]] = 2; return s
    def F(s): s.force(2); return sum(list(s.L.Eout)[1:])
    s, f = mk({}), mk(dict(lm=10, ns=256, nth=28)); X = s.x.copy(); y = X-s.cen; r = np.linalg.norm(y, axis=1)[:, None]
    # single bits: exact slope of the program's own F and gravity
    s.force(2); ap = s.acc.copy(); s.force(1); ag = s.acc.copy(); err = []
    for i in list(range(s.ns, s.n, 6007))+[5, 900]:
        c = int(np.argmax(abs(ap[i]) if s.st[i] else abs(ag[i])))
        for p, a in ((2, ap), (1, ag)):
            if a[i, c] == 0: continue
            v = []
            for q in (1, -1):
                s.x[i, c] = X[i, c]+q*2e-3*max(r[i, 0], 1); s.force(p); R = np.linalg.norm(s.x[i])
                v.append(sum(list(s.L.Eout)[1:]) if p == 2 else s.L.Eout[0]+s.m[i]*np.interp(np.log(R), s.L.lR, s.L.tb[11]))
            err.append(abs(-(v[0]-v[1])/(4e-3*max(r[i, 0], 1))/s.m[i]-a[i, c])/np.linalg.norm(a[i])); s.x[i] = X[i]
    say("C1b", np.max(err) < .01, f"single bits, numeric slope of own F and own gravity, {len(err)} tries: median {np.median(err):.1e}, worst {np.max(err):.1e} of the pull (line 1e-2)")
    w = []
    for nm, z in (("inner stretch", y*np.exp(-(r/10)**2)), ("middle stretch", y*np.exp(-(r/40)**2)), ("whole stretch", y), ("shift", np.exp(-(r/30)**2)*[10, 0, 0]), ("squeeze", y*[1, -1, 0]*np.exp(-(r/40)**2))):
        for k in (1, 2):
            zz = z*(s.st == k)[:, None]; v = []
            for q in (1, -1): f.x = X+q*2e-3*zz; v.append(F(f))
            sl = -(v[0]-v[1])/4e-3; p = (s.m[:, None]*ap*zz).sum()
            n = np.sqrt((s.m[:, None]*ap**2*(s.st == k)[:, None]).sum()*(s.m[:, None]*zz**2).sum())
            w.append((abs(p-sl)/n, abs(p/sl-1), f"{nm} {'GC'[k-1]}"))
    b = max(w); say("C1c", b[0] < .01, f"bodies moved as a whole, slope of F on a finer grid (l 10, 256 shells, 28x56 angles), ten moves of G and C: worst {b[0]:.4f} ({b[2]}) of rms push x rms move (line 0.01)")
    for c, l, k in (("C1d", "stretches", [q for q in w if "stretch" in q[2]]), ("C1e", "shifts and squeezes, small sums of large parts that cancel", [q for q in w if "stretch" not in q[2]])):
        say(c, all(q[1] < .01 for q in k), f"same, as plain ratio, {l}: "+", ".join(f"{q[2]} {q[1]:.4f}" for q in k)+" (line 0.01)")
    s = Sim("P", "3e10", "alone", 20000, 2); s.force(1); i = np.arange(0, s.n, 40); d = s.x[None]-s.x[i, None]; q = (d*s.m[None, :, None]*((d*d).sum(2)+SOFT**2)[..., None]**-1.5).sum(1)*G
    rr = np.linalg.norm(s.x[i], axis=1); u = s.x[i]/rr[:, None]; k = (rr > 1) & (rr < 60)
    e = ((s.acc[i]*u).sum(1)/(q*u).sum(1)-1)[k]; say("C1f", abs(np.median(e)) < .01, f"gravity along r against direct sum: median {np.median(e):+.4f} (line 0.01), scatter {np.std(e):.3f} from single bits")

def c2():
    s = Sim("P", "3e10", "alone", 100000, 3); n = s.n; rng = np.random.default_rng(1); s.st[s.ns:] = 3; s.m[:] = 1e-9*s.m   # test bits in the field of one heavy body
    i0 = np.arange(100); s.m[i0] = 1e11/100; a = 5.
    r = np.exp(rng.uniform(np.log(1), np.log(300), n)); u = rng.normal(size=(n, 3)); u /= np.linalg.norm(u, axis=1)[:, None]; s.x = u*r[:, None]; w = rng.normal(size=(n, 3)); w /= np.linalg.norm(w, axis=1)[:, None]
    q = np.sqrt((np.arange(100)+.5)/100); s.x[i0] = u[i0]*(a*q/(1-q))[:, None]; sr = np.sort(np.linalg.norm(s.x[i0], axis=1))
    phi = -G*1e9*(1/np.sqrt(np.maximum(r[:, None], sr)**2+SOFT**2)).sum(1); sgn = np.where(rng.random(n) < .5, .97, 1.03)
    s.v = w*(np.sqrt(-2*phi)*sgn)[:, None]; s.v[i0] = 0; s.cen[:] = 0; s.vc[:] = 0; s.spheres(); k = np.arange(n) >= 100
    say("C2a", np.mean((s.held == (sgn < 1))[k]) > .99, f"held, {k.sum()} bits at 0.97 and 1.03 of escape: {np.mean((s.held == (sgn < 1))[k]):.4f} told right (line 0.99)")
    s = Sim("P", "3e10", "alone", 20000, 3); j = np.arange(s.n-4000, s.n); s.x[j] = [20, 0, 0]+np.random.default_rng(2).normal(size=(4000, 3)); s.v[j] = [1000, 0, 0]; s.st[j] = 3; s.spheres()
    say("C2b", s.held[j].sum() == 0 and s.held[:-4000].mean() > .97, f"clump of 4000 bits at 1000 km/s: {s.held[j].sum()} held; of the rest {s.held[:-4000].mean():.4f} held")

def c3():
    """meetings against a second, plain python reading of section 4"""
    rng = np.random.default_rng(7); s = Sim("P", "3e10", "round500", 40000, 4); L, tb = s.L, s.L.tb; N = s.N; at = lambda k, R: np.interp(np.log(R), L.lR, tb[k])
    def body(setP, R0):
        st = rng.choice([1, 2, 3], N, p=[.4, .3, .3]).astype(np.int8); v = rng.normal(size=(N, 3))*rng.choice([20, 120, 350], N)[:, None]
        d = dict(v=v, hg=rng.uniform(-2e4, 3e4, N), yg=rng.uniform(0, 5e4, N), hc=rng.uniform(-2e4, 3e4, N), yc=rng.uniform(0, 5e4, N), vg=np.full(N, 300.), vr=np.full(N, 900.), vc=np.zeros(3), R=np.full(N, R0), st=st, held=(rng.random(N) < .5).astype(np.int8), fresh=np.zeros(N, np.int8))
        return d, Ctx(*[P_(d[k]) for k in "v hg yg hc yc vg vr vc R st held fresh".split()], int(setP), .7, .6)
    H = lambda d, i, k: d["hg" if k == 1 else "hc"][i]
    Y = lambda d, i: d["yg" if d["st"][i] == 1 else "yc"][i]
    may = lambda d, i, k: bool(d["held"][i]) == (k == 1)
    slow = lambda d, i: np.linalg.norm(d["v"][i]) <= (d["vg"][i] if d["st"][i] == 1 else d["vr"][i])/6
    def own(d, i, j, P):
        a, b = d["st"][i], d["st"][j]; w = np.linalg.norm(d["v"][i]-d["v"][j]); no = (a, b, None)
        if a == b == 3: return no
        if 3 in (a, b):
            x, k = (i, b) if a == 3 else (j, a); q = (.85*w)**2-4*max(H(d, x, k), 0)
            return (k, k, q**.5) if w < 375 and may(d, x, k) and q >= 0 else no
        ra, rb = slow(d, i), slow(d, j)
        if w < 750:
            if a != b and (ra or rb) or P and w*w < .2*(Y(d, i)+Y(d, j))/2: return no
            if a != b:
                fa, fb = H(d, i, a)-H(d, i, b), H(d, j, b)-H(d, j, a)
                if fa >= fb and fa > 0 and may(d, i, b): return b, b, .85*w
                if fb > fa and fb > 0 and may(d, j, a): return a, a, .85*w
            return a, b, .85*w
        c = (not ra)*max(-H(d, i, a), 0)+(not rb)*max(-H(d, j, b), 0)
        return no if ra and rb or w*w/4 < c else (a if ra else 3, b if rb else 3, (w*w-4*c)**.5)
    def cl(d, i, P, R):
        a = d["st"][i]; fl, fs = at(8, R), at(9, R); z = rng.random(); k = "L" if z < fl else "C" if z < fl+fs else "O" if z < fl+fs+.18*.7 else "X"
        u = rng.normal(size=3)*at(6, R)*(1.25 if k == "L" else 1); w = np.linalg.norm(d["v"][i]-u); no = (a, None, w)
        if a == 3:
            t = 1 if d["held"][i] else 2; q = (.85*w)**2-4*max(H(d, i, t), 0)
            return (t, q**.5, w) if w < 375 and (k == "L" or k == "C" and t == 2) and q >= 0 else no
        if k == "X": return (a, .85*w, w) if w < 375 else no
        mb = not slow(d, i); mp = {"L": True, "C": np.linalg.norm(u) > 150, "O": rng.random() < .6}[k]
        if w < 750:
            if not (k == "L" or k == "C" and a == 2 or mb and mp) or P and w*w < .1*(Y(d, i)+(Y(d, i) if k == "O" else at(4, R))): return no
            return (2 if a == 1 and k == "C" and H(d, i, 2) < H(d, i, 1) and not d["held"][i] else a), .85*w, w
        h = max(-H(d, i, a), 0); c = {"L": h, "C": 1e99 if mp else h, "O": h*(1+mp)}[k]
        return (3, (w*w-4*c)**.5, w) if mb and w*w/4 >= c else no
    x = rng.random((N, 3))*30; s.m[-1] = 5e6; s.tree(np.vstack([x])); rt = 5e6*N/27000
    d, C = body(True, 500.); p = d["v"].sum(0); c = np.zeros(4, np.int64); inn = np.all((x > 3) & (x < 27), axis=1); s.rho[:] = np.where(inn, s.rho, s.rho); tot = 0
    for _ in range(20): L.meet(N, ctypes.byref(C), P_(s.nb), P_(s.rho), cd(.004*GYR), P_(c))
    o = c[0]*2/N/20; ex = np.mean(1-np.exp(-KM*s.rho*.004*GYR)); hom = 1-np.exp(-KM*rt*.004*GYR); cr = 1-np.exp(-KM*at(7, 500.)*.004*GYR)
    say("C3a", abs(o/ex-1) < .03 and abs(c[2]/N/20/cr-1) < .03, f"share of bits that meet in 4 Myr: own {o:.4f}, odds {ex:.4f}, ratio {o/ex:.3f} (even density gives {hom:.4f}); cluster at 500: {c[2]/N/20:.5f}, odds {cr:.5f}, ratio {c[2]/N/20/cr:.3f} (line 3 per cent)")
    # outcomes: far apart pairs, every bit has one partner and meets for certain
    wo, txt = 0, []
    for P in (True, False):
        A, Bb = np.zeros(8), np.zeros(8); mom = en = 0.
        for rep in range(12):
            d, C = body(P, 150.); v0, s0 = d["v"].copy(), d["st"].copy(); nb = np.repeat(np.arange(N)^1, 16).astype(np.int32); big = np.full(N, 1e12); L_cl = ctypes.c_int
            q = [own(d, i, i+1, P) for i in range(0, N, 2)] if rep < 4 else None
            sv = s.L.tb[7].copy(); s.L.tb[7] = 0; L.meet(N, ctypes.byref(C), P_(nb), P_(big), cd(1.), P_(c)); s.L.tb[7] = sv
            i = np.arange(0, N, 2); w1 = np.linalg.norm(d["v"][i]-d["v"][i+1], axis=1); w0 = np.linalg.norm(v0[i]-v0[i+1], axis=1); s1 = d["st"]
            mom = max(mom, abs(d["v"].sum(0)-v0.sum(0)).max()/abs(v0).sum())
            if q:
                ref = np.array([[a, b, w0[k] if w is None else w] for k, (a, b, w) in enumerate(q)]); bad = (ref[:, 0] != s1[i]) | (ref[:, 1] != s1[i+1]) | (abs(ref[:, 2]-w1) > 1e-6*(1+w1)); wo += bad.sum()
                h = lambda z, k: np.where(z == 1, d["hg"][k], np.where(z == 2, d["hc"][k], 0)); heal = ((s0[i] == 3) ^ (s0[i+1] == 3)) & (s1[i] < 3) & (s1[i+1] < 3); brk = (w0 >= 750) & ((s1[i] == 3) | (s1[i+1] == 3)) & (s0[i] < 3) & (s0[i+1] < 3)
                xb = np.where(s0[i] == 3, i, i+1); cost = np.where(heal, np.maximum(h(s1[xb], xb), 0), 0); co2 = sum(np.where((s0[k] < 3) & (s1[k] == 3), np.maximum(-h(s0[k], k), 0), 0) for k in (i, i+1))
                bal = ((d["v"]**2).sum(1)-(v0**2).sum(1)); bal = .5*(bal[i]+bal[i+1])+np.where(heal, .2775*w0**2/4+cost, co2); en = max(en, np.max(abs(bal[heal | brk])/w0[heal | brk]**2))
        txt.append((mom, en))
    say("C3b", wo == 0, f"own meetings, 160000 pairs of both sets against a plain python reading of the rules: {wo} differ")
    say("C3c", max(t[1] for t in txt) < 1e-9, f"motion + height + lost warmth in healing and breaking: worst {max(t[1] for t in txt):.1e} of w^2 (line 1e-9)")
    say("C3d", max(t[0] for t in txt) < 1e-12, f"momentum in own meetings: {max(t[0] for t in txt):.1e} (line 1e-12)")
    worst, wn = 0, ""; sv, s6 = tb[7].copy(), tb[6].copy(); few = 0.
    for P in (True, False):
        for R, f6 in ((150., 1.), (600., .25)):
            c1_, c2_ = np.zeros(7), np.zeros(7)
            for rep in range(60):
                d, C = body(P, R); s0 = d["st"].copy(); v0 = d["v"].copy(); tb[7] = 1e12; tb[6] = s6*f6
                if rep < 30:
                    for i in range(N):
                        t, w1, w = cl(d, i, P, R); c2_ += [w1 is not None, a_ := s0[i] == 3 and t == 1, s0[i] == 3 and t == 2, s0[i] == 1 and t == 2, s0[i] < 3 and t == 3, w1 is not None and t == 1, w1 is not None and t == 2]
                L.meet(N, ctypes.byref(C), None, None, cd(1.), P_(c)); tb[7], tb[6] = sv, s6; s1 = d["st"]; ch = np.any(d["v"] != v0, axis=1) | (s1 != s0)
                c1_ += [ch.sum(), ((s0 == 3) & (s1 == 1)).sum(), ((s0 == 3) & (s1 == 2)).sum(), ((s0 == 1) & (s1 == 2)).sum(), ((s0 < 3) & (s1 == 3)).sum(), (ch & (s1 == 1)).sum(), (ch & (s1 == 2)).sum()]
            for a, b, nm in zip(c1_/2, c2_, ("changed", "X to G", "X to C", "G to C", "broken", "G after", "C after")):
                if b >= 1e4 and abs(a/b-1) > worst: worst, wn = abs(a/b-1), f"{nm}, set {'P' if P else 'J'}, R {R:.0f}, {b:.0f} drawn"
                if b < 1e4: few = max(few, abs(a-b)/np.sqrt(2*max(b, 1)))
    say("C3e", worst < .03 and few < 4, f"cluster meetings, seven outcomes, both sets, R 150, and 600 with the random speed cut to a quarter so that all outcomes occur: worst {worst:.4f} ({wn}) (line 0.03); outcomes drawn under 10000 times: worst {few:.1f} standard errors (line 4)")

def c4():
    s = Sim("J", "3e10", "alone", 20000, 5); L = s.L; rng = np.random.default_rng(3); i, nb, h2, vw = s.j; M = rng.normal(size=(s.n, 3, 3))*.25+np.eye(3); h0 = np.einsum("nij,nkj->nik", M, M).reshape(-1, 9).copy()
    def call(v, dt, h): a = np.zeros_like(s.x); g = np.zeros(2); return L.shape(s.nj, P_(i), P_(nb), P_(h2), P_(vw), P_(s.x), P_(v), P_(s.cen), P_(h), cd(dt), cd(s.m[-1]), P_(a), P_(g)), a, g[0]
    call(s.v*0, 0, h0); _, a, g = call(s.v*0, 0, h0); r = np.linalg.norm(s.x, axis=1)[:, None]; w = []
    for z in (s.x*np.exp(-r/20), np.c_[s.x[:, 1], 0*r, 0*r]*np.exp(-r/30), rng.normal(size=s.x.shape)*3, np.sin(s.x/7+[0, 1, 2])*9):
        e = [call(z, q, h0.copy())[0] for q in (1e-4, -1e-4)]; p = s.m[-1]*(a*z).sum(); w.append(abs(-(e[0]-e[1])/2e-4/p-1))
    say("C4a", max(w) < 1e-3, f"shape force against slope of the shape energy, four flows: worst {max(w):.1e} (line 1e-3), middle direction held")
    p = abs(a.sum(0)).max()/abs(a).sum(); say("C4b", p < 1e-12, f"momentum: {p:.1e} (line 1e-12)")
    E0 = call(s.v*0, 0, h0)[0]; X = s.x.copy(); h = h0.copy(); om = np.array([.3, -.5, .8]); K = np.array([[0, -om[2], om[1]], [om[2], 0, -om[0]], [-om[1], om[0], 0]])
    from scipy.linalg import expm
    k = 400
    for q in range(k): s.x = X@expm(K*(q+1)/k).T; e = call(s.x@K.T, 1/k, h)[0]
    s.x = X; f = np.tile(np.eye(3).ravel(), (s.n, 1)); sc = np.sum(vw); f0 = call(s.x@K.T, .001, f)[0]
    say("C4c", abs(e/E0-1) < 1e-3 and f0/sc < 1e-6, f"turned as a whole by one radian: worn shapes change by {e/E0-1:+.1e} (line 1e-3), fresh ones gain {f0/sc:.1e} of volume x W")

def c5():
    for S, orb, ri in (("P", "round500", 500), ("P", "o1500_300", 300), ("P", "o1000_150", 150)):
        L = lib(); setup(L, S, True); c, u = orbit(L, orb); n = 10; x = np.tile(c, (n, 1)); v = np.tile(u, (n, 1)); m = np.full(n, 1e-3); st = np.zeros(n, np.int8); a = np.zeros_like(x); cc, vv = c.copy(), u.copy(); L.accel(n, P_(x), P_(st), P_(m), P_(cc), P_(a), 3); lo, hi = 1e9, 0
        for _ in range(10000): L.steps(1, n, n, P_(x), P_(v), P_(st), P_(m), P_(cc), P_(vv), P_(a), cd(5e-4*GYR), 0, None, None, None, None, None, None); q = np.linalg.norm(cc); lo, hi = min(lo, q), max(hi, q)
        say("C5", abs(lo/ri-1) < .01, f"{orb}, stars without weight, 5 billion years: from {hi:.2f} to {lo:.2f} kpc, wanted {ri} (line 1 per cent)")

def c6():
    for S, orb in (("P", "alone"), ("J", "alone"), ("P", "round500"), ("J", "round500")):
        q = {}
        for nm, N, dt in (("plain", 20000, .5), ("half step", 20000, .25), ("twice bits", 40000, .5)):
            z = [run(S, "3e10", orb, N, k, tmax=.3, say=False, dt=dt)["out"] for k in (1, 2, 3)]; q[nm] = np.mean([[np.log10(o["all"][0]/y[0]["all"][0]) for o in y[1:]] for y in z])
        a, b = q["half step"]-q["plain"], q["twice bits"]-q["plain"]
        say("C6", max(abs(a), abs(b)) < .01, f"set {S}, {orb}, 0.3 billion years, three draws, mean over the three readings, shift of the inner mass in dex: half the step {a:+.4f}, twice the bits {b:+.4f} (line 0.01)")
if __name__ == "__main__":
    np.seterr(all="ignore")   # matmul of this numpy build raises false flags
    w = sys.argv[1:] or ["C1", "C2", "C3", "C4", "C5", "C6"]
    for k in w: globals()[k.lower()]()
    f = os.path.join(os.path.dirname(os.path.abspath(__file__)), "second_check.out"); old = open(f).read().split("\n") if os.path.exists(f) and len(w) < 6 else []
    keep = [l for l in old if l and l.split()[1][:2] not in w]
    open(f, "w").write("\n".join(sorted(keep+OUT, key=lambda l: l.split()[1]))+"\n")
