"""CXC4, amendment A1: passes wider than any published model of the Bullet, seen from above and from the side. No vote.
  python3 -W ignore -B cxc4_wide.py run NPROC [part] | read
Clock, gas, gravity, search and misfit are cxc4.py's, unchanged. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math, glob, shutil, types
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import cxc4 as Q
L, X = Q.L, Q.X; BIG = Q.BIG; W = BIG + "/wide"; os.makedirs(W + "/cases", exist_ok=True); one0, look0 = Q.one, Q.look
GAS = ((.1991, .0648), (.1882, .0473)); EG = .05; L8 = (23.6, 44.0)
def side(S):
    """the same moment looked at along the offset"""
    nx, ny, nz = S.sh; tr = lambda a: np.ascontiguousarray(a.reshape(S.sh).transpose(0, 2, 1)); return types.SimpleNamespace(sh=(nx, nz, ny), dx=S.dx, N=S.N, x=S.x[:, [0, 2, 1]], tot=tr(S.tot), fl=[(tr(S.fl[-1][0][:S.N]).ravel(),)])
def one(s, vf):
    """cxc4.one, but the scene is taken when the galaxies are DIST apart as seen from the side"""
    if s.get("view") != "side": return one0(s, vf)
    (A, B), R = Q.pair(s); dx = (.03 if R >= .42 else .026) * s["dx"]; MA, MB = A["Mc"] + A["Mg"], B["Mc"] + B["Mg"]; M = MA + MB; b = s["b"]; dist = 2.; e = 1.; v0 = vf * math.sqrt(2 * Q.G * M / math.hypot(dist, b)); half = max(dist * MA / M, dist * MB / M) + e + .3; box = (2 * half, 2 * (e + b * max(MA, MB) / M + .3), 2 * (e + .3))
    if s["kind"] == "soft": A, B = Q.spread(A, dx / 2), Q.spread(B, dx / 2)
    ha = (A, (-dist * MB / M, -b * MB / M, 0.), (v0 * MB / M, 0., 0.)); hb = (B, (dist * MA / M, b * MA / M, 0.), (-v0 * MA / M, 0., 0.)); S = Q.Soft([ha, hb], box, dx, (s["mu"], s["th"], Q.A0[s["foot"]]) if s["kind"] == "soft" else None, s["m"]); dmin, tp, top, vp = 9e9, 0., 0., 0.
    while S.n < 4000 and S.t < 5:
        S.step(); w = S.x[1] - S.x[0]; q = float(np.linalg.norm(w)); u = S.v[1] - S.v[0]; qs = math.hypot(w[0], w[2]); v = float((w[0] * u[0] + w[2] * u[2]) / qs)
        if q < dmin: dmin, tp, top, vp = q, S.t, 0., float(np.linalg.norm(u))
        elif v > 0: top = max(top, qs)
        if S.t > tp and q > dmin + .02 and dmin < .75:
            if qs >= Q.DIST and v > 0: m, p = S.totals(); return dict(near=dmin, vp=vp, v0=v0, dx=dx, steps=S.n, kept=float(m / S.M0), mom=float(np.abs(p - S.p0).max() / (MA * MB / M * v0)), res=float(getattr(S, "worst", 0.)), t=(S.t - tp) * Q.GYR, S=S, v=v, sep=qs, side=True)
            if v < 0: return dict(S=None, top=top, near=dmin, vp=vp, v0=v0, dx=dx, steps=S.n)
    return dict(S=None, top=top, near=dmin, vp=vp, v0=v0, dx=dx, steps=S.n)
def spec():
    r = {}; b0 = dict(m=.015, dx=1., fgas=.17, ml=1., vote=False)
    for b in (.6, .45):
        for view in ("above", "side"):
            for foot in Q.A0:
                for mu in (5., 3.5): r["soft_mu%g_%s_b%d_v4740_%s" % (mu, foot, 1000 * b, view)] = dict(b0, kind="soft", mu=mu, th=.5, foot=foot, b=b, v=4740, view=view)
            for R in (.5, .35, .7):
                for v in (4740, 2700):
                    if view == "above" or v == 4740: r["local_R%g_b%d_v%d_%s" % (R, 1000 * b, v, view)] = dict(b0, kind="local", R=R, b=b, v=v, view=view)
    return r
def go(a):
    os.nice(3); s = a[1]
    if s["view"] == "side": Q.one = one; Q.look = lambda S: look0(side(S))
    try: return Q.do(*a)
    except Exception: import traceback; return "FAILED %s: %s" % (a[0], traceback.format_exc()[-600:])
def gas(q):
    """where the gas peaks sit: towards the other galaxy and across the line, Mpc; chi2 of the four numbers, kinder mirror image"""
    x, g = np.array(q["gal"]), np.array(q["gas"]); e = (x[1] - x[0]) / np.linalg.norm(x[1] - x[0]); n = np.array([-e[1], e[0]]); p = [(float((g[0] - x[0]) @ e), float((g[0] - x[0]) @ n)), (float((g[1] - x[1]) @ -e), float((g[1] - x[1]) @ n))]
    return p, min(sum(((a - A) / EG) ** 2 + ((s * c - C) / EG) ** 2 for (a, c), (A, C) in zip(p, GAS)) for s in (1, -1))
def text(q):
    p, c = gas(q); z = q["score"]["main"]; h = "passes at %3.0f kpc, %4.0f km/s: " % (q["near"], q["v"])
    if not z: return h + "no reading, gas lags %.0f %.0f" % (1000 * q["s"][0], 1000 * q["s"][1])
    t = z["c"] + c; w = "SHUT" if t >= L8[1] and z["mass"] >= X.M3 else "WINDOW" if t < L8[0] and z["mass"] < X.M3 else "CANNOT TELL"
    return h + "misfit %5.1f (mass %5.1f, peaks %5.1f) %-11s | gas towards %3.0f %3.0f, across %+4.0f %+4.0f kpc: +%.1f, with it %5.1f %s | start x%.2f, momentum %.3f" % (z["c"], z["mass"], z["peaks"], z["word"], 1000 * p[0][0], 1000 * p[1][0], 1000 * p[0][1], 1000 * p[1][1], c, t, w, q["vf"], q["mom"])
if __name__ == "__main__":
    A = sys.argv[1:]; Q.BIG = W; LG = []
    def out(x=""): print(x, flush=True); LG.append(x)
    if A[0] == "run":
        for f in glob.glob(BIG + "/halo_*_g0.17_m1.npz"):
            if not os.path.exists(W + "/" + os.path.basename(f)): shutil.copy(f, W)
        have = Q.load(); todo = [(k, s) for k, s in spec().items() if k not in have and (len(A) < 3 or A[2] in k)]
        from multiprocessing import Pool
        with Pool(int(A[1]), maxtasksperchild=1) as p:
            for i, t in enumerate(p.imap_unordered(go, todo, chunksize=1)): print("%d/%d %s" % (i + 1, len(todo), t), flush=True)
    if A[0] == "read":
        D = Q.load(); Q.BIG = BIG; C = Q.load(); out("measured: gas 199 and 188 kpc towards the other galaxy, +65 and +47 across the line. Lines with the gas: WINDOW below %.1f, SHUT from %.1f" % L8); out("\ncrossing streams and CXC2's clock on the page's own list (is the demand on the gas fair?)")
        for k in ("twin_b0", "twin_b300", "local_b0", "local_b300"): [out("  %-34s %s" % (k, text(q))) for q in C.get(k, {}).get("reads", [])[-1:]]
        for t, f in (("the window's clock, canonical", "_canonical_"), ("the window's clock, alt", "_alt_"), ("form B's own clock, n = 1", "local_")):
            out("\n" + t)
            for k in spec():
                if f in k: rr = D[k]["reads"] if k in D else []; out("  %-34s %s" % (k, "not run" if k not in D else "no scene: " + " ".join("%.2f:%.2f" % tuple(x) for x in D[k]["tried"]) if not rr else ("\n" + " " * 37).join(text(q) for q in rr)))
            al = [q for k in spec() if f in k and k in D for q in D[k]["reads"] if q["score"]["main"]]; sh = [q for q in al if q["score"]["main"]["word"] == "SHUT"]; no = [q for q in al if q["score"]["main"]["word"] != "SHUT"]
            if al: out("  %d readings, %d SHUT; the others pass at %s" % (len(al), len(sh), ", ".join("%.0f" % q["near"] for q in sorted(no, key=lambda q: q["near"])) + " kpc" if no else "(none)"))
        out("CXC4 A1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(HERE + "/cxc4_wide.out", "w").write("\n".join(LG) + "\n")
