"""CAR1 test on made-up speeds: each candidate in turn the only true carrier, 0.02 dex per usual step, on the real traits. Who wins? python3 -W ignore -B car1_plant.py N_widths N_companions
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from car1_lib import *; import time; LG = []; NW, NC = int(sys.argv[1]), int(sys.argv[2]); AMP = .02; J = {}
def P(s=""): print(s, flush=True); LG.append(s)
sgn = dict(gas=-1, size=-1, area=1, colour=1, profile=1, sersic=1, crowd=1, dist=-1, tilt=1, bands=1)
def root(S): w, v = np.linalg.eigh(S); return v * np.sqrt(np.maximum(w, 0))
def draw(V, S, rg): return V + rg.normal(size=V.shape) @ root(S).T
def race(name, one, n, seed):
    rg = np.random.default_rng(seed); T = {}
    P("%s: %d made-up sets for each true carrier. Rows: truth. Columns: how often each candidate has the largest gain (per cent) | mean slope on gas alone, with the best other in, true" % (name, n)); P("%-8s " % "" + " ".join("%7s" % c for c in CAND))
    for c in (None,) + CAND:
        w = np.zeros(len(CAND)); b = []
        for _ in range(n): g, a, l, tr = one(c, rg); w[int(np.argmax(g))] += 1; b.append((a, l, tr))
        b = np.array(b); T[c or "none"] = dict(win=(100 * w / n).tolist(), alone=float(b[:, 0].mean()), left=float(b[:, 1].mean()), sleft=float(b[:, 1].std()), salone=float(b[:, 0].std()), true=float(b[:, 2].mean())); P("%-8s " % (c or "none") + " ".join("%7.0f" % q for q in 100 * w / n) + " | alone %+.3f +- %.3f, left %+.3f +- %.3f, true %+.3f" % (b[:, 0].mean(), b[:, 0].std(), b[:, 1].mean(), b[:, 1].std(), b[:, 2].mean()))
    J[name] = T; ok = T["gas"]["win"][0] >= 70 and abs(T["none"]["alone"]) < .01 and abs(T["none"]["left"]) < .01; J[name + "_ok"] = bool(ok); P("%s: %s" % (name, "PASSED" if ok else "FAILED: no word from this witness")); P()
t = time.time(); d = discs(); V, S = shrink(d["U"]); m, z, sd = cands(V); X = steps(m); Z = np.stack([z[c] for c in CAND], 1); f = law(V[:, 0], V[:, 1])
def one_w(c, rg):
    U = draw(V, S, rg); mt, zt, _ = cands(U, sd=sd); y = law(U[:, 0], U[:, 1]) + (AMP * sgn[c] * zt[c] if c else 0) + .062 * rg.standard_t(4, len(m)) - f; p0 = fit_t(X, y); r = y - X @ p0[0]; q = 5 / (4 + (r / p0[1]) ** 2); h = q / p0[1] ** 2; g, a, _ = score(X, Z, r * h, h); j = 1 + int(np.argmax(g[1:])); b = fit_t(np.c_[X, Z[:, 0], Z[:, j]], y, p=p0)[0]; return g, 1.4 * a[0] / sd["gas"], b[-2] / sd["gas"], (AMP * sgn[c] / sd["gas"] if c == "gas" else 0)
if NW: race("widths", one_w, NW, 5); print("%.0f s" % (time.time() - t))
if NC:
    c_ = Comp(); V2, S2 = shrink(c_.U); m2, z2, sd2 = cands(V2); i = c_.i; X2 = np.eye(12)[np.clip(np.digitize(m2[i], L.MB), 0, 11)]; X2 = np.c_[X2[:, X2.sum(0) > 30], m2[i] - 10.5]; Z2 = np.stack([z2[c][i] for c in CAND], 1); ce = np.unique(c_.cells(m2), return_inverse=True)[1]; s0 = c_.s0(V2[:, 0], V2[:, 1]); N = len(i); W = c_.W
    def one_c(c, rg):
        U = draw(V2, S2, rg); mt, zt, _ = cands(U, sd=sd2); s = c_.s0(U[:, 0], U[:, 1]) * 10 ** ((AMP * sgn[c] * zt[c] if c else 0) + .10 * rg.normal(size=len(mt)))[i]; bg = rg.random(N) < .17; v = np.where(bg, rg.uniform(-W, W, N), rg.normal(size=N) * np.sqrt(s * s + EV ** 2)); v = np.where(abs(v) < W, v, rg.uniform(-W, W, N))
        th, fl, r, h = fit_c(v, s0, X2, ce, W, it=25); g, a, _ = score(X2, Z2, r, h); j = 1 + int(np.argmax(g[1:])); b = fit_c(v, s0, np.c_[X2, Z2[:, 0], Z2[:, j]], ce, W, th=np.r_[th, 0, 0], f=fl, it=25)[0]; b1 = fit_c(v, s0, np.c_[X2, Z2[:, 0]], ce, W, th=np.r_[th, 0], f=fl, it=25)[0]; return g, b1[-1] / sd2["gas"], b[-2] / sd2["gas"], (AMP * sgn[c] / sd2["gas"] if c == "gas" else 0)
    race("companions", one_c, NC, 6); print("%.0f s" % (time.time() - t))
tag = "" if NW and NC else "_w" if NW else "_c"; P(END); open(os.path.join(HERE, "car1_plant%s.out" % tag), "w").write("\n".join(LG) + "\n"); json.dump(J, open(os.path.join(HERE, "car1_plant%s.json" % tag), "w"))
