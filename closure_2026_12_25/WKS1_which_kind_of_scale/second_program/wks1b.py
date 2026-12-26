"""WKS1, second program, written blind to the first: with which quantity does the weight of gas run? A likelihood disc by disc, ring by ring, companion by companion. Rules: RULES_B.md
python3 -W ignore -B wks1b.py inputs                       masses, places, forecasts of ordinary halos; the speeds go to a file of their own
                              table VAR FOOT SECONDS | join VAR FOOT      what every weight on the grid predicts (no speed is read)
                              skies FOOT SEED M | power | draw FOOT   made-up speeds only
                              read FOOT | rows FOOT | after FOOT      real speeds; refused unless SEAL.json fits both files
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math, glob, hashlib, time; sys.dont_write_bytecode = True
for k_ in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[k_] = "1"
import numpy as np
from scipy.stats import chi2 as CHI, norm
from scipy.special import erf, expit
MY = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(os.path.dirname(MY))); EXT = os.path.join(REPO, "_external_data"); L10 = np.log10; G = 4.30091e-6; LN = math.log(10)
A0 = dict(canonical=2888.307771, alt=3490.54384); END = "WKS1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."
ST = lambda n: os.path.join(EXT, "wks1b_%s.npz" % n); WIT = ("wid", "cur", "com"); OUT = []
def say(s=""): print(s, flush=True); OUT.append(s)
# ------------------------------------------------------------------ settings, fixed before any reading
KINDS = [("length", "PLACE"), ("time", "PLACE"), ("density", "PLACE"), ("speed", "GALAXY"), ("mass", "GALAXY"), ("pull", "PULL")]
LV = np.array([.27, .55, .85, 1.15, 1.5, 1.9, 2.4, 3, 4, 5.5, 12]); LV = np.r_[-LV[::-1], 0, LV]; LQ = np.array([-12, -4, -2.4, -1.15, 0, 1.15, 2.4, 4, 12])      # gentle runs and constants: logit of w at the two ends of the range of X
steps_ = lambda c, b: [(-q * z, q * (1 - z)) for q in np.r_[-np.array(b), b] for z in c]; SV, SQ = steps_(np.arange(-.1, 1.101, .03), [3., 6, 12, 24, 45]), steps_(np.arange(-.1, 1.101, .06), [6., 16, 40])      # steps: place, and steepness over the range
PHI = np.radians(np.arange(-40, 140, 10.))                                                                               # q = tan(phi) in r ~ M^q
WE = np.array([8, 9, 9.5, 10, 10.5, 11, 11.5]); CE = np.array([8, 9, 9.7, 10.3, 11.6]); UE = np.array([.25, .42, .6, .77, .93, 1.001]); HALO = ("moster", "lensing", "behroozi")
ES = .12; SMC, SGC = np.array([.10, .15, .15]), np.array([.05, .05, .05]); WREF = .4; SHARE, SHIFT = .908, .0115                  # star and gas errors; the companions' reading line (CGS1's simulation)
NUI = ["stars all heavier 0.10", "stars' slope with mass 0.03", "star masses lean on gas share 0.07", "random star error 0.16 for 0.12", "hydrogen flux 0.06", "gas of the curves 0.04", "distances 0.02", "ring 0.05", "ring leans 0.03", "gas layout leans 0.025", "star layout leans 0.01", "width slope FASHI", "width slope ALFALFA", "width rule's lean"] + ["%s step %d lean 0.015" % (s, j + 1) for s in ("FASHI", "ALFALFA") for j in range(6)] + ["companions lean 0.012", "companions inside less outside 0.010", "gas of hosts leans 0.025", "star masses bend with gas share 0.10", "FASHI bends 0.03", "ALFALFA bends 0.03"]
# ------------------------------------------------------------------ inputs
def inputs():
    sys.argv = ["x", "none"]; P = [os.path.join(REPO, "closure_2026_12_24", d) for d in ("WOG1_does_gas_count", "DSP1_does_the_miss_follow_spin", "CGS1_companions_by_gas_share")]; sys.path[:0] = P
    import wog1 as W; Q = W.Q; T = [W.widths(False), W.widths(True)]; blue = Q.sample(mmin=8.0, dmin=15, blue=True); key = lambda t: np.round(t["ms"] * 1e6) * 1e8 + np.round(t["mg"] * 1e6); I, Y = {}, {}
    for h, sh in (("", 0.), ("_heavy", .2)): I["wid_halo" + h] = np.array([np.concatenate([Q.fore(t, m, None, e=ES, s=sh) for t in T]) for m in HALO])
    c = lambda k: np.concatenate([t[k] for t in T]); I.update({"wid_" + k: c(k) for k in ("ms", "mg", "mb", "x", "r", "eg", "xw")}); I["wid_a"], I["wid_b"] = np.concatenate([t["sl"][0] for t in T]), np.concatenate([t["sl"][1] for t in T]); I["wid_src"] = np.repeat([0, 1], [len(t["ms"]) for t in T]); I["wid_red"] = np.r_[~np.isin(key(T[0]), key(blue)), np.zeros(len(T[1]["ms"]), bool)]; Y["wid"] = c("v"); I["p1e"] = Q.J["cov"][1][1] ** .5; I["elean"] = Q.J["elean"]; I["mid"] = np.array(Q.J["mid"])
    import dsp1 as S; D = S.get(); m = L10(10 ** D["ms"] + 10 ** D["mg"]); D = S.sub(D, (D["inc"] >= 30) & (D["inter"] == 0) & (m >= 8) & (m < 11.6)); u = D["r"] / D["last"][D["id"]]; k = (u >= .25) & (D["r"] >= .8 * D["Rd"][D["id"]]) & (D["st"] + D["gs"] > 1) & (D["V"] > 5)
    for a in ("id", "r", "eV", "st", "gs"): I["cur_" + a] = D[a][k]
    I["cur_u"] = u[k]; Y["cur"] = L10(D["V"][k]); I["cur_mb"] = L10(10 ** D["ms"] + 10 ** D["mg"]); I["cur_x"] = D["mg"] - D["ms"] - np.polyval(I["mid"], np.clip(I["cur_mb"], 8.5, 11.5))
    for a in ("ms", "mg", "inc", "ei", "eD", "src", "new"): I["curd_" + a] = D[a]
    d = D["ms"] - np.polyval(np.polyfit(D["mg"], D["ms"], 2), D["mg"]); I["curd_a"] = -d / np.var(d); i = I["cur_id"]
    for h, sh in (("", 0.), ("_heavy", .2)):
        O = []
        for mod in HALO:
            o = 0.
            for x, w in zip(*np.polynomial.hermite_e.hermegauss(3)): e = SMC[D["src"]]; f = 10 ** (e * e * I["curd_a"] + e * x + sh); o = o + w * S.A.D.fore(dict(r=I["cur_r"], Ms=10 ** D["ms"][i] * f[i], Mg=10 ** D["mg"][i], st=I["cur_st"] * f[i], gs=I["cur_gs"]), mod, None)
            O.append(o / np.polynomial.hermite_e.hermegauss(3)[1].sum())
        I["cur_halo" + h] = np.array(O)
    import cgs1 as C; s = C.Sky(); H, Qc = s.H, s.Q; far = C.sample(iso=1000.)[0]; ok = far["lone"] & (len(far["ms"]) == len(H["ms"])); assert np.allclose(far["ms"], H["ms"]); p = C.xyz(H["ra"], H["dec"])[s.u] * (H["cz"][s.u] / 70)[:, None]
    for a in ("ms", "mg", "mb", "x", "eg", "src"): I["comh_" + a] = H[a][s.u]
    I["comh_a"], I["comh_b"] = H["dens"][0][s.u], H["dens"][1][s.u]; I["comh_far"] = ok[s.u]; I["comh_cube"] = np.unique(np.floor(p / 40).astype(int), axis=0, return_inverse=True)[1].ravel(); I["com_h"] = s.inv; I["com_R"] = s.R; I["com_sep"] = Qc["s"]; I["com_K"] = s.K; I["RR"], I["RG"] = C.RR, C.RG; Y["com"] = s.dv
    for h, sh in (("", 0.), ("_heavy", .2)): I["com_halo" + h] = np.array([C.logsig(H, Qc, m, s.K, e=ES, s=sh) for m in HALO])
    np.savez(ST("inputs"), **I); np.savez(ST("speeds"), **Y); print("widths %s, rings %d of %d discs, companions %d of %d hosts" % (np.bincount(I["wid_src"]), len(I["cur_r"]), len(I["curd_ms"]), len(s.i), len(s.u)))
_I = {}
def load(heavy=False):
    if heavy not in _I:
        z = np.load(ST("inputs")); I = {k: z[k] for k in z.files}; sh = .2 if heavy else 0.; I["heavy"] = heavy
        for a in ("wid_", "curd_", "comh_"): I[a + "ms"] = I[a + "ms"] + sh
        I["cur_st"] = I["cur_st"] * 10 ** sh
        for a, b in (("wid_", "wid_"), ("curd_", "cur_"), ("comh_", "comh_")): I[b + "mb"] = L10(10 ** I[a + "ms"] + 10 ** I[a + "mg"]); I[b + "x"] = I[a + "mg"] - I[a + "ms"] - np.polyval(I["mid"], np.clip(I[b + "mb"], 8.5, 11.5))
        for w in WIT: I[w + "_halo"] = I[w + "_halo_heavy"] if heavy else I[w + "_halo"]
        _I[heavy] = I
    return _I[heavy]
# ------------------------------------------------------------------ what a weight predicts
def nodes(I, wit, a0, s=0., sm=0., kx=0., bx=0., e=1., g=0., D=0., ring=0., rlean=0., glean=0., slean=0., n=None):
    """for each step of the hidden star error: its weight, pull of stars and of gas times radius (V^2), radius, whole mass. e: star error over its listed size"""
    GH = np.polynomial.hermite_e.hermegauss(n or (5 if wit == "wid" else 3)); o = []; pre = dict(wid="wid_", cur="curd_", com="comh_")[wit]; ms, mg = I[pre + "ms"], I[pre + "mg"]; x = I[dict(wid="wid_x", cur="cur_x", com="comh_x")[wit]]; er = e * (SMC[I["curd_src"]] if wit == "cur" else ES); gb = 0. if wit == "cur" else I[pre + "eg"] ** 2 * I[pre + "b"]
    for t, w in zip(*GH):
        dm = er * er * I[pre + "a"] + er * t + s + sm * (ms - 10.5) + kx * x + bx * x * x + 2 * D; dg = gb + g + 2 * D
        if wit == "wid": r = I["wid_r"] * 10 ** (D + ring + rlean * x); st, gs = 1.12 * 10 ** (slean * x) * G * 10 ** (ms + dm) / r, 1.28 * 10 ** (glean * x) * G * 10 ** (mg + dg) / r; M = 10 ** (ms + dm) + 10 ** (mg + dg)
        elif wit == "cur": i = I["cur_id"]; r = I["cur_r"] * 10 ** D; st, gs = I["cur_st"] * 10 ** (dm - D)[i], I["cur_gs"] * 10 ** (g + D); M = (10 ** (ms + dm) + 10 ** (mg + g + 2 * D))[i]
        else: r = I["rr_"][None]; S_, G_ = 10 ** (ms + dm)[:, None], 10 ** (mg + dg + glean * x)[:, None]; st, gs, M = G * S_ / r, G * G_ / r, S_ + G_
        o.append((w / GH[1].sum(), st, gs, r, M))
    return o
def ell(kind, st, gs, r, M, a0):
    b = st + gs; lr, lm = L10(r), L10(b * r / G)
    if not isinstance(kind, str): return math.cos(kind) * lr - math.sin(kind) * lm
    lv = .5 * L10(.5 * (b + np.sqrt(b * b + 4 * a0 * r * b))); return {"length": lr, "time": lr - lv, "density": lm - 3 * lr, "speed": lv, "mass": L10(M), "pull": lm - 2 * lr}[kind] + 0 * b
def v2(st, gs, r, w, a0, var="base"):
    """Newton's pull of all matter plus the law's extra pull with gas counted w times; var 'all': the weight on all of the gas's pull"""
    b = np.maximum(st + w * gs, 1.); x = .5 * (np.sqrt(b * b + 4 * a0 * r * b) - b); return x + (b if var == "all" else st + gs)
def collect(I, wit, N, W, a0, var="base"):
    """mean log speed (for companions: log spread along the line of sight, through the reading line) over the hidden star error; W: weight for each node"""
    o = 0.
    for (q, st, gs, r, M), w in zip(N, W):
        V = v2(st, gs, r, w, a0, var)
        if wit != "com": o = o + q * .5 * L10(V); continue
        S2 = V.astype(np.float32) @ I["K_"]; h = I["com_h"]; o = o + q * .5 * L10((1 - I["f_"]) * S2[h, I["j_"]] + I["f_"] * S2[h, I["j_"] + 1])
    return o if wit != "com" else SHARE * o + SHIFT * I["comh_x"][I["com_h"]]
def prep(I):
    k = I["com_K"].max(0) > 1e-9; rf = I["RR"][k]; I["rr_"] = rc = np.r_[rf[:-1:2], rf[-1]]; Pm = np.array([np.interp(np.log(rf), np.log(rc), e) for e in np.eye(len(rc))]); u = (np.log(I["com_R"]) - math.log(I["RG"][0])) / math.log(I["RG"][1] / I["RG"][0]); j = np.clip(u.astype(int), 0, len(I["RG"]) - 2); I["K_"] = (Pm @ I["com_K"][:, k].T).astype(np.float32); I["j_"], I["f_"] = j, np.clip(u - j, 0, 1); return I
def flat(I, wit, a0, w=WREF, var="base", **k): N = nodes(I, wit, a0, **k); return collect(I, wit, N, [w] * len(N), a0, var)
def ends(I, a0):
    """the range of X: 2nd to 98th per cent of each witness at its own places, the widest over the three. No speed goes in"""
    o = {}
    for kd in [k for k, _ in KINDS] + list(PHI):
        q = []
        for wit in WIT:
            N = nodes(I, wit, a0, n=1)[0][1:]
            if wit == "com": h = I["com_h"]; R = 1.3 * I["com_R"]; st, gs = (z[h, 0] * N[2][0, 0] / R for z in N[:2]); L = ell(kd, st, gs, R, N[3][h, 0], a0)
            else: L = ell(kd, *N, a0)
            q.append(np.percentile(L, (2, 98)))
        q = np.array(q); o[kd] = (q[:, 0].min(), q[:, 1].max())
    return o
def grid(var="base"):
    """every weight tried: kind, logit at the low end, logit at the high end"""
    f = lambda n, V, S, k0: [(k0 + k, a, b) for k in range(n) for a, b in [(a, b) for a in V for b in V] + S]; return np.array(f(len(KINDS), LV, SV, 0) + (f(len(PHI), LQ, SQ, len(KINDS)) if var == "base" else []))
VAR = {"base": {}, "heavy": dict(heavy=True), "wide": {}, "all": {}}
PART = 300
def table(var, foot, budget):
    """works out parts of the table until the time is up; a part already there or taken by another is left alone"""
    t0 = time.time(); I = prep(load(var == "heavy")); a0 = A0[foot]; E = ends(I, a0); g = grid(var); ks = [q for q, _ in KINDS] + list(PHI); n = -(-len(g) // PART)
    for wit in WIT:
        N = None
        for k in range(n):
            p = os.path.join(EXT, "wks1b_part_%s_%s_%s_%03d" % (var, foot, wit, k))
            if os.path.exists(p + ".npy") or (os.path.exists(p + ".lock") and time.time() - os.path.getmtime(p + ".lock") < 300): continue
            if time.time() - t0 > budget: return
            open(p + ".lock", "w").close()
            if N is None: N = [tuple(np.asarray(z, np.float32) if np.ndim(z) else z for z in q) for q in nodes(I, wit, a0)]; ref = flat(I, wit, a0, var="all" if var == "all" else "base")
            G_ = g[k * PART:(k + 1) * PART]; F = np.zeros((len(G_), len(ref)), np.float32); last = None
            for m, (kd, a, b) in enumerate(G_):
                if kd != last: lo, hi = E[ks[int(kd)]]; T = [((ell(ks[int(kd)], *q[1:], a0) - lo) / (hi - lo)).astype(np.float32) for q in N]; last = kd
                W = [expit(np.float32(a) + np.float32(b - a) * t) for t in T]
                if var == "wide": W = [4 * w - 1 for w in W]
                F[m] = collect(I, wit, N, W, a0, var) - ref
            np.save(p + "_.npy", F); os.replace(p + "_.npy", p + ".npy"); os.remove(p + ".lock")
def patterns(I, wit, a0, var):
    """what each common error does to the forecast of this witness, one error's worth"""
    n = len(I[{"wid": "wid_r", "cur": "cur_r", "com": "com_R"}[wit]]); Z = np.zeros((n, len(NUI))); b = flat(I, wit, a0, var=var); f = lambda **k: flat(I, wit, a0, var=var, **k) - b; Z[:, 0], Z[:, 1], Z[:, 2], Z[:, 3], Z[:, 29] = f(s=.1), f(sm=.03), f(kx=.07), f(e=.16 / .12), f(bx=.10)
    if wit == "cur": Z[:, 5] = f(g=.04); return Z
    Z[:, 4] = f(g=.06)
    if wit == "com": x = I["comh_x"][I["com_h"]]; Z[:, 26], Z[:, 27], Z[:, 28] = .012 * x, .010 * x * np.where(I["com_R"] < 150, .5, -.5), f(glean=.025); return Z
    x, s = I["wid_x"], I["wid_src"]; Z[:, 6], Z[:, 7], Z[:, 8], Z[:, 9], Z[:, 10] = f(D=.02), f(ring=.05), f(rlean=.03), f(glean=.025), f(slean=.01); Z[:, 11], Z[:, 12] = I["p1e"] * I["wid_xw"] * (s == 0), I["p1e"] * I["wid_xw"] * (s == 1); Z[:, 13] = I["elean"] * x; Z[:, 30], Z[:, 31] = .03 * x * x * (s == 0), .03 * x * x * (s == 1); j = np.clip(np.digitize(I["wid_mb"], WE) - 1, 0, 5)
    for q in range(12): Z[:, 14 + q] = .015 * x * ((s == q // 6) & (j == q % 6))
    return Z
def join(var, foot):
    I = prep(load(var == "heavy")); a0 = A0[foot]; v = "all" if var == "all" else "base"; g = grid(var); O = dict(grid=g); rg = np.random.default_rng(1); E = ends(I, a0); O["ends"] = np.array(list(E.values())); PS = {w: sorted(glob.glob(os.path.join(EXT, "wks1b_part_%s_%s_%s_???.npy" % (var, foot, w)))) for w in WIT}; most = 800 if var == "wide" else 240
    if any(len(P) != -(-len(g) // PART) for P in PS.values()): sys.exit("parts missing: %s %s %s" % (var, foot, {w: len(P) for w, P in PS.items()}))
    for wit, P in PS.items():
        F = np.concatenate([np.load(p) for p in P])
        S = rg.normal(size=(most + 20, len(g))).astype(np.float32) @ F; B = np.linalg.qr(S.T)[0]; A = F @ B; u, s, vt = np.linalg.svd(A, full_matrices=False); r = int(np.searchsorted(-s / math.sqrt(F.size), -2e-6)); r = min(max(r, 8), most); B = B @ vt[:r].T; A = A @ vt[:r].T; bad = float(np.sqrt(((F[::97] - A[::97] @ B.T) ** 2).mean(1)).max()); O[wit + "_B"], O[wit + "_A"] = B, A; O[wit + "_ref"] = flat(I, wit, a0, var=v); O[wit + "_N"] = patterns(I, wit, a0, v); O[wit + "_H"] = (I[wit + "_halo"] if wit != "com" else SHARE * I["com_halo"] + SHIFT * I["comh_x"][I["com_h"]]).T - O[wit + "_ref"][:, None]; print(var, foot, wit, "shape", F.shape, "pieces kept", r, "worst miss of a forecast, dex", round(bad, 6)); [os.remove(p) for p in P]
    if var in ("base", "heavy"): g_ = [flat(I, "cur", a0, **{k: .1}) - O["cur_ref"] for k in ("s", "g", "D")]; O["cur_d"] = np.array(g_).T / .1
    np.savez(ST("table_%s_%s" % (var, foot)), **O)
_T = {}
def tab(var, foot):
    if (var, foot) not in _T:
        z = np.load(ST("table_%s_%s" % (var, foot))); T = {k: z[k] for k in z.files}
        if "cur_d" not in T: T["cur_d"] = tab("base", foot)["cur_d"]
        _T[var, foot] = T
    return _T[var, foot]
# ------------------------------------------------------------------ the witnesses made straight: each row a number with error 1, own levels taken out
def dummies(*k): _, j = np.unique(np.stack(k, 1), axis=0, return_inverse=True); return np.eye(j.max() + 1)[j.ravel()]
def cellx(j, x, n): Z = np.zeros((len(x), n)); Z[np.arange(len(x)), j] = x; return Z
def reduce_(Z, L):
    """Z'Z with the free columns L taken out"""
    c = L.T @ Z; return Z.T @ Z - c.T @ np.linalg.pinv(L.T @ L, rcond=1e-10, hermitian=True) @ c
def ratio(X, r, cl, m):
    """error of the last m columns from the real scatter between clusters over the error taken for granted, squared"""
    H = np.linalg.pinv(X.T @ X, rcond=1e-10, hermitian=True); n = cl.max() + 1; U = np.stack([np.bincount(cl, X[:, j] * r, n) for j in range(X.shape[1])], 1); V = H @ (U.T @ U) @ H; d = np.diag(H)[-m:]; k = d > 0; return np.where(k, np.diag(V)[-m:] / np.where(k, d, 1), 1.)
def wls(X, y, w=None): w = np.ones(len(y)) if w is None else w; q = X.T * w; return np.linalg.pinv(q @ X, rcond=1e-10, hermitian=True) @ (q @ y)
HK = 1.5
def widths(I, T, y, k):
    """8,824 and 3,634 discs: level and slope with mass free in each survey and 0.25 dex of mass; far discs count less"""
    mb, x, s = I["wid_mb"][k], I["wid_x"][k], I["wid_src"][k]; d = (y - T["wid_ref"])[k]; q = np.clip(np.digitize(mb, WE) - 1, 0, 5) + 6 * s; f = np.floor(mb / .25).astype(int); E = dummies(s, f); L = np.c_[E, E * (mb - .25 * f - .125)[:, None]]; C = cellx(q, x, 12); X = np.c_[L, C]; w = np.ones(len(d))
    for _ in range(30):
        r = d - X @ wls(X, d, w); sc = np.ones(12)
        for c in np.unique(q): sc[c] = 1.4826 * np.median(abs(r[q == c]))
        w2 = np.minimum(1, HK * sc[q] / np.maximum(abs(r), 1e-9)); e = abs(w2 - w).max(); w = w2
        if e < 1e-4: break
    psi = np.clip(r, -HK * sc[q], HK * sc[q]); ta = np.ones(12); u = psi * 0
    for c in np.unique(q): j = q == c; dpsi = np.mean(abs(r[j]) < HK * sc[c]); u[j] = psi[j] / dpsi; ta[c] = np.sqrt(np.mean(psi[j] ** 2)) / dpsi
    n = np.bincount(q, minlength=12); ra = ratio(X / ta[q][:, None], u / ta[q], np.arange(len(u)), 12); ta = ta * np.where(n > 30, np.sqrt(np.clip(ra, 1, 3)), 1.); h = 1 / ta[q][:, None]; return ((d - r) + u)[:, None] * h, h, k, L * h, C * h, dict(scatter=ta)
def curves(I, T, y, k):
    """measured curves: levels free for each survey, mass step and place, slopes with mass and with the ordinary pull free in each mass step and place, so that only what goes with gas share speaks; errors of one disc's rings hang together (own level, tilt, warp, slow waves, star and gas mass, distance)"""
    i, u, src = I["cur_id"][k], I["cur_u"][k], I["curd_src"]; d = (y - T["cur_ref"])[k]; mb, x = I["cur_mb"][i], I["cur_x"][i]; q = np.clip(np.digitize(mb, CE) - 1, 0, 3); p = np.clip(np.digitize(u, UE) - 1, 0, 4); g = L10((I["cur_st"] + I["cur_gs"])[k] / I["cur_r"][k]) - 2.5; L = np.c_[dummies(src[i], q, p), cellx(q * 5 + p, mb - 10., 20), cellx(q * 5 + p, g, 20)]; C = cellx(q * 5 + p, x, 20); X = np.c_[L, C]; ids, st = np.unique(i, return_index=True); st = np.r_[st, len(i)]; W = np.zeros((len(ids), 0)); XW, dw, inv = X.copy(), d.copy(), []
    for m, a, b in zip(ids, st[:-1], st[1:]): Ci = cov(I, T, m, k, slice(a, b), u); R = np.linalg.inv(np.linalg.cholesky(Ci)); inv.append(R); XW[a:b] = R @ X[a:b]; dw[a:b] = R @ d[a:b]
    n = np.diff(st); j = np.repeat(np.arange(len(ids)), n); w = np.ones(len(ids)); sj = src[ids]
    for _ in range(30):
        r = dw - XW @ wls(XW, dw, w[j]); z = np.sqrt(np.bincount(j, r * r) / n); sc = np.array([np.median(z[sj == c]) if (sj == c).any() else 1. for c in range(3)]); cut = 1.4 * sc[sj]; w2 = np.minimum(1, cut / np.maximum(z, 1e-9)); e = abs(w2 - w).max(); w = w2
        if e < 1e-4: break
    u_ = r * w[j]; ka = np.ones(3)
    for c in range(3):
        g = sj == c
        if g.any(): dp = np.average(w[g] * (1 - (z[g] > cut[g]) / n[g]), weights=n[g]); gg = g[j]; u_[gg] /= dp; ka[c] = math.sqrt(np.sum(u_[gg] ** 2) / gg.sum())
    h = 1 / ka[sj[j]]; ra = ratio(XW * h[:, None], u_ * h, j, 20); f = math.sqrt(max(1., float(np.mean(ra)))); h = h / f; return ((dw - r) + u_)[:, None] * h[:, None], (h, inv, st), k, L_w(L, inv, st) * h[:, None], L_w(C, inv, st) * h[:, None], dict(scale=ka * f, own=f)
def L_w(Z, inv, st):
    o = np.empty_like(Z)
    for R, a, b in zip(inv, st[:-1], st[1:]): o[a:b] = R @ Z[a:b]
    return o
OWN, WARP, WAVE, WIG = .045, .03, .03, .014
def cov(I, T, m, k, s, u):
    t = np.clip((u[s] - .25) / .75, 0, 1); n = len(t); g = T["cur_d"][k][s] if k is not None else None; c = I["curd_src"][m]; own = OWN ** 2 + (math.radians(I["curd_ei"][m]) / math.tan(math.radians(min(max(I["curd_inc"][m], 20), 87))) / LN) ** 2; e = np.minimum(I["cur_eV"][k][s] / 10 ** T["cur_ref"][k][s], .15) / LN; eD = L10(1 + min(I["curd_eD"][m], .5))
    return own + WARP ** 2 * np.outer(t, t) + WAVE ** 2 * np.exp(-abs(u[s][:, None] - u[s][None]) / .2) + np.diag(WIG ** 2 + e ** 2) + sum(v * v * np.outer(q, q) for v, q in zip((SMC[c], SGC[c], eD), g.T))
EV, WIN = 25., 1000.
def lg(v, eta): S = np.sqrt(10 ** (2 * eta) + EV ** 2); return np.exp(-.5 * (v / S) ** 2) / (S * math.sqrt(2 * math.pi)) / erf(WIN / S / math.sqrt(2))
def score(v, eta, phi):
    """push of one companion's speed on the log spread and on the (logit) share of strangers"""
    f = expit(phi); h = 1e-3; g = lg(v, eta); d = (lg(v, eta + h) - lg(v, eta - h)) / (2 * h); p = (1 - f) * g + f / (2 * WIN); return (1 - f) * d / p, f * (1 - f) * (1 / (2 * WIN) - g) / p, np.log(p)
_J = []
def info(eta, phi):
    from scipy.interpolate import RegularGridInterpolator as RGI
    if not _J:
        a, b = np.arange(1.0, 3.21, .05), np.arange(-7, 7.1, .5); v = np.linspace(-WIN, WIN, 1201)[None, None]; s1, s2, lp = score(v, a[:, None, None], b[None, :, None]); p = np.exp(lp) * (v[0, 0, 1] - v[0, 0, 0]); _J.extend([RGI((a, b), (p * z).sum(-1)) for z in (s1 * s1, s1 * s2, s2 * s2)])
    q = np.stack([np.clip(eta, 1, 3.2), np.clip(phi, -7, 7)], 1); return [z(q) for z in _J]
def companions(I, T, y, k):
    """speeds are a Gaussian on a flat floor of strangers; level free in each 0.2 dex of host mass inside and outside 150 kpc, slopes with mass and distance inside these, share of strangers free in cells of distance, mass and gas share"""
    h = I["com_h"][k]; mb, x, R, v = I["comh_mb"][h], I["comh_x"][h], I["com_R"][k], y[k]; o = (R >= 150).astype(int); m = np.clip(np.floor((mb - 9.7) / .2).astype(int), 0, 7); q = 2 * (mb >= 10.5) + o; lR = L10(R / np.where(o == 1, 212., 95.)); L1 = np.c_[dummies(m, o), I["comh_src"][h] - .5, dummies(m) * (mb - 9.8 - .2 * m)[:, None], cellx(q, lR, 4)]; C1 = cellx(q, x, 4); L2 = dummies(np.digitize(R, (80., 150.)), np.clip(((mb - 9.7) / .4).astype(int), 0, 3), np.digitize(x, (-.15, .15))); X1 = np.c_[L1, C1]; b, c = np.zeros(X1.shape[1]), np.full(L2.shape[1], -1.4); ref = T["com_ref"][k]
    def rows(J11, J12, J22): r11 = np.sqrt(J11 + 1e-12); r12 = J12 / r11; r22 = np.sqrt(np.maximum(J22 - r12 ** 2, 1e-9)); return r11, r12, r22
    for n in range(60):
        eta, phi = ref + X1 @ b, L2 @ c; s1, s2, _ = score(v, eta, phi); r11, r12, r22 = rows(*info(eta, phi)); X = np.r_[np.c_[r11[:, None] * X1, r12[:, None] * L2], np.c_[0 * X1, r22[:, None] * L2]]; e1 = s1 / r11; e2 = (s2 - r12 * e1) / r22; dl = wls(X, np.r_[e1, e2]); dl = np.clip(dl, -.5, .5); b, c = b + dl[:len(b)], np.clip(c + dl[len(b):], -6, 6)
        if n > 5 and abs(dl[:len(b)]).max() < 1e-4 and abs(dl).max() < 3e-3: break
    e = np.r_[e1, e2]; L = np.r_[np.c_[r11[:, None] * L1, r12[:, None] * L2], np.c_[0 * L1, r22[:, None] * L2]]; C = np.r_[r11[:, None] * C1, 0 * C1]; X = np.c_[L, C]; ra = max(np.mean(ratio(X, e, np.r_[h, h], 4)), np.mean(ratio(X, e, np.r_[I["comh_cube"][h], I["comh_cube"][h]], 4))); f = math.sqrt(max(1., float(ra))); z = np.r_[r11 * (X1 @ b), 0 * r11] + e; return z[:, None] / f, (r11 / f,), k, L / f, C / f, dict(own=f, strangers=float(expit(L2 @ c).mean()))
def gram(I, T, wit, y, k):
    """one witness as sums: y, pieces of the forecasts, common errors, cell slopes, halos"""
    f = dict(wid=widths, cur=curves, com=companions)[wit]; yw, h, k, L, C, note = f(I, T, y, k); Z = np.c_[T[wit + "_B"][k], T[wit + "_N"][k], T[wit + "_H"][k]]
    if wit == "wid": Z = Z * h
    elif wit == "cur": Z = L_w(Z, h[1], h[2]) * h[0][:, None]
    else: Z = np.r_[Z * h[0][:, None], 0 * Z]
    nb = T[wit + "_B"].shape[1]; return dict(M=reduce_(np.c_[yw, Z, C], L), nb=nb, nc=C.shape[1], note=note)
# ------------------------------------------------------------------ the likelihood of every weight, and the words
def judge(T, W, scale=None, straight=False):
    """W: {witness: sums}. Chi-square of every weight on the grid with the common errors at their best within their sizes; halos; how far the best of all misses 36 free slopes. straight: only the 36 straight slopes on gas share speak, as on the page"""
    nn = len(NUI); sc = np.ones(nn) if scale is None else scale; NN = np.eye(nn); ny = np.zeros(nn); g = T["grid"]; c0 = np.zeros(len(g)); nT = np.zeros((len(g), nn)); cH = np.zeros(3); nH = np.zeros((3, nn)); Cs = []; own = {}
    for wit, w in W.items():
        M, b = w["M"], w["nb"]; B, N, H, C = slice(1, 1 + b), slice(1 + b, 1 + b + nn), slice(1 + b + nn, 4 + b + nn), slice(4 + b + nn, None); A = T[wit + "_A"]; own[wit] = M[0, 0] - 2 * A @ M[B, 0] + np.einsum("ij,ij->i", A @ M[B, B], A); c0 += own[wit]; MN = M[N][:, B] * sc[:, None]; nT += (M[N, 0] * sc)[None] - A @ MN.T; NN += M[N, N] * np.outer(sc, sc); cH += M[0, 0] - 2 * M[H, 0] + np.diag(M[H, H]); nH += (M[N, 0] * sc)[None] - (M[N][:, H] * sc[:, None]).T; Cs.append((wit, M, B, N, H, C))
    Ni = np.linalg.inv(NN); chi = c0 - np.einsum("ij,ij->i", nT @ Ni, nT); hal = cH - np.einsum("ij,ij->i", nH @ Ni, nH)
    if straight:
        def drops(n_, f): cy = np.concatenate([M[C, 0][None] - f(wit, M, B, H, C) for wit, M, B, N, H, C in Cs], 1); CN = np.concatenate([M[C][:, N] * sc[None] for _, M, B, N, H, C in Cs]); K = -CN @ Ni @ CN.T; i = 0; u = cy - n_ @ Ni @ CN.T; return u, K
        u, K = drops(nT, lambda w, M, B, H, C: T[w + "_A"] @ M[B][:, C]); uh, _ = drops(nH, lambda w, M, B, H, C: M[H][:, C]); i = 0
        for _, M, B, N, H, C in Cs: n_ = M[C, C].shape[0]; K[i:i + n_, i:i + n_] += M[C, C]; i += n_
        ok = np.diag(K) > 1e-6 * np.diag(K).max(); q = np.linalg.pinv(K[np.ix_(ok, ok)], rcond=1e-9, hermitian=True); chi, hal = [np.einsum("ij,ij->i", a[:, ok] @ q, a[:, ok]) for a in (u, uh)]
    nk = len(KINDS); kd = g[:, 0].astype(int); best = np.array([np.where(kd == j, chi, np.inf).argmin() for j in range(nk)]); same = (kd < nk) & (g[:, 1] == g[:, 2]); con = int(np.where(same, chi, np.inf).argmin()); S = np.r_[chi[best] + 4, chi[con] + 2]; top = int(S.argmin()); th = np.r_[best, con][top]
    def slopes(at=None, halo=None):
        """free slope in every cell beside this forecast: drop in chi-square, slopes, errors"""
        cy, CC, CN = [], [], []
        for wit, M, B, N, H, C in Cs: a = T[wit + "_A"][at] if halo is None else None; cy.append(M[C, 0] - (M[C][:, B] @ a if halo is None else M[C][:, H][:, halo])); CC.append(M[C, C]); CN.append(M[C][:, N] * sc[None])
        n = sum(len(c) for c in cy); K = np.zeros((n, n)); i = 0
        for c in CC: K[i:i + len(c), i:i + len(c)] = c; i += len(c)
        CN = np.concatenate(CN); u = np.concatenate(cy) - CN @ Ni @ (nT[at] if halo is None else nH[halo]); K = K - CN @ Ni @ CN.T; ok = np.diag(K) > 1e-6 * np.diag(K).max(); K = K[np.ix_(ok, ok)]; q = np.linalg.pinv(K, rcond=1e-9, hermitian=True); b = q @ u[ok]; full = np.full(n, np.nan); full[ok] = b; e = np.full(n, np.nan); e[ok] = np.sqrt(np.diag(q)); return float(b @ u[ok]), int(ok.sum()), full, e
    z = lambda d, n: float(norm.isf(np.clip(CHI.sf(d, n), 1e-300, 1) / 2)); dr, n, *_ = slopes(th); miss = z(dr, n - (2 if top < nk else 1)); GR = {}
    for j, (_, gr) in enumerate(KINDS): GR[gr] = min(GR.get(gr, np.inf), S[j])
    lo = min(GR.values()); left = [q for q in ("PLACE", "GALAXY", "PULL") if GR[q] - lo <= 4]
    if miss > 3: word = "NO SINGLE SCALE MAKES THIS RUN"
    elif S[-1] - S[:-1].min() <= 4: word = "NO SCALE CALLED FOR"
    else: word = "IT RUNS WITH THE " + left[0] if len(left) == 1 else "LEFT: %s OR %s" % tuple(left) if len(left) == 2 else "CANNOT TELL"
    return dict(word=word, chi=chi, S=S, best=best, con=con, hal=hal, miss=miss, drop=dr, n=n, GR=GR, own=own, slopes=slopes, z=z, th=th, left=left)
def masks(I, **o):
    k = dict(wid=np.ones(len(I["wid_r"]), bool), cur=np.ones(len(I["cur_r"]), bool), com=np.ones(len(I["com_R"]), bool)); d = I["cur_id"]
    if I["heavy"]: k["wid"] &= I["wid_mb"] < 11.5 + .2; k["cur"] &= I["cur_mb"][d] < 11.8
    if "src" in o: k["wid"] &= I["wid_src"] == o["src"]
    if "low" in o: k["wid"] &= I["wid_mb"] >= o["low"]; k["cur"] &= I["cur_mb"][d] >= o["low"]
    if "top" in o: k["wid"] &= I["wid_mb"] < o["top"]
    if "red" in o: k["wid"] &= ~I["wid_red"]
    if "sparc" in o: k["cur"] &= I["curd_src"][d] == 0
    if "inner" in o: k["cur"] &= I["cur_u"] >= .6
    if "far" in o: k["com"] &= I["comh_far"][I["com_h"]]
    if "sep" in o: k["com"] &= I["com_sep"] > o["sep"]
    return k
def run(foot, Y, var="base", wits=WIT, scale=None, straight=False, **o):
    I = load(var == "heavy"); T = tab(var, foot); k = masks(I, **o); W = {w: gram(I, T, w, Y[w], k[w]) for w in wits}; return judge(T, W, scale, straight), W
def show(R, foot, var="base"):
    T = tab(var, foot); g = T["grid"]; f = (lambda a: 4 * expit(a) - 1) if var == "wide" else expit; lo = R["S"].min(); E = T["ends"]
    for j, (k, gr) in enumerate(KINDS): q = g[R["best"][j]]; say("   %-8s %-6s chi-square %8.1f  with its price above the best %5.1f | w %.2f at the low end (log X %.2f), %.2f at the high end (%.2f)" % (k, gr, R["chi"][R["best"][j]], R["S"][j] - lo, f(q[1]), E[j][0], f(q[2]), E[j][1]))
    say("   constant        chi-square %8.1f  with its price above the best %5.1f | w %.2f" % (R["chi"][R["con"]], R["S"][-1] - lo, f(g[R["con"]][1]))); say("   ordinary halos by star mass, no free number, above the best: " + ", ".join("%s %+.1f (misses by %.1f)" % (h, R["hal"][i] - lo, R["z"](*R["slopes"](halo=i)[:2])) for i, h in enumerate(HALO))); say("   the best of all against %d free slopes: %.1f, a miss of %.1f errors" % (R["n"], R["drop"], R["miss"]))
# ------------------------------------------------------------------ made-up skies
TRUTH = {"length, sharp": ("length", 1.18, 1.32), "length, gentle": ("length", .8, 2.0), "time, sharp": ("time", -.95, -.8), "density, sharp": ("density", 6.55, 6.1), "speed, sharp": ("speed", 1.93, 2.03), "speed, gentle": ("speed", 1.7, 2.3), "mass, sharp": ("mass", 9.6, 9.9), "mass, gentle": ("mass", 8.7, 10.9), "pull, sharp": ("pull", 7.85, 7.6), "pull, gentle": ("pull", 8.5, 7.0), "constant 0.3": .3, "constant 1": 1., "halos, Moster": 0, "halos, lensing": 1}   # w is 1 at the first place and 0 at the second, a straight ramp between (the page's shape, not this program's)
def planted(I, wit, a0, t):
    if isinstance(t, int): return tab("base", "canonical")[wit + "_H"][:, t] + tab("base", "canonical")[wit + "_ref"]
    if isinstance(t, float): return flat(I, wit, a0, t)
    N = nodes(I, wit, a0); return collect(I, wit, N, [np.clip((ell(t[0], *q[1:], a0) - t[2]) / (t[1] - t[2]), 0, 1) for q in N], a0)
def sky(I, T, f, rg):
    """one sky: the truth, common errors drawn from their sizes, each disc's and ring's own errors with a tail of bad ones, strangers among the companions"""
    e = rg.normal(size=len(NUI)); Y = {}; n = len(f["wid"]); Y["wid"] = f["wid"] + T["wid_N"] @ e + rg.normal(size=n) * np.where(rg.random(n) < .1, .2, .075); y = f["cur"] + T["cur_N"] @ e; u = I["cur_u"]; ids, st = np.unique(I["cur_id"], return_index=True); st = np.r_[st, len(u)]
    if "cur_L" not in T: al = np.ones(len(u), bool); T["cur_L"] = [np.linalg.cholesky(cov(I, T, m, al, slice(a, b), u)) for m, a, b in zip(ids, st[:-1], st[1:])]
    for L, a, b in zip(T["cur_L"], st[:-1], st[1:]): y[a:b] += L @ rg.normal(size=b - a) * (2.5 if rg.random() < .07 else 1.)
    Y["cur"] = y; s = 10 ** (f["com"] + T["com_N"] @ e + (.10 * rg.normal(size=len(I["comh_ms"])))[I["com_h"]]); n = len(s); v = rg.normal(size=n) * np.sqrt(s * s + EV ** 2); bg = (rg.random(n) < .17) | (abs(v) > WIN); Y["com"] = np.where(bg, rg.uniform(-WIN, WIN, n), v); return Y
def skies(foot, seed, M):
    I = prep(load()); T = tab("base", foot); a0 = A0[foot]; rg = np.random.default_rng(seed); O = {}
    for n, t in TRUTH.items():
        f = {w: planted(I, w, a0, t) for w in WIT}
        for _ in range(M): R, W = run(foot, sky(I, T, f, rg)); q = T["grid"]; O.setdefault(n, []).append(dict(word=R["word"], S=R["S"].tolist(), miss=R["miss"], drop=R["drop"], hal=R["hal"].tolist(), con=float(expit(q[R["con"]][1])), at=[expit(q[b][1:]).tolist() for b in R["best"]], kappa=[W["cur"]["note"]["own"], W["com"]["note"]["own"]]))
        print(foot, n, [o["word"] for o in O[n]][:6], flush=True)
    json.dump(O, open(os.path.join(EXT, "wks1b_skies_%s_%d.json" % (foot, seed)), "w"))
def power():
    for foot in A0:
        O = {}
        for p in sorted(glob.glob(os.path.join(EXT, "wks1b_skies_%s_*.json" % foot))):
            for k, v in json.load(open(p)).items(): O.setdefault(k, []).extend(v)
        if not O: continue
        say("%s, made-up speeds only, %d skies of each truth. Words in per cent; 'kept': the true group is within 4 of the best group" % (foot, len(next(iter(O.values())))))
        for k, v in O.items():
            w = [o["word"] for o in v]; c = sorted(set(w), key=lambda a: -w.count(a)); gr = dict(KINDS).get(k.split(",")[0]); S = np.array([o["S"] for o in v]); G_ = {g: S[:, [j for j, (_, q) in enumerate(KINDS) if q == g]].min(1) for g in ("PLACE", "GALAXY", "PULL")}; lo = np.min(list(G_.values()), 0); kept = "" if gr is None else " | kept %3.0f" % (100 * np.mean(G_[gr] - lo <= 4)); hal = np.array([o["hal"] for o in v]) - S.min(1)[:, None]; say("  %-16s" % k + "; ".join("%s %.0f" % (a, 100 * w.count(a) / len(w)) for a in c) + kept + " | miss above 3 errors %.0f, middle miss %.1f, best constant %.2f, halos (Moster, lensing) above the best scale %+.0f %+.0f" % (100 * np.mean([o["miss"] > 3 for o in v]), np.median([o["miss"] for o in v]), np.median([o["con"] for o in v]), *np.median(hal, 0)[:2]))
    say(END); open(os.path.join(MY, "wks1b_power.out"), "w").write("\n".join(OUT) + "\n")
# ------------------------------------------------------------------ the reading
ROWS = [("FASHI's widths out", dict(src=1)), ("ALFALFA's widths out", dict(src=0)), ("all widths out", dict(wits=("cur", "com"))), ("measured curves out", dict(wits=("wid", "com"))), ("companions out", dict(wits=("wid", "cur"))), ("SPARC's curves alone", dict(sparc=1)), ("discs below 10^9 out", dict(low=9.)), ("width discs above 10^11 out", dict(top=11.)), ("rings inside 0.6 of the last out", dict(inner=1)), ("hosts with nothing big within 1,000 kpc", dict(far=1)), ("companions beyond 4 arcmin", dict(sep=240.)), ("red discs out of FASHI", dict(red=1)), ("all stars 0.2 dex heavier", dict(var="heavy")), ("weight from -1 to 3", dict(var="wide")), ("weight on all the gas's pull", dict(var="all")), ("star masses lean twice as much", dict(scale=("lean", 2.))), ("no gap between the surveys", dict(scale=("gap", 0.))), ("twice the gap", dict(scale=("gap", 2.))), ("only straight slopes on gas share speak", dict(straight=True))]
def scaled(s):
    v = np.ones(len(NUI))
    if s: v[2 if s[0] == "lean" else slice(14, 26)] = s[1]
    return v
def sealed():
    p = os.path.join(MY, "SEAL.json"); s = json.load(open(p)) if os.path.exists(p) else {}
    if any(s.get(f) != hashlib.sha256(open(os.path.join(MY, f), "rb").read()).hexdigest() for f in ("RULES_B.md", "wks1b.py")): sys.exit("not sealed: nothing is read")
    z = np.load(ST("speeds")); return {k: z[k] for k in z.files}
def clean(R): return {k: (v.tolist() if hasattr(v, "tolist") else v) for k, v in R.items() if k in ("word", "S", "best", "con", "hal", "miss", "drop", "n", "GR", "left")}
def read(foot):
    Y = sealed(); R, W = run(foot, Y); say("== %s: %s" % (foot, R["word"])); show(R, foot); say("   scales found: " + "; ".join("%s %s" % (w, {k: np.round(v, 3).tolist() for k, v in W[w]["note"].items()}) for w in W)); json.dump(clean(R), open(os.path.join(MY, "wks1b_read_%s.json" % foot), "w"), indent=1); fin("read_" + foot)
def rows(foot):
    Y = sealed(); base = json.load(open(os.path.join(MY, "wks1b_read_%s.json" % foot)))["word"]; n = 0; say("%s: word %s" % (foot, base))
    for name, o in ROWS: o = dict(o); s = o.pop("scale", None); R, _ = run(foot, Y, scale=scaled(s), **o); lo = R["S"].min(); ch = R["word"] != base; n += ch; say("  %-40s %-32s above the best: place %4.1f galaxy %4.1f pull %4.1f constant %4.1f | miss %.1f | Moster %+5.1f lensing %+5.1f%s" % (name, R["word"], *[R["GR"][q] - lo for q in ("PLACE", "GALAXY", "PULL")], R["S"][-1] - lo, R["miss"], R["hal"][0] - lo, R["hal"][1] - lo, "   <- changes" if ch else ""))
    say("%s: %d of %d counted rows change the word: %s" % (foot, n, len(ROWS), "FRAGILE" if n else "NOT FRAGILE")); fin("rows_" + foot)
def after(foot):
    """no votes: what each witness says of each kind, the free slopes, the best q"""
    Y = sealed(); R, W = run(foot, Y); T = tab("base", foot); g = T["grid"]; kd = g[:, 0].astype(int); lo = R["S"].min(); say("== %s, after the word, no votes" % foot)
    chi = np.array([np.where(kd == len(KINDS) + p, R["chi"], np.inf).min() for p in range(len(PHI))]); say("best q in r ~ M^q (chi-square above its own best): " + "; ".join("q %s %.1f" % ("%+.2f" % math.tan(p) if abs(math.cos(p)) > .02 else "endless", c - chi.min()) for p, c in zip(PHI, chi)))
    d, n, b, e = R["slopes"](R["con"]); r = [T[w + "_A"][R["con"]] for w in W]; say("free slopes of the miss on gas share beside the best constant weight (value, error): widths FASHI " + " ".join("%+.3f(%.3f)" % q for q in zip(b[:6], e[:6])) + " | ALFALFA " + " ".join("%+.3f(%.3f)" % q for q in zip(b[6:12], e[6:12]))); say("   curves, by mass step then place: " + " | ".join(" ".join("%+.3f(%.3f)" % q for q in zip(b[12 + 5 * j:17 + 5 * j], e[12 + 5 * j:17 + 5 * j])) for j in range(4)) + " | companions light in, light out, heavy in, heavy out " + " ".join("%+.3f(%.3f)" % q for q in zip(b[32:], e[32:])))
    for wits in (("wid",), ("cur",), ("com",)): q = judge(T, {w: W[w] for w in wits}); l = q["S"].min(); say("  %s alone: %s; above its best: " % (wits[0], q["word"]) + ", ".join("%s %.1f" % (k, s - l) for (k, _), s in zip(KINDS, q["S"])) + ", constant %.1f (w %.2f), Moster %+.1f, lensing %+.1f, Behroozi %+.1f" % (q["S"][-1] - l, expit(g[q["con"]][1]), *(q["hal"] - l)))
    fin("after_" + foot)
def fin(n): say(END); open(os.path.join(MY, "wks1b_%s.out" % n), "w").write("\n".join(OUT) + "\n")
if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "inputs": inputs()
    if a[0] == "table": table(a[1], a[2], float(a[3]))
    if a[0] == "join": join(a[1], a[2])
    if a[0] == "skies": skies(a[1], int(a[2]), int(a[3]))
    if a[0] == "power": power()
    if a[0] in ("read", "rows", "after"): dict(read=read, rows=rows, after=after)[a[0]](a[1])
