"""DFE1: do the gas-rich ultra-diffuse galaxies lie on the line that ordinary galaxies draw in gas share, or in spread of stars? Rules: FROZEN_CRITERIA.md
clang -O3 -march=native -ffast-math -shared -o ../../_external_data/dfe1/core.dylib core.c      first, once
python3 -W ignore -B dfe1.py build canonical|alt          the widths the law asks for (no width seen is read)
python3 -W ignore -B dfe1.py skies FOOTING FIRST LAST     made-up skies only
python3 -W ignore -B dfe1.py rules                        power and lines from the skies
python3 -W ignore -B dfe1.py run FOOTING ROW...           the reading (refuses unless the rules are committed)
python3 -W ignore -B dfe1.py word                         puts the rows together
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math, subprocess; sys.dont_write_bytecode = True
for k_ in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(k_, "1")
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); W_ = os.path.join(REPO, "_external_data", "dfe1"); sys.path.insert(0, os.path.join(REPO, "closure_2026_12_24", "LWT1_line_width_reading"))
import numpy as np, lwt1_lib as L
from scipy.special import i0e, ndtr
A0 = L.A0; L10 = np.log10; END = "DFE1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."
SG = np.array([4., 6., 8., 10., 12.]); UG = np.linspace(-1.6, .6, 67); DU = UG[1] - UG[0]; NI = 40; CI = (np.arange(NI) + .5) / NI; LSI = .5 * L10(1 - CI ** 2)
# ---------------------------------------------------------------- the widths the law asks for
def build(ft):
    """log10 W50 and W20 of every galaxy in the box at speed x sin(tilt) = 10^u times the law's, for five strengths of the gas's own motion; gas layout = mean of the three SPARC galaxies nearest in mass and gas share; stars an exponential disc of the measured (or usual) size"""
    t = dict(np.load(os.path.join(W_, "table.npz"))); k = (t["mb"] > 8.7) & (t["mb"] < 9.6) & (t["D"] > 25) & (t["D"] < 130) & np.isfinite(t["ba"]) & np.isfinite(t["s"]) & (t["snr"] >= 6.5) & (~t["zhou"] | t["hud"] | t["zhouA"]); t = {a: b[k] for a, b in t.items()}; n = len(t["mb"])
    z = np.isfinite(t["rh"]) & (t["rh"] > .3) & (t["rh"] < 20); X = np.stack([np.ones(n), t["mb"] - 9.2, t["s"] - .8], 1); y = L10(np.where(z, t["rh"], 1)); g = z.copy()
    for _ in range(6): p = np.linalg.lstsq(X[g], y[g], rcond=None)[0]; r = y - X @ p; g = z & (abs(r) < .6)
    Rd = L.KD * np.where(z, t["rh"], 10 ** (X @ p)); don = L.donors("SPARC"); mb, x = L.xof(t["ms"], t["mg"]); pk = L.pick(don, mb, x, 3); w = don["w"][pk].mean(1); w /= w.sum(1, keepdims=True); rh = L.RH(t["mg"] - L.HE)
    v2 = L.curve(t["ms"], t["mg"], Rd, rh, w, A0[ft]); d = np.gradient(np.log(np.maximum(w / L.U[None], 1e-12)), L.DU, axis=1) * L.U[None]; o = L.U > .4; adc = (w * np.maximum(-d, 0) / v2)[:, o].sum(1) / w[:, o].sum(1)      # share of the pull that the gas's own motion holds up, per (km/s)^2
    T = np.empty((2, len(SG), n, len(UG)), np.float32); one = np.ones(n)
    for j, u in enumerate(UG):
        for a, s in enumerate(SG): S = L.line(np.sqrt(v2) * 10 ** u, w, one, s, inst=.01); T[0, a, :, j] = L10(L.width(S, .5)); T[1, a, :, j] = L10(L.width(S, .2))
    np.savez(os.path.join(W_, f"law_{ft}.npz"), T=T, adc=adc, sized=z, vlaw=np.sqrt(v2[:, np.argmin(abs(L.U - 1))]), **t); print(ft, n, "galaxies; law's speed at the hydrogen radius, km/s:", np.round(np.percentile(np.sqrt(v2[:, np.argmin(abs(L.U - 1))]), [5, 50, 95]), 1), "size relation", np.round(p, 3), END)
# ---------------------------------------------------------------- one group of galaxies
class Group:
    def __init__(s, t, k, cols, W=None, ba=None, w20=False, det=True):
        s.n = int(k.sum()); s.k = k; T = t["T"][int(w20)][:, k].astype(float); s.W = (t["W20" if w20 else "W50"] if W is None else W)[k] if W is None or len(W) == len(k) else W; s.eW = t["eW"][k] * (1.4 if w20 else 1.); s.ba = np.clip((t["ba"] if ba is None else ba)[k] if ba is None or len(ba) == len(k) else ba, .05, .995); s.adc = t["adc"][k]; s.snc = t["snc"][k]
        s.X = np.stack([np.ones(s.n)] + [t[c][k] - z for c, z in cols], 1); M = 10 ** T; e = np.hypot(s.eW, .05 * s.W)[None, :, None]; s.E = np.exp(-.5 * ((s.W[None, :, None] - M) / e) ** 2) / e; s.det = det; s.P = np.ascontiguousarray(ndtr(s.snc[None, :, None] / np.sqrt(M) - 6.5).astype(np.float32)); s.E = np.ascontiguousarray(s.E.astype(np.float32)); s.e = 1 - s.ba
        s.out = np.exp(-.5 * ((L10(s.W) - 1.95) / .35) ** 2) / (s.W * 2.3026 * .35)
def rice(e, e0, s): x = e * e0 / s ** 2; return np.log(e / s ** 2) - (e - e0) ** 2 / (2 * s * s) + np.log(i0e(x))
def at(A, u): x = np.clip((u - UG[0]) / DU, 0, len(UG) - 1.001); i = x.astype(int); f = x - i; r = np.arange(len(A))[:, None]; return A[r, i] * (1 - f) + A[r, i + 1] * f
NM = ["scatter", "follow", "turb", "thick", "lean", "eround", "stray"]; LO = np.array([.01, 0, 4, .1, -1, .02, 0]); HI = np.array([.4, 1, 12, .5, 3, .2, .15]); MID = np.array([.08, .7, 8, .25, .3, .07, .03])
MG = np.linspace(.004, .955, 381); _C = [None]
def core():
    if _C[0] is None:
        import ctypes; from numpy.ctypeslib import ndpointer as Q; f = ctypes.CDLL(os.path.join(W_, "core.dylib")).dfe; F, D, i, d = Q(np.float32, flags="C"), Q(np.float64, flags="C"), ctypes.c_int, ctypes.c_double; f.restype = d; f.argtypes = [i, i, i, F, F, F, F, d, F, i, D, D, d, d, D, D, i, D, d, d, D, i]; _C[0] = f
    return _C[0]
def loglike(G, b, th, opt):
    sc, f, sig, q0, g, eq, ep = th; a = min(int((sig - 4) / 2), 3); h = (sig - 4) / 2 - a; dl = G.X @ b; y = np.maximum(1 - G.adc * sig ** 2 * 10 ** (-2 * dl), .05) if opt.get("adc", True) else 1.; s = max(sc, .4 * DU)
    K = np.exp(-.5 * ((UG[:, None] - UG[None]) / s) ** 2); K = (K / K.sum(0, keepdims=True)).T.astype(np.float32); q = np.sqrt(CI ** 2 * (1 - q0 ** 2) + q0 ** 2); w = q ** g; w /= w.sum(); R = np.exp(rice(MG[:, None], 1 - q[None], eq))
    return core()(G.n, len(UG), NI, G.E[a], G.E[a + 1], G.P[a], G.P[a + 1], h, np.ascontiguousarray(K), int(4.5 * s / DU) + 1, np.ascontiguousarray(dl + .5 * L10(y)), LSI, UG[0], DU, w, R, len(MG), (np.clip(G.e, MG[0], MG[-1]) - MG[0]) / (MG[1] - MG[0]), f, ep, G.out, int(G.det))
def fit(G, seed=1, opt=None, nw=32, nstep=500, burn=250):
    """stretch moves; returns middle, half the 16-84 range and 2.5-97.5 of every parameter"""
    opt = opt or {}; m = G.X.shape[1]; lo = np.r_[-1.2, -np.ones(m - 1), LO]; hi = np.r_[.6, np.ones(m - 1), HI]; mid = np.r_[-.08, np.zeros(m - 1), MID]; wid = np.r_[.08, .05 * np.ones(m - 1), .03, .15, 1., .06, .4, .03, .02]; fx = opt.get("fix", {}); rg = np.random.default_rng(seed); tb = opt.get("turb", 8.); d = m + 7
    for a, v in fx.items(): j = m + NM.index(a); lo[j], hi[j], mid[j], wid[j] = v - 1e-9, v + 1e-9, v, 1e-10
    def lp(p):
        if np.any(p < lo) or np.any(p > hi): return -np.inf
        return loglike(G, p[:m], p[m:], opt) - .5 * ((p[m + 2] - tb) / 1.5) ** 2 - .5 * (p[m] / .1) ** 2
    X = np.clip(mid + wid * rg.normal(size=(nw, d)), lo, hi); Lp = np.array([lp(x) for x in X]); ch = []; de = d - len(fx)
    for it in range(nstep):
        for h in (0, 1):
            ot = np.arange(1 - h, nw, 2)
            for k in range(h, nw, 2):
                z = (1 + rg.random()) ** 2 / 2; y = X[rg.choice(ot)]; p = y + z * (X[k] - y); l = lp(p)
                if math.log(rg.random()) < (de - 1) * math.log(z) + l - Lp[k]: X[k], Lp[k] = p, l
        if it >= burn: ch.append(X.copy())
    ch = np.array(ch); c = ch.reshape(-1, d); q = np.percentile(c, [2.5, 16, 50, 84, 97.5], axis=0); half = len(ch) // 2; dr = float(np.max(abs(np.median(ch[:half].reshape(-1, d), 0) - np.median(ch[half:].reshape(-1, d), 0))[:m] / c.std(0)[:m])); return dict(n=G.n, mid=q[2, :m].tolist(), sd=((q[3] - q[1]) / 2)[:m].tolist(), lo=q[0, :m].tolist(), hi=q[4, :m].tolist(), nuis={a: [round(float(q[1, m + j]), 3), round(float(q[2, m + j]), 3), round(float(q[3, m + j]), 3)] for j, a in enumerate(NM)}, drift=dr)
# ---------------------------------------------------------------- the question
OUT = .03                                                                                # what cannot cancel between the two kinds: half-peak widths of faint lines, shapes, flux scale (dex of speed)
def load(ft): t = dict(np.load(os.path.join(W_, f"law_{ft}.npz"))); t["W50"] = t["W"]; t["snc"] = t["snr"] * np.sqrt(t["W"]); return t
def groups(t, com=False, snr=0, dmin=0, bmax=9, flag=False, second=False):
    """U = listed diffuse; O = the others; OS = the others with a size"""
    k = (t["snr"] >= snr) & (t["D"] >= dmin) & (t["ba"] < bmax) & ((t["com"] == 0) | com) & ((not flag) | (t["flag"] == 1)); s = t["sized"] & np.isfinite(t["mue"]) & (t["mue"] > 19) & (t["mue"] < 27); z = t["zhouA"] & np.isfinite(t["ba"]) & (t["snr"] >= snr) & (t["D"] >= dmin) & (t["ba"] < bmax); o = k & ~t["hud"] & ~t["zhouA"]; return (z if second else k & t["hud"]), o, o & s
def centre(t, U): z = (U if np.isfinite(t["mue"][U]).any() else t["hud"] & (t["com"] == 0)) & np.isfinite(t["mue"]); return [("s", float(t["s"][U].mean())), ("mb", float(t["mb"][U].mean())), ("mue", float(t["mue"][z].mean()))]
def verdict(u, o):
    """u = the diffuse ones' level, o = the others' line read at the diffuse ones' place"""
    D = u["mid"][0] - o["mid"][0]; e = math.sqrt(u["sd"][0] ** 2 + o["sd"][0] ** 2 + OUT ** 2); z = D / e; w = "BELOW THE LINE" if z < -LINE else "ON THE LINE" if abs(z) < 2 and D > u["mid"][0] / 2 and u["mid"][0] < -2 * math.hypot(u["sd"][0], OUT) else "CANNOT TELL"; return dict(gap=D, err=e, z=z, word=w)
LINE = 2.5
def lane(a, b): return "ONE LINE IN GAS SHARE" if a == "ON THE LINE" else "CANNOT TELL" if a == "CANNOT TELL" else {"ON THE LINE": "NOT GAS SHARE BUT SPREAD OF STARS", "BELOW THE LINE": "TWO PUZZLES", "CANNOT TELL": "NOT GAS SHARE; SPREAD OF STARS CANNOT TELL"}[b]
def read(t, U, O, OS, seed=1, opt=None, kw=None, kwu=None, **st):
    c = centre(t, U); kw = kw or {}; r = dict(u=fit(Group(t, U, [], **(kwu or kw)), seed, opt, **st), o=fit(Group(t, O, c[:2], **kw), seed, opt, **st), p=fit(Group(t, OS, c, **kw), seed, opt, **st), at=[v for _, v in c]); r["gas"], r["both"] = verdict(r["u"], r["o"]), verdict(r["u"], r["p"]); r["word"] = lane(r["gas"]["word"], r["both"]["word"]); return r
# ---------------------------------------------------------------- made-up skies
TRUE = dict(LAW=("diffuse 0.17 low, all others on the law", lambda s, m, x: 0 * s, -.17), TREND=("diffuse 0.17 low, others with GSH1's trend", lambda s, m, x: -.04 - .06 * (s - .5), -.17), GAS=("one line in gas share through both", lambda s, m, x: -.17 - .15 * (s - 1.12), None), STARS=("one line in spread of stars through both", lambda s, m, x: -.17 - .08 * (x - 24.7), None), HALF=("spread of stars makes half", lambda s, m, x: -.085 - .04 * (x - 24.7), -.17), ALL=("everything on the law", lambda s, m, x: 0 * s, 0.))
def made(t, k, dl, rg, sig):
    """observed widths and shapes of a made-up group on the real galaxies' masses, sizes and noise; its nuisances are drawn at random"""
    j = np.flatnonzero(k); f, q0, g, eq, sc = rg.uniform(.4, 1), rg.uniform(.15, .45), rg.uniform(-.5, 2), rg.uniform(.03, .15), abs(rg.normal(0, .08)) + .02; a = min(int((sig - 4) / 2), 3); h = (sig - 4) / 2 - a; q = np.sqrt(CI ** 2 * (1 - q0 ** 2) + q0 ** 2); w = q ** g; w /= w.sum(); W, B = np.zeros(len(j)), np.zeros(len(j)); todo = np.ones(len(j), bool)
    for _ in range(60):
        n = int(todo.sum())
        if not n: break
        i = j[todo]; c = np.clip(rg.choice(CI, n, p=w) + rg.uniform(-.5, .5, n) / NI, 0, .9999); cg = np.where(rg.random(n) < f, c, rg.random(n) * .9999); d = dl[todo] + sc * rg.normal(size=n); u = d + .5 * L10(np.maximum(1 - t["adc"][i] * sig ** 2 * 10 ** (-2 * d), .05)) + .5 * L10(1 - cg ** 2); T = 10 ** at((1 - h) * t["T"][0][a][i] + h * t["T"][0][a + 1][i], u[:, None])[:, 0]
        e = 1 - np.sqrt(c * c * (1 - q0 ** 2) + q0 ** 2); e = np.hypot(e + eq * rg.normal(size=n), eq * rg.normal(size=n)); ew = np.hypot(t["eW"][i], .05 * T); x = T + ew * rg.normal(size=n); stray = rg.random(n) < .02; x = np.where(stray, 10 ** rg.normal(1.95, .35, n), x); good = (t["snc"][i] / np.sqrt(T) + 0 * x > 6.5) & (x > 12); m = np.flatnonzero(todo)[good]; W[m], B[m] = x[good], np.clip(1 - e[good], .05, .995); todo[m] = False
    W[todo], B[todo] = 40., .5; return W, B
def skies(ft, a, b):
    t = load(ft); U, O, OS = groups(t); f = os.path.join(W_, f"skies_{ft}_{a}.json"); R = []
    for n in range(a, b):
        rg = np.random.default_rng(7000 + n); w = list(TRUE)[n % len(TRUE)]; lab, F, uu = TRUE[w]; sig = float(np.clip(rg.normal(8, 1.5), 5, 11)); W, B = t["W50"].copy(), t["ba"].copy(); X = np.where(np.isfinite(t["mue"]), t["mue"], 23.2); y = F(t["s"], t["mb"], X); ko, ks = np.zeros(len(O), bool), np.zeros(len(O), bool); ko[rg.permutation(np.flatnonzero(O))[:450]] = True; ks[rg.permutation(np.flatnonzero(OS))[:450]] = True
        off = rg.normal(0, OUT)                       # an error common to all diffuse ones, of the size of OUT
        for k, d in ((U, off + (y[U] if uu is None else np.full(int(U.sum()), uu))), (ko | ks, y[ko | ks])): W[k], B[k] = made(t, k, d, rg, sig)
        q = dict(t, W50=W, ba=B); r = read(q, U, ko, ks, seed=n, nw=26, nstep=260, burn=130); r["world"] = w; c = centre(t, U); T0 = float(F(np.array([c[0][1]]), np.array([c[1][1]]), np.array([c[2][1]]))[0]); r["truth"] = [T0 if uu is None else uu, T0]; R.append(r); json.dump(R, open(f, "w")); print(n, w, f"diffuse {r['u']['mid'][0]:+.3f} (true {r['truth'][0]:+.3f}) line {r['o']['mid'][0]:+.3f} plane {r['p']['mid'][0]:+.3f} (true {T0:+.3f}) -> {r['word']}", flush=True)
def rules():
    import glob
    out = []; say = lambda x: (print(x), out.append(x))
    for ft in A0:
        R = [r for f in sorted(glob.glob(os.path.join(W_, f"skies_{ft}_*.json"))) for r in json.load(open(f))]; say(f"== {ft}: {len(R)} made-up skies")
        if not R: continue
        g = np.array([(r["gas"]["gap"] - (r["truth"][0] - r["truth"][1]), r["gas"]["err"], r["both"]["gap"] - (r["truth"][0] - r["truth"][1]), r["both"]["err"], r["world"] in ("LAW", "TREND", "GAS", "ALL")) for r in R]); m = g[:, 4] > 0
        say(f"   gap read less gap planted, middle and spread, against the error quoted: gas share {np.mean(g[m, 0]):+.3f}, {np.std(g[m, 0]):.3f} (quoted {np.mean(g[m, 1]):.3f}); with spread of stars {np.mean(g[:, 2]):+.3f}, {np.std(g[:, 2]):.3f} (quoted {np.mean(g[:, 3]):.3f})")
        for w, (lab, *_x) in TRUE.items():
            q = [r for r in R if r["world"] == w]; c = {}
            for r in q: c[r["word"]] = c.get(r["word"], 0) + 1
            ga = [sum(r[a]["word"] == b for r in q) for a in ("gas", "both") for b in ("ON THE LINE", "BELOW THE LINE", "CANNOT TELL")]; say(f"   {w:5s} {lab:46s} n {len(q):2d}; gas share: on {ga[0]}, below {ga[1]}, cannot tell {ga[2]}; with spread of stars: on {ga[3]}, below {ga[4]}, cannot tell {ga[5]}; " + ", ".join(f"{a} {b}" for a, b in sorted(c.items(), key=lambda x: -x[1])))
    say(END); open(os.path.join(HERE, "dfe1_rules.out"), "w").write("\n".join(out) + "\n")
ROW = {"base": ("as ruled", {}, {}, {}), "shapes": ("axis ratios from own images and the atlas", {}, dict(ba="ba2"), {}), "company": ("others with company kept", dict(com=True), {}, {}), "strong": ("signal to noise 10 up", dict(snr=10), {}, {}), "far": ("beyond 60 Mpc", dict(dmin=60), {}, {}), "tilted": ("axis ratio below 0.7", dict(bmax=.7), {}, {}), "flag": ("best SDSS pictures only", dict(flag=True), {}, {}),
       "calm": ("gas's own motion 6 km/s", {}, {}, dict(turb=6.)), "stirred": ("11 km/s", {}, {}, dict(turb=11.)), "nopress": ("no pressure support", {}, {}, dict(adc=False)), "follow": ("all gas discs lie with the stars", {}, {}, dict(fix=dict(follow=1. - 1e-6))), "thin": ("star discs thin, 0.2", {}, {}, dict(fix=dict(thick=.2))), "thick": ("star discs thick, 0.4", {}, {}, dict(fix=dict(thick=.4))),
       "w20": ("widths at 20 per cent", {}, dict(w20=True), {}), "nofind": ("no weight for being found", {}, dict(det=False), {}), "second": ("Zhou et al.'s galaxies in place of the listed ones", dict(second=True), {}, {})}
def ok(): q = lambda *a: subprocess.run(["git", "-C", HERE, *a], capture_output=True, text=True).stdout.strip(); return bool(q("log", "-1", "--format=%h", "--", "FROZEN_CRITERIA.md")) and not q("status", "--porcelain", "--", "FROZEN_CRITERIA.md", "dfe1.py", "core.c", "dfe1_table.py")
def run(ft, rows):
    if not ok(): sys.exit("the rules are not committed: nothing is read")
    os.makedirs(os.path.join(W_, "run"), exist_ok=True); t = load(ft)
    for r in rows:
        lab, pick, kw, opt = ROW[r]; U, O, OS = groups(t, **pick); kw = dict(kw)
        if kw.get("ba") == "ba2": kw["ba"] = t["ba2"]; z = np.isfinite(t["ba2"]); U, O, OS = U & z, O & z, OS & z
        q = read(t, U, O, OS, seed=5, opt=opt, kw=kw, nw=28, nstep=360 if r != "base" else 700, burn=180 if r != "base" else 300); q["label"] = lab
        if r == "base":
            c = centre(t, U); z = OS & (t["mue"] > 24.3) & (t["rh"] > 1.5); q["alike"] = fit(Group(t, z, c[:2]), 5, opt, nw=28, nstep=600, burn=250); z2 = OS & (t["mue"] < 23.5); q["compact"] = fit(Group(t, z2, c[:2]), 5, opt, nw=28, nstep=400, burn=200); q["inside"] = fit(Group(t, U & np.isfinite(t["mue"]), c), 5, opt, nw=28, nstep=600, burn=250)
        json.dump(q, open(os.path.join(W_, "run", f"{ft}_{r}.json"), "w")); print(ft, r, q["word"], flush=True)
def word():
    out = []; say = lambda x: (print(x), out.append(x)); J = {}
    for ft in A0:
        R = {r: json.load(open(os.path.join(W_, "run", f"{ft}_{r}.json"))) for r in ROW if os.path.exists(os.path.join(W_, "run", f"{ft}_{r}.json"))}; b = R["base"]; J[ft] = R; f = lambda q, i=0: f"{q['mid'][i]:+.3f} +- {q['sd'][i]:.3f}"; say(f"== {ft}   LANE WORD: {b['word']}{', FRAGILE' if any(r['word'] != b['word'] for r in R.values()) else ''}   ({len(R)} rows)"); say(f"   speeds as log10 of seen over the law's; read at log gas over stars {b['at'][0]:.2f}, log ordinary mass {b['at'][1]:.2f}, {b['at'][2]:.2f} mag per arcsec2")
        say(f"   listed diffuse, n {b['u']['n']}: {f(b['u'])}"); say(f"   the others' line there, n {b['o']['n']}: {f(b['o'])}; slope on gas share {f(b['o'], 1)}, on mass {f(b['o'], 2)}"); say(f"   the others' plane there, n {b['p']['n']}: {f(b['p'])}; slope on gas share {f(b['p'], 1)}, on mass {f(b['p'], 2)}, per magnitude of spread {f(b['p'], 3)}")
        say(f"   others as diffuse as the listed ones, n {b['alike']['n']}: {f(b['alike'])}; others with bright discs (below 23.5), n {b['compact']['n']}: {f(b['compact'])}"); say(f"   among the listed ones: slope on gas share {f(b['inside'], 1)}, on mass {f(b['inside'], 2)}, per magnitude {f(b['inside'], 3)}")
        for a in ("u", "o", "p", "alike"): say(f"   nuisances {a:6s} " + "; ".join(f"{k} {v[1]:.2f} ({v[0]:.2f} to {v[2]:.2f})" for k, v in b[a]["nuis"].items()) + f"; drift {b[a]['drift']:.2f}")
        for r, q in R.items(): say(f"   {r:8s} {q['label']:52s} n {q['u']['n']:3d}, {q['o']['n']:4d}: diffuse {q['u']['mid'][0]:+.3f}, line {q['o']['mid'][0]:+.3f}, plane {q['p']['mid'][0]:+.3f}; gap by gas share {q['gas']['gap']:+.3f} +- {q['gas']['err']:.3f} ({q['gas']['z']:+.1f}) {q['gas']['word']}; with spread {q['both']['gap']:+.3f} +- {q['both']['err']:.3f} ({q['both']['z']:+.1f}) {q['both']['word']} -> {q['word']}")
    say(END); open(os.path.join(HERE, "dfe1.out"), "w").write("\n".join(out) + "\n"); json.dump(J, open(os.path.join(HERE, "dfe1.json"), "w"), indent=1)
if __name__ == "__main__":
    c = sys.argv[1]
    if c == "build": build(sys.argv[2])
    elif c == "skies": skies(sys.argv[2], int(sys.argv[3]), int(sys.argv[4]))
    elif c == "rules": rules()
    elif c == "run": run(sys.argv[2], sys.argv[3:])
    elif c == "word": word()
