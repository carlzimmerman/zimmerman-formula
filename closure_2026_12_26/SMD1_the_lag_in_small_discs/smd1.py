"""SMD1: do gas-rich small discs turn slower at their edge than the law says, in discs no gas-share lane has read?
nice python3 -W ignore -B smd1.py power      made-up speeds only: what the sample can tell
nice python3 -W ignore -B smd1.py run        the one reading; stops unless FROZEN_CRITERIA.md is committed and unchanged
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, csv, json, math, subprocess; sys.dont_write_bytecode = True; ARG = sys.argv[1:]; sys.argv = sys.argv[:1]
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[k] = "1"
H = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.join(H, "..", ".."); sys.path.insert(0, os.path.join(REPO, "closure_2026_12_22", "APF1_apertif_fresh_outer_speeds"))
import numpy as np, apf1 as P; L10 = np.log10; LAG = -.045; PAD = 1.15; CUT = L10(5e9); GROUP = dict(W=0, S=1, L=2, K=2, T=2, A=3); FOOT = ("canonical", "alt")
def load():
    R = list(csv.DictReader(open(os.path.join(H, "smd1_discs.csv")))); D = {k: np.array([float(r[k]) for r in R]) for k in "log_m log_ms e_ms log_mg D eD inc ei Rd r_last rings beam v2_stars v2_gas shape_canonical shape_alt image_ba".split()}; D["name"] = np.array([r["name"] for r in R]); D["set"] = np.array([r["set"] for r in R]); D["x"] = D["log_mg"] - D["log_ms"]; return D
def cut(D, k): return {a: b[k] for a, b in D.items()}
def pick(D, lo=8., hi=CUT, inc=30., reach=2.): return (D["log_m"] >= lo) & (D["log_m"] < hi) & (D["inc"] >= inc) & (D["inc"] <= 85) & (D["r_last"] >= reach * D["Rd"])
def base(D, f, shape=True): return L10(P.law(D["v2_stars"] + D["v2_gas"], D["r_last"], P.A0[f])) + (D["shape_" + f] if shape else 0.)
def fit(D, y, v, f, opt={}):
    """robust line: one level per group of surveys, one slope with mass, one with gas share"""
    ci = .4343 * np.minimum(np.radians(D["ei"]) / np.tan(np.radians(D["inc"])), .35); fs = 1 / (1 + 10 ** D["x"]); s2 = .05 ** 2 + ci ** 2 + (.4343 * np.minimum(D["eV"] / v, .4)) ** 2 + (.5 * .4343 * D["eD"]) ** 2 + (.25 * fs * D["e_ms"]) ** 2
    if opt.get("even"): s2 = np.full(len(y), .08 ** 2)
    g = np.array([GROUP[s] for s in D["set"]]); g = g * 0 if opt.get("onelevel") else g; A = np.stack([(g == k).astype(float) for k in np.unique(g)] + [D["log_m"] - 9.3, D["x"] - .4], 1); w0 = 1 / s2; w = w0.copy()
    for _ in range(40): c = np.linalg.lstsq(A * np.sqrt(w)[:, None], y * np.sqrt(w), rcond=None)[0]; u = (y - A @ c) * np.sqrt(w0); w = w0 / np.maximum(1, abs(u) / 1.5)
    return c[-1], c[-2]
def sky(D, f, truth, rng, own=.05):
    """the law true in these discs, or leaning by `truth` per tenfold gas over stars; then every number is seen with its error"""
    n = len(D["x"]); z = lambda: rng.normal(size=n); a, b = z() * D["e_ms"], z() * .06; d = z() * .4343 * D["eD"]; ti = np.clip(D["inc"] + z() * D["ei"], 15, 89); v = 10 ** (base(D, f) + truth * (D["x"] - .4) + own * z()) * np.sin(np.radians(ti)) / np.sin(np.radians(D["inc"])); O = dict(D); O["v2_stars"], O["v2_gas"] = D["v2_stars"] * 10 ** (a + d), D["v2_gas"] * 10 ** (b + d); O["r_last"] = D["r_last"] * 10 ** d; O["x"] = D["x"] + b - a; O["log_m"] = L10(10 ** (D["log_ms"] + a) + 10 ** (D["log_mg"] + b)) + 2 * d; V = np.maximum(v + z() * D["eV"], 5.); return O, L10(V) - base(O, f), V
def calib(D, f, rng, opt={}, M=300):
    o = [np.array([fit(*(lambda q: (q[0], q[1], q[2]))(sky(D, f, t, rng)), f, opt)[0] for _ in range(M)]) for t in (0., LAG)]; return o
def word(b, c):
    z0, z1 = (b - c[0].mean()) / c[0].std() / PAD, (b - c[1].mean()) / c[1].std() / PAD; return ("LAG SHOWS" if z0 <= -2 and abs(z1) < 2 else "LAG ABSENT" if z1 >= 2 and abs(z0) < 2 else "CANNOT TELL" if abs(z0) < 2 and abs(z1) < 2 else "NEITHER"), z0, z1
def samples(D): return {"Q1 small, below 5e9": pick(D), "Q2 all new, any mass": pick(D, hi=12.)}
def power():
    D = load(); D["eV"] = np.maximum(.05 * 10 ** base(D, "canonical"), 4.); rng = np.random.default_rng(20261226)          # PAD: made-up skies read whole scatter 1.15 times the error a single reading quotes
    for lab, k in list(samples(D).items()) + [("  of these 1e9 to 5e9", pick(D, lo=9.)), ("  below 1e9", pick(D, hi=9.))]:
        E = cut(D, k); print("%s: %d discs %s; gas share 5/50/95 %s; tilt %s" % (lab, k.sum(), {s: int((E["set"] == s).sum()) for s in "WSLKTA"}, np.round(np.percentile(E["x"], (5, 50, 95)), 2), np.round(np.percentile(E["inc"], (5, 50, 95)))))
        for f in FOOT[: 2 if lab[0] == "Q" else 1]:
            c = calib(E, f, rng); w = [[word(b, c)[0] for b in q] for q in c]; print("   %s: law true reads %+.3f +- %.3f, lag true reads %+.3f +- %.3f; words if law true %s; if lag true %s" % (f, c[0].mean(), c[0].std(), c[1].mean(), c[1].std(), *[{t: round(q.count(t) / len(q), 2) for t in ("LAG SHOWS", "LAG ABSENT", "CANNOT TELL", "NEITHER")} for q in w]))
OG = {0: "SPARC", 1: "oldAp", 2: "oldWal"}; GROUP.update({v: 4 + k for k, v in OG.items()})
def before():
    """small discs of RGO1's store, last ring only: read before by several lanes, never fresh"""
    R = np.load(os.path.join(REPO, "_external_data", "rgo1_rings.npz"), allow_pickle=True); n = len(R["ms"]); e = np.array([np.where(R["id"] == j)[0][np.argmax(R["r"][R["id"] == j])] for j in range(n)]); s = R["src"].astype(int)
    D = dict(log_m=L10(10 ** R["ms"] + 10 ** R["mg"]), log_ms=R["ms"], e_ms=np.where(s == 0, .10, .15), log_mg=R["mg"], D=np.ones(n), eD=R["eD"], inc=R["inc"], ei=np.maximum(R["ei"], 3.), Rd=R["Rd"], r_last=R["r"][e], rings=np.full(n, 9.), beam=R["beam"], v2_stars=R["st"][e], v2_gas=R["gs"][e], shape_canonical=R["shc"][e], shape_alt=R["sha"][e], image_ba=np.full(n, np.nan), name=np.array([str(x) for x in R["name"]]), set=np.array([OG[k] for k in s]), x=R["mg"] - R["ms"]); k = (R["inter"] == 0); D["V"], D["eV"] = R["V"][e], R["eV"][e]; return cut(D, k)
def join(A, B): return {k: np.concatenate([A[k], B[k]]) for k in A if k in B}
def spread(D, y, v, opt):
    f0 = "canonical"; g = np.array([GROUP[s] for s in D["set"]]); A = np.stack([(g == k).astype(float) for k in np.unique(g)] + [D["log_m"] - 9.3, D["x"] - .4], 1); w = np.ones(len(y))
    for _ in range(30): c = np.linalg.lstsq(A * np.sqrt(w)[:, None], y * np.sqrt(w), rcond=None)[0]; u = y - A @ c; t = max(1.4826 * np.median(abs(u)), 1e-3); w = 1 / np.maximum(1, abs(u) / 1.5 / t)
    return t
def read(D, f, rng, opt={}, M=300):
    """one reading: slope, own scatter matched so that made-up discs scatter as the real ones, then the word"""
    sh = not opt.get("simple"); D = dict(D)
    if not sh: D["shape_" + f] = D["shape_" + f] * 0
    y = L10(np.maximum(D["V"], 1.)) - base(D, f); b, bm = fit(D, y, np.maximum(D["V"], 5.), f, opt); t = spread(D, y, D["V"], opt); own = [.02, .05, .08, .12, .17]; q = [np.mean([(lambda s: spread(s[0], s[1], s[2], opt))(sky(D, f, 0., rng, o)) for _ in range(12)]) for o in own]; o = float(np.interp(t, q, own)) if t < q[-1] else own[-1]
    c = [np.array([fit(*sky(D, f, tr, rng, o), f, opt)[0] for _ in range(M)]) for tr in (0., LAG)]; w, z0, z1 = word(b, c); return dict(n=len(y), raw=b, slope=b - c[0].mean(), err=c[0].std() * PAD, law=z0, lag=z1, word=w, own=o, scatter=t, level=float(np.median(y)), mass=bm)
def rows(D):
    """the counted ways; each gives a changed table"""
    ch = lambda **k: dict(D, **k); st = lambda d: ch(v2_stars=D["v2_stars"] * 10 ** d, x=D["x"] - d, log_m=L10(10 ** (D["log_ms"] + d) + 10 ** D["log_mg"]), log_ms=D["log_ms"] + d); W = D["set"] == "W"; im = np.degrees(np.arccos(np.sqrt(np.clip((D["image_ba"] ** 2 - .04) / .96, 0, 1)))); full = np.ones(len(W), bool)
    R = {"without WALLABY": (D, ~W, {}), "without the WHISP dwarfs": (D, D["set"] != "S", {}), "without the nearest dwarfs": (D, ~np.isin(D["set"], list("LKT")), {}), "without the Apertif dwarfs": (D, D["set"] != "A", {}), "tilt from 40 degrees": (D, D["inc"] >= 40, {}), "last ring from 3 disc lengths": (D, D["r_last"] >= 3 * D["Rd"], {}), "last ring from 3 beams (WALLABY)": (D, ~W | (D["r_last"] >= 3 * D["beam"]), {}), "image and gas tilt within 15 degrees (WALLABY)": (D, ~W | (abs(im - D["inc"]) <= 15), {}), "one level for all surveys": (D, full, dict(onelevel=1)), "every disc counts the same": (D, full, dict(even=1)), "law's simple form": (D, full, dict(simple=1)), "stars 0.15 dex lighter": (st(-.15), full, {}), "stars 0.15 dex heavier": (st(.15), full, {})}; return R
def run():
    q = lambda *a: subprocess.run(["git", "-C", H, *a], capture_output=True, text=True).stdout.strip(); assert q("log", "-1", "--format=%h", "--", "FROZEN_CRITERIA.md") and not q("status", "--porcelain", "--", "FROZEN_CRITERIA.md", "smd1.py", "smd1_discs.csv"), "rules, program or table not committed: nothing is read"
    D = load(); S = {r["name"]: r for r in csv.DictReader(open(os.path.join(REPO, "_external_data", "smd1", "speeds.csv")))}; D["V"] = np.array([float(S[n]["V"]) for n in D["name"]]); D["eV"] = np.array([float(S[n]["eV"]) for n in D["name"]]); B = before(); f = ARG[1]; lane = ARG[2] if len(ARG) > 2 else "all"; out = {}
    say = lambda t, r: print("  %-48s n %3d  slope %+.3f +- %.3f  from the law %+.1f, from the lag %+.1f  %-11s own scatter %.2f, level %+.3f, with mass %+.3f" % (t, r["n"], r["slope"], r["err"], r["law"], r["lag"], r["word"], r["own"], r["level"], r["mass"]), flush=True)
    J = join(cut(D, pick(D)), cut(B, pick(B, reach=0))); T = {"Q1": cut(D, pick(D)), "Q2": cut(D, pick(D, hi=12.)), "J": J}
    for name, E in T.items():
        if lane != "all" and name != lane: continue
        rng = np.random.default_rng(20261226 + len(name) + len(E["x"])); m = read(E, f, rng, M=1000); print("[%s] %s" % (f, name)); say("MAIN", m); R = {}
        for t, (e, k, o) in rows(E).items():
            if k.sum() < 15 or k.sum() == len(k) and not o and e is E: continue
            R[t] = read(cut(e, k), f, rng, o); say(t, R[t])
        for t, lo, hi in (("not counted: below 1e9", 8., 9.), ("not counted: 1e9 to 5e9", 9., CUT)):
            k = pick(E, lo, hi, reach=0); 
            if k.sum() > 12: R[t] = read(cut(E, k), f, rng); say(t, R[t])
        bad = [t for t in R if t[:3] != "not" and R[t]["word"] != m["word"]]; print("  WORD %s: %s%s" % (name, m["word"], " FRAGILE (" + "; ".join(bad) + ")" if bad else "")); out[name] = dict(main=m, rows=R, fragile=bad)
    json.dump(out, open(os.path.join(H, "smd1_%s_%s.json" % (f, lane)), "w"), indent=1, default=float)
def check():
    """the program must find a lag it is given, find none where none is, and lose it when gas shares are shuffled"""
    D = load(); D["eV"] = np.maximum(.05 * 10 ** base(D, "canonical"), 4.); D = cut(D, pick(D, hi=12.)); rng = np.random.default_rng(5); o = {}
    for t in (0., -.12): O, y, V = sky(D, "canonical", t, rng); O["V"] = V; o[t] = read(O, "canonical", rng, M=150); print("planted %+.2f: reads %+.3f +- %.3f, %s, own scatter %.3f (planted 0.05)" % (t, o[t]["slope"], o[t]["err"], o[t]["word"], o[t]["own"]))
    b = []
    for _ in range(40): O, y, V = sky(D, "canonical", -.12, rng); O["x"] = rng.permutation(O["x"]); b.append(fit(O, y, V, "canonical")[0])
    print("planted -0.12, gas shares shuffled: %+.3f +- %.3f" % (np.mean(b), np.std(b))); B = before(); k = pick(B, reach=0); print("old small discs that join: %d" % k.sum()); E = join(cut(D, pick(D)), cut(B, k)); c = calib(E, "canonical", rng); print("joined, %d discs: law true %+.3f +- %.3f, lag true %+.3f +- %.3f" % (len(E["x"]), c[0].mean(), c[0].std(), c[1].mean(), c[1].std())); assert abs(o[0.]["law"]) < 3 and o[-.12]["law"] < -3 and abs(np.mean(b)) < .02; print("CHECKS PASS")
def alarm():
    """how often the whole reading, own scatter matched and all, calls the wrong word: alarm <truth> <seed> <skies>"""
    t, sd, N = float(ARG[1]), int(ARG[2]), int(ARG[3]); D0 = load(); D0["eV"] = np.maximum(.05 * 10 ** base(D0, "canonical"), 4.); rng = np.random.default_rng(sd)
    for lab, k in samples(D0).items():
        D = cut(D0, k); W = []; z = []
        for _ in range(N): O, y, V = sky(D, "canonical", t, rng); O["V"] = V; r = read(O, "canonical", rng, M=80); W.append(r["word"]); z.append((r["slope"], r["err"]))
        z = np.array(z); print("truth %+.3f %s: %s; slopes %+.3f +- %.3f, errors quoted %.3f" % (t, lab, {w: W.count(w) for w in sorted(set(W))}, z[:, 0].mean(), z[:, 0].std(), z[:, 1].mean()))
if __name__ == "__main__": dict(power=power, run=run, check=check, alarm=alarm)[ARG[0]]()
