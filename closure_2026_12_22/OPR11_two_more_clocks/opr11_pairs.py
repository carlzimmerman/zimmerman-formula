"""OPR11 T2 and S2: lone pairs with a push that has a threshold, or that travels at c_s. WGH1's draws, rows, weights, score; KWH1's runW with another rule for what is left of the push. FROZEN_CRITERIA.md.
python3 -B opr11_pairs.py time | known | thr | fix | own | far | slow1 | slow3 | turned -> opr11_pairs_<mode>.out/.json. Same outside folders as kwh1_pairs.py. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math, json, time; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); mode = sys.argv[1]
_a = sys.argv; sys.argv = ["x"]; sys.path.insert(0, os.path.join(UP, "KWH1_whole_halo_of_the_soft_clock")); import kwh1_pairs as KP; sys.argv = _a
import numpy as np; from kwh1_pairs import ML, WS, ALPHA, FT, T8, GYR, G, menc, m6, A0K
KPG = 1.0227; AGE = 8.63; X2 = np.array([0., .25, .5, .75, .95, 1.]); Y2 = np.array([1., 1., .98, .88, .62, .62]); LG = []; BAD = 0; OWN = json.load(open(HERE + '/opr11_two.json')); XO = np.r_[0., .5, OWN['d'][3:]]; YO = np.r_[1., .96, OWN['f'][3:]]; YO[XO > 1.3] = 0.      # A1's solved curve; km/s Gyr in kpc; age at z 0.5; FCP1's printed two-body curve
def P(s=""): print(s, flush=True); LG.append(s)
def ck(ok, s):
    global BAD; BAD += not ok; P(("PASS " if ok else "FAIL ") + s)
def reach(M, Rv, b, D0, foot):
    """where the flux of a halo's cold charge falls to D0"""
    lo, hi = np.full(len(b), 1e-1), np.full(len(b), 1e5); acc = D0 * A0K[foot]
    for _ in range(60): m = np.sqrt(lo * hi); up = G * np.maximum(np.maximum(menc(M, Rv, m), b) - b, 0) / m ** 2 > acc; lo, hi = np.where(up, m, lo), np.where(up, hi, m)
    return np.sqrt(lo * hi)
def runX(T, t, foot, kind, par, ton=0., held=None, dt=.004, eps=5., sg=1., **o):
    b1, b2 = 1.3 * 10 ** T["l1"], 1.3 * 10 ** T["l2"]; h6 = (m6(b1, foot), m6(b2, foot)); r, v = T["r"].copy(), T["v"].copy(); n = int(round(t / dt)); h = t / n * GYR
    if kind in ("thr", "fix", "own", "far"): D0 = par / (1 + par); RR = (1.15 if kind == "far" else 1.) * ( reach(T["M1"], T["Rv1"], b1, D0, foot) + reach(T["M2"], T["Rv2"], b2, D0, foot))
    def left(d, i):
        if kind == "all": return np.full(len(d), float(par))
        if kind == "thr": return (d < RR) * 1.
        if kind == "fix": return np.where(d < RR, np.interp(d / RR, X2, Y2), 0.)
        if kind in ("own", "far"): return np.interp(d / RR, XO, YO)
        return (d < par[0] * KPG * max(AGE + i * t / n - par[1], 0.)) * 1.
    def acc(r, i):
        d = np.sqrt((r * r).sum(1)); m1, m2 = np.maximum(menc(T["M1"], T["Rv1"], d), b1), np.maximum(menc(T["M2"], T["Rv2"], d), b2); p = m1 + m2
        if i * t / n >= ton - 1e-9:
            Q1, Q2 = m1 - b1, m2 - b2
            if held is None: q1, q2 = np.minimum(h6[0], d * np.sqrt(A0K[foot] / (G * np.maximum(Q2, 1e6)))), np.minimum(h6[1], d * np.sqrt(A0K[foot] / (G * np.maximum(Q1, 1e6))))
            else: q1 = q2 = np.full(len(d), float(held))
            p = p - sg * left(d, i) * (Q1 * q2 / (1 + q2) + Q2 * q1 / (1 + q1))
        return r * (-G * p / (d * d + eps * eps) / d + ML.OL * ML.H0 ** 2)[:, None]
    a = acc(r, 0)
    for i in range(n): v += .5 * h * a; r += h * v; a = acc(r, i + 1); v += .5 * h * a
    return dict(T, r=r, v=v)
def job(j):
    f, nm, lab, al = j; T = ML.truepairs(); T = dict(T, M1=T["M1"] * al, M2=T["M2"] * al, Rv1=T["Rv1"] * al ** (1 / 3), Rv2=T["Rv2"] * al ** (1 / 3)); o = dict(WS.FR[nm]); b = o.pop("back", False); T = ML.run(T, T8, dt=.004, back=True) if b else T
    q = ML.run(T, T8, mu=None, foot=f, dt=.004) if lab is None else runX(T, T8, f, *lab, sg=-1. if mode == "turned" else 1., **o); return [ML.widths(ML.project(q, seed=5 if k == 0 else 4 + k))[0][0].tolist() for k in WS.SD]
if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor; NP = int(os.environ.get("NPROC", 3)); P(f"rows of the forecast: {list(WS.FR)}")
    if mode == "time": t = time.time(); T = ML.truepairs(); print(len(T["l1"]), "pairs"); job(("canonical", "main", ("thr", .05), 1.)); print(f"one job {time.time() - t:.1f} s"); sys.exit()
    LAB = {"known": [("all", 0.), ("all", 1.), ("all", 1., "turned")], "thr": [("thr", y) for y in (.02, .03, .05, .08, .13, .185)], "fix": [("fix", y) for y in (.02, .03, .05, .08, .13, .185)], "own": [("own", y) for y in (.05, .08, .10, .13, .16, .185)], "far": [("far", y) for y in (.05, .08, .10, .13, .16, .185)], "turned": [("own", .08), ("own", .13)], "slow1": [("slow", (c, 1.)) for c in (3., 4.6, 10., 20.)], "slow3": [("slow", (c, 3.)) for c in (3., 5.5, 10., 20.)]}[mode]; LAB = [l for l in LAB if len(l) == 2]
    J = [(f, n, l, 1.) for f in FT for l in LAB for n in WS.FR] + [(f, "main", l, al) for _, al, _e in ALPHA for f in FT for l in LAB] + [("canonical", "main", None, al) for _, al, _e in ALPHA]
    with ProcessPoolExecutor(NP) as ex: R0 = dict(zip(J, ex.map(job, J)))
    R = {(f, n, l, al, 0, False): v for (f, n, l, al), v in R0.items()}; out = {}
    for f in FT:
        for l in LAB: s, c = KP.grade(R, f, l, 0); w = R[f, "main", l, 1., 0, False][0]; out[f"{f}|{l[1]}"] = s[0]; P(f"{f:9s} {l[0]} {l[1]}: score {s[0]:.2f} ({s[1]}); widths " + " ".join(f"{x:.0f}" for x in w))
    if mode == "known": ck(max(out[f"{f}|0.0"] for f in FT) <= .05, "no push gives no slow fall"); ck(abs(out["canonical|1.0"] - 6.) <= .1 and abs(out["alt|1.0"] - 6.36) <= .1, f"a push that never ends: {out['canonical|1.0']:.2f} / {out['alt|1.0']:.2f} against 6.00 / 6.36")
    P("ALL PASS" if not BAD else f"{BAD} FAIL"); json.dump(out, open(f"{HERE}/opr11_pairs_{mode}.json", "w"), indent=0); open(f"{HERE}/opr11_pairs_{mode}.out", "w").write("\n".join(LG) + "\n"); sys.exit(BAD > 0)
