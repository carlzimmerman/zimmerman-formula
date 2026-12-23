"""FCP1 step 3: lone pairs with a push that ends at a fixed pull. WGH1's draws, rows, weights and score, through KWH1's grade(); the fall is KWH1's runW with only the left-over push replaced by the two-body solution (fcp1_two.npz). FROZEN_CRITERIA.md section 4.
python3 -B fcp1_pairs.py known | run | rows -> fcp1_pairs_*.out, .json. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math; sys.dont_write_bytecode = True; ME = os.path.dirname(os.path.abspath(__file__)); K1 = os.path.join(os.path.dirname(ME), "KWH1_whole_halo_of_the_soft_clock"); _m = sys.argv[1] if len(sys.argv) > 1 else ""; sys.argv = ["x"]; sys.path.insert(0, K1); import kwh1_pairs as KP; from kwh1_pairs import *; LG = []; BAD = 0
Y0 = (.01, .02, .03, .04, .05, .065, .08, .10, .13, .185); KEEP = os.path.join(os.path.dirname(K.STORE), "fcp1", "pair"); os.makedirs(KEEP, exist_ok=True); SHAPE = {"main": (1., 0.), "R x 0.85": (.85, 0.), "R x 1.15": (1.15, 0.), "kept to 1.2": (1., 1.2)}; NONE = {"no zone": (1e-9, 0.), "strict": (1., 0.), "capped": (1., 0.)}
def P(s=""): print(s, flush=True); LG.append(s)
def ck(ok, s):
    global BAD; BAD += not ok; P(("PASS " if ok else "FAIL ") + s)
_z = np.load(ME + "/fcp1_two.npz"); QS, SG, LF = _z["q"], np.r_[0., _z["s"]], np.c_[np.ones(len(_z["q"])), _z["left"]]; _Jj, _Js = np.c_[np.zeros(len(QS)), _z["Jj"]], (QS ** 1.5 + (1 - QS) ** 1.5) * 2 / 3
END_ = []
for i, q in enumerate(QS):      # where the two solutions have the same J: the last joined point, carried on with its own push
    k = np.flatnonzero(np.isfinite(LF[i]))[-1]; s1 = q ** .5 + (1 - q) ** .5; sl = LF[i, k] * q * (1 - q) / (SG[k] * s1) ** 2 * s1; END_.append(SG[k] + (_Js[i] - _Jj[i, k]) / sl); LF[i, k + 1:] = LF[i, k]
END_ = np.array(END_); SU = np.linspace(0, 1.2, 241); TB = np.array([np.interp(SU, SG[SG < 1.3], LF[i][SG < 1.3]) for i in range(len(QS))])
def two(s, q, keep):
    """push over the point rate at s = d/(R1 + R2), q = share of the heavier; keep: joined zone held to that s with 0.5 from 0.98 on (frozen row)"""
    q = np.maximum(q, 1 - q); a = np.interp(q, np.r_[QS, 1.], np.arange(len(QS) + 1.)); a = np.minimum(a, len(QS) - 1.001); i = a.astype(int); u = a - i; b = np.minimum(s / 1.2 * 240, 239.999); j = b.astype(int); v = b - j; o = (1 - u) * ((1 - v) * TB[i, j] + v * TB[i, j + 1]) + u * ((1 - v) * TB[i + 1, j] + v * TB[i + 1, j + 1])
    if keep: return np.where(s > keep, 0., np.where(s > .98, .5, o))
    return np.where(s > (1 - u) * END_[i] + u * END_[i + 1], 0., o)
def zone(M, Rv, b, y0, foot):
    """R: the pull of the cold mass inside it is D0 a0"""
    D0 = y0 / (1 + y0); lo, hi = np.full(len(M), 1.), np.full(len(M), 3e5); f = lambda R: G * np.maximum(menc(M, Rv, R) - b, 0) / R ** 2 - D0 * A0K[foot]
    x = np.geomspace(3e5, 5, 240); F = np.array([f(np.full(len(M), t)) for t in x]); k = np.argmax(F > 0, 0); ok = (F > 0).any(0); hi = np.where(ok, x[np.maximum(k - 1, 0)], 1.); lo = np.where(ok, x[k], .5)
    for _ in range(40): m = np.sqrt(lo * hi); g = f(m) > 0; lo, hi = np.where(g, m, lo), np.where(g, hi, m)
    R = np.sqrt(lo * hi); return R, np.maximum(menc(M, Rv, R) - b, 1.)
def runF(T, t, y0, foot, shape="main", ton=0., held=None, dt=.004, eps=5.):
    """KWH1's runW; l1 = l2 = the two-body push left over"""
    fac, keep = {**SHAPE, **NONE}[shape]; b1, b2 = 1.3 * 10 ** T["l1"], 1.3 * 10 ** T["l2"]; h6 = (m6(b1, foot), m6(b2, foot)); R1, C1 = zone(T["M1"], T["Rv1"], b1, y0, foot); R2, C2 = zone(T["M2"], T["Rv2"], b2, y0, foot); RS = fac * (R1 + R2); sh = C1 / (C1 + C2); r, v = T["r"].copy(), T["v"].copy(); n = int(round(t / dt)); h = t / n * GYR
    def acc(r, i):
        d = np.sqrt((r * r).sum(1)); m1, m2 = np.maximum(menc(T["M1"], T["Rv1"], d), b1), np.maximum(menc(T["M2"], T["Rv2"], d), b2); p = m1 + m2
        if i * t / n >= ton - 1e-9:
            Q1, Q2 = m1 - b1, m2 - b2
            if shape == "strict": Q1, Q2 = np.minimum(Q1, C1), np.minimum(Q2, C2)      # no vote: charge beyond a zone is not pushed
            if shape == "capped": Q1, Q2 = np.minimum(Q1, b1 / y0), np.minimum(Q2, b2 / y0)      # no vote, the blind program's point 1: no more than 1/y0 times the ordinary mass is pushed
            if held is None: q1, q2 = np.minimum(h6[0], d * np.sqrt(A0K[foot] / (G * np.maximum(Q2, 1e6)))), np.minimum(h6[1], d * np.sqrt(A0K[foot] / (G * np.maximum(Q1, 1e6))))
            else: q1 = q2 = np.full(len(d), float(held))
            p = p - two(d / RS, sh, keep) * (Q1 * q2 / (1 + q2) + Q2 * q1 / (1 + q1))
        return r * (-G * p / (d * d + eps * eps) / d + ML.OL * ML.H0 ** 2)[:, None]
    a = acc(r, 0)
    for i in range(n): v += .5 * h * a; r += h * v; a = acc(r, i + 1); v += .5 * h * a
    return dict(T, r=r, v=v)
def jobF(a):
    f, nm, y0, al, sh, _ = a; p = f"{KEEP}/" + "_".join(str(x).replace(" ", "-") for x in a) + ".json"
    if os.path.exists(p): return json.load(open(p))
    T = ML.truepairs(); T = dict(T, M1=T["M1"] * al, M2=T["M2"] * al, Rv1=T["Rv1"] * al ** (1 / 3), Rv2=T["Rv2"] * al ** (1 / 3)); o = dict(WS.FR[nm]); b = o.pop("back", False); T = ML.run(T, T8, dt=.004, back=True) if b else T; q = ML.run(T, T8, mu=None, foot=f, dt=.004) if y0 is None else runF(T, T8, y0, f, sh, **o); w = [ML.widths(ML.project(q, seed=5 if k == 0 else 4 + k))[0][0].tolist() for k in WS.SD]; json.dump(w, open(p + ".tmp", "w")); os.replace(p + ".tmp", p); return w
def do(ys, shapes, tag, NP=int(os.environ.get("NPROC", 5))):
    J = [("canonical", "main", None, al, 0, False) for _, al, _e in ALPHA] + [(f, n, y, 1., s, False) for s in shapes for y in ys for f in FT for n in WS.FR] + [(f, "main", y, al, s, False) for s in shapes for y in ys for _, al, _e in ALPHA for f in FT]
    with ProcessPoolExecutor(NP) as ex: R = dict(zip(J, ex.map(jobF, J)))
    out = {}
    for s in shapes:
        for f in FT: g = [grade(R, f, y, s, False) for y in ys]; out[f"{f}|{s}"] = [x[0][0] for x in g]; P(f"{tag} {s}, {f}: " + " ".join(f"{x[0][0]:.2f}" for x in g) + "; all four counts at the middle y0 " + " ".join(f"{c[0]:.2f}" for c in g[len(g) // 2][1]))
    return out
if __name__ == "__main__":
    P("y0: " + " ".join(f"{y:g}" for y in Y0)); T = ML.truepairs()
    if _m == "known":
        P("zones part at s = " + " ".join(f"{e:.3f}" for e in END_) + " for shares " + " ".join(f"{q:g}" for q in QS)); i = 0; s1 = 2 * .5 ** .5; k = 10; P(f"(c) equal bodies at s 0.5: direct {_z['left'][0, 9]:.4f}")
        for f in FT:
            for y in (.03, .05, .08): R, C = zone(T["M1"], T["Rv1"], 1.3 * 10 ** T["l1"], y, f); R2, C2 = zone(T["M2"], T["Rv2"], 1.3 * 10 ** T["l2"], y, f); d = np.sqrt((T["r"] ** 2).sum(1)); P(f"    {f} y0 {y:g}: zone of the simulated halos, middle {np.median(R):.0f} kpc (16 to 84 per cent {np.percentile(R, 16):.0f} to {np.percentile(R, 84):.0f}); cold mass inside {np.median(C):.2e} Msun; pairs that start with joined zones {100 * (d < R + R2).mean():.0f} per cent")
        a = runF(T, .2, 1e-5, "alt"); b = runT(T, .2, 0., "alt", edge=False, power=0); w = np.abs(a["r"] - b["r"]).max(); ck(w < 1., f"y0 1e-5 against CLF5's push that never ends, 0.2 Gyr: largest difference {w:.2e} kpc")
        a = runF(T, .2, .05, "alt", "no zone"); b = ML.run(T, .2, mu=None, foot="alt", dt=.004); w = np.abs(a["r"] - b["r"]).max(); ck(w < 1e-6, f"zones shrunk to nothing against no push, 0.2 Gyr: {w:.2e} kpc"); c = runF(T, .2, 50., "alt"); w = np.abs(c["r"] - b["r"]).max(1); P(f"    y0 50 is not quite no push (DEPARTURES 1): {(w > .01).sum()} of {len(w)} pairs move otherwise, all inside each other's dense centres")
        o = do((1e-5, 50.), ("main",), "known"); 
        for f, w in (("canonical", 6.00), ("alt", 6.36)): ck(abs(o[f"{f}|main"][0] - w) < .1, f"(b) {f}: a push that never ends {o[f'{f}|main'][0]:.2f}, CLF5 {w}"); P(f"    (b) as frozen, {f}: y0 50 reads {o[f'{f}|main'][1]:.2f}, asked 0 to 0.05 (DEPARTURES 1)")
    else:
        assert "ALL PASS" in open(ME + "/fcp1_pairs_known.out").read(); YS = Y0 if _m in ("run", "strict") else (.05, .065, .08, .10, .13) if _m == "capped" else (.03, .04, .05, .065, .08, .10, .13, .185); P("" if _m == "run" else "rows at y0 " + " ".join(f"{y:g}" for y in YS)); out = do(YS, {"run": ("main",), "rows": tuple(SHAPE)[1:], "strict": ("strict",), "capped": ("capped",)}[_m], "pairs"); json.dump(dict(y0=YS, S=out), open(f"{ME}/fcp1_pairs_{_m}.json", "w"), indent=0)
    P("ALL PASS" if not BAD else f"{BAD} FAIL"); P("Termination line: FCP1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(f"{ME}/fcp1_pairs_{_m}.out", "w").write("\n".join(LG) + "\n"); sys.exit(BAD > 0)
