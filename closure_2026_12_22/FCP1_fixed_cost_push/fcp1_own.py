"""FCP1, after the words, no vote: the kindest reading of the pairs that this equation allows. Charge outside a zone feels no push and pushes nothing. So let only the halo that light gives each galaxy (mass factor N and share X of the main row at the same y0, on the law) push and set its zone; the rest of the pair's measured weight falls freely.
The opposite side, for balance (argument light): the pair weighs nothing but those halos and their ordinary mass, no loose part at all.
python3 -B fcp1_own.py [light] -> fcp1_own[_light].out, .json"""
import sys, os; LIGHT = "light" in sys.argv or os.environ.get("FCP1_LIGHT") == "1"; os.environ["FCP1_LIGHT"] = "1" if LIGHT else "0"; ME_ = os.path.dirname(os.path.abspath(__file__)); sys.argv = ["x"]; sys.path.insert(0, ME_); import fcp1_pairs as F; from fcp1_pairs import *; LG = []; YS = (.065, .08, .10, .13) if LIGHT else (.05, .065, .08, .10, .13, .185); MID = np.array((10.5, 10.85, 11.1, 11.35)); LI = json.load(open(ME_ + "/fcp1_light_real.json"))
def P(s=""): print(s, flush=True); LG.append(s)
def runO(T, t, y0, foot, ton=0., held=None, dt=.004, eps=5.):
    v_ = LI["rows"]["main"][foot]["y"][f"{y0:g}"]; D0 = y0 / (1 + y0); a0 = A0K[foot]; H = []
    for k in ("1", "2"): l = T["l" + k]; Mb = 10 ** l * np.interp(l, MID, v_["N"]); X = np.exp(np.interp(l, MID, np.log(v_["X"]))); H.append((Mb, X * Mb, np.sqrt(G * X * Mb / (D0 * a0)), np.sqrt(G * Mb / a0)))
    b1, b2 = 1.3 * 10 ** T["l1"], 1.3 * 10 ** T["l2"]; RS = H[0][2] + H[1][2]; sh = H[0][1] / (H[0][1] + H[1][1]); h6 = (m6(b1, foot), m6(b2, foot)); r, v = T["r"].copy(), T["v"].copy(); n = int(round(t / dt)); h = t / n * GYR; inside = lambda d, q: np.minimum(q[0] * (np.sqrt(.25 + (d / q[3]) ** 2) - .5), q[1])
    def acc(r, i):
        d = np.sqrt((r * r).sum(1)); m1, m2 = np.maximum(menc(T["M1"], T["Rv1"], d), b1), np.maximum(menc(T["M2"], T["Rv2"], d), b2)
        if LIGHT: m1, m2 = np.minimum(m1, H[0][0] + inside(d, H[0])), np.minimum(m2, H[1][0] + inside(d, H[1]))
        p = m1 + m2
        if i * t / n >= ton - 1e-9:
            Q1, Q2 = np.minimum(inside(d, H[0]), np.maximum(m1 - b1, 0)), np.minimum(inside(d, H[1]), np.maximum(m2 - b2, 0))
            if held is None: q1, q2 = np.minimum(h6[0], d * np.sqrt(a0 / (G * np.maximum(Q2, 1e6)))), np.minimum(h6[1], d * np.sqrt(a0 / (G * np.maximum(Q1, 1e6))))
            else: q1 = q2 = np.full(len(d), float(held))
            p = p - two(d / RS, sh, 0.) * (Q1 * q2 / (1 + q2) + Q2 * q1 / (1 + q1))
        return r * (-G * p / (d * d + eps * eps) / d + ML.OL * ML.H0 ** 2)[:, None]
    a = acc(r, 0)
    for i in range(n): v += .5 * h * a; r += h * v; a = acc(r, i + 1); v += .5 * h * a
    return dict(T, r=r, v=v), np.median(np.r_[H[0][2], H[1][2]]), np.median(np.r_[H[0][1], H[1][1]])
def jobO(a):
    f, nm, y0, al, sh, _ = a
    if y0 is None: return jobF(a)
    p = f"{KEEP}/own_" + ("light_" if LIGHT else "") + "_".join(str(x).replace(" ", "-") for x in a) + ".json"
    if os.path.exists(p): return json.load(open(p))
    T = ML.truepairs(); T = dict(T, M1=T["M1"] * al, M2=T["M2"] * al, Rv1=T["Rv1"] * al ** (1 / 3), Rv2=T["Rv2"] * al ** (1 / 3)); o = dict(WS.FR[nm]); b = o.pop("back", False); T = ML.run(T, T8, dt=.004, back=True) if b else T; q = runO(T, T8, y0, f, **o)[0]; w = [ML.widths(ML.project(q, seed=5 if k == 0 else 4 + k))[0][0].tolist() for k in WS.SD]; json.dump(w, open(p + ".tmp", "w")); os.replace(p + ".tmp", p); return w
if __name__ == "__main__":
    J = [("canonical", "main", None, al, 0, False) for _, al, _e in ALPHA] + [(f, n, y, 1., "own", False) for y in YS for f in FT for n in WS.FR] + [(f, "main", y, al, "own", False) for y in YS for _, al, _e in ALPHA for f in FT]; out = {}; T = ML.truepairs()
    with ProcessPoolExecutor(int(os.environ.get("NPROC", 4))) as ex: R = dict(zip(J, ex.map(jobO, J)))
    P(("the pair weighs only its own two halos; y0: " if LIGHT else "only the halo that light gives each galaxy pushes; y0: ") + " ".join(f"{y:g}" for y in YS))
    for f in FT:
        g = [grade(R, f, y, "own", False)[0][0] for y in YS]; l = [LI["light"][f][f"{y:g}"] for y in YS]; t = np.hypot(g, l); z = [runO(T, .004, y, f)[1:] for y in YS]; out[f] = dict(pairs=g, together=t.tolist()); P(f"{f}: pairs " + " ".join(f"{x:.2f}" for x in g) + "; with light " + " ".join(f"{x:.2f}" for x in t) + f"; least {t.min():.2f}"); P("    zone, middle, kpc: " + " ".join(f"{x[0]:.0f}" for x in z) + "; cold mass of the halo, Msun: " + " ".join(f"{x[1]:.1e}" for x in z))
    json.dump(dict(y0=YS, own=out), open(ME_ + ("/fcp1_own_light.json" if LIGHT else "/fcp1_own.json"), "w"), indent=0); P("No vote. Termination line: FCP1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(ME_ + ("/fcp1_own_light.out" if LIGHT else "/fcp1_own.out"), "w").write("\n".join(LG) + "\n")
