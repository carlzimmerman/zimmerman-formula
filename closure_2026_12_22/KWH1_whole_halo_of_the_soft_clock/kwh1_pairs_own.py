"""KWH1, after the words, no vote: how firm is the lone pairs' objection? The frozen count pushes all charge of the simulated halos inside the pair's distance. Here each galaxy pushes only the charge its own halo holds: ordinary matter N 10^l and charge X N 10^l as the light of lone galaxies asks for (main row, by star mass, held beyond the four bins). What the pairs weigh beyond that falls freely. Total weight of the pairs as in WGH1.
python3 -B kwh1_pairs_own.py -> kwh1_pairs_own.out, .json. Kinds: whole (kwh1_light_real.json), full (one piece, kwh1_one_piece.json; share = the largest halo without a shell)."""
import sys; _m = sys.argv[1:]; sys.argv = ["x", "none"]
from kwh1_pairs import *; import kwh1_pairs as KP
MID = np.array([10.5, 10.85, 11.1, 11.35]); LR = json.load(open(HERE + "/kwh1_light_real.json"))["rows"]["main"]; OP = json.load(open(HERE + "/kwh1_one_piece.json")); LT = json.load(open(HERE + "/kwh1_light_real.json"))["light"]; _e = {}
def edge(th):
    """largest share without a shell, on ln m"""
    if th not in _e: z = [np.load(f"{K.STORE}/w_{th:g}_{i:03d}.npz")["o"] for i in range(NM_)]; _e[th] = np.log([np.max(np.where((o[:, 3] < 0) & np.isfinite(o[:, 6]), o[:, 6], .3)) for o in z])
    return _e[th]
def nx(kind, f, mu, th, l):
    if kind == "whole": v = LR[f]["W"][f"{mu:g}|{th:g}"]; n = np.exp(np.interp(l, MID, np.log(v["N"]))); return n, np.exp(np.interp(l, MID, np.log(v["X"])))
    n = np.exp(np.interp(l, MID, np.log(OP["fits"][f"{f}|{mu}|{th}|main"]["N"]))); return n, np.exp(np.interp(np.log(mu / 1e3 * rM(n * 10 ** l, f)), LMT, edge(th)))
def runO(T, t, mu, foot, th, kind, ton=0., held=None, dt=.004, power=1.5, eps=5., alone=False):
    (n1, x1), (n2, x2) = nx(kind, foot, mu, th, T["l1"]), nx(kind, foot, mu, th, T["l2"]); b1, b2 = n1 * 10 ** T["l1"], n2 * 10 ** T["l2"]; h6 = (m6(b1, foot), m6(b2, foot)); r1, r2 = rM(b1, foot), rM(b2, foot); r, v = T["r"].copy(), T["v"].copy(); n = int(round(t / dt)); h = t / n * GYR
    def acc(r, i):
        d = np.sqrt((r * r).sum(1)); m1, m2 = np.maximum(menc(T["M1"], T["Rv1"], d), b1), np.maximum(menc(T["M2"], T["Rv2"], d), b2); p = m1 + m2
        if i * t / n >= ton - 1e-9:
            k = mu * (1 + Zt(i * t / n)) ** power / 1e3; Q1, Q2 = np.minimum(m1 - b1, x1 * b1), np.minimum(m2 - b2, x2 * b2)
            if held is None: q1, q2 = np.minimum(h6[0], d * np.sqrt(A0K[foot] / (G * np.maximum(Q2, 1e6)))), np.minimum(h6[1], d * np.sqrt(A0K[foot] / (G * np.maximum(Q1, 1e6))))
            else: q1 = q2 = np.full(len(d), float(held))
            if alone: p = b1 + Q1 + b2 + Q2
            p = p - (lf(th, k * r1, k * d) * Q1 * q2 / (1 + q2) + lf(th, k * r2, k * d) * Q2 * q1 / (1 + q1))
        return r * (-G * p / (d * d + eps * eps) / d + ML.OL * ML.H0 ** 2)[:, None]
    a = acc(r, 0)
    for i in range(n): v += .5 * h * a; r += h * v; a = acc(r, i + 1); v += .5 * h * a
    return dict(T, r=r, v=v)
def job(a):
    f, nm, mu, al, th, kind = a; p = f"{K.STORE}/pair/own_" + "_".join(str(x).replace(" ", "-") for x in a) + ".json"
    if os.path.exists(p): return json.load(open(p))
    if mu is None: return KP.saved((f, nm, None, al, 0, False))
    T = ML.truepairs(); T = dict(T, M1=T["M1"] * al, M2=T["M2"] * al, Rv1=T["Rv1"] * al ** (1 / 3), Rv2=T["Rv2"] * al ** (1 / 3)); o = dict(WS.FR[nm]); b = o.pop("back", False); T = ML.run(T, T8, dt=.004, back=True) if b else T; q = runO(T, T8, mu, f, th, kind, **o); v = [ML.widths(ML.project(q, seed=5 if k == 0 else 4 + k))[0][0].tolist() for k in WS.SD]; json.dump(v, open(p + ".tmp", "w")); os.replace(p + ".tmp", p); return v
def job2(a):
    """the pairs weigh only what their own halos hold: nothing falls freely beside them. No weight of WGH1 enters the model"""
    f, nm, mu, th = a; p = f"{K.STORE}/pair/alone_" + "_".join(str(x).replace(" ", "-") for x in a) + ".json"
    if os.path.exists(p): return json.load(open(p))
    T = ML.truepairs(); o = dict(WS.FR[nm]); b = o.pop("back", False); T = ML.run(T, T8, dt=.004, back=True) if b else T; q = runO(T, T8, mu, f, th, "whole", alone=True, **o); v = [ML.widths(ML.project(q, seed=5 if k == 0 else 4 + k))[0][0].tolist() for k in WS.SD]; json.dump(v, open(p + ".tmp", "w")); os.replace(p + ".tmp", p); return v
CELLS = [("whole", m, th) for th, ms in ((.5, (3.5, 5., 6.3, 8.)), (.8, (3.5, 5.)), (.95, (3.5, 5.))) for m in ms] + [("full", m, th) for th in (.8, .95) for m in (2., 3.5, 5.)]
if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor; [left(th) for th in TH3]
    J = [(f, n, m, 1., th, k) for k, m, th in CELLS for f in FT for n in WS.FR] + [(f, "main", m, al, th, k) for k, m, th in CELLS for f in FT for _, al, _e2 in ALPHA] + [("canonical", "main", None, al, 0, False) for _, al, _e2 in ALPHA]
    AL = [(m, th) for k, m, th in CELLS if k == "whole"]; J2 = [(f, n, m, th) for m, th in AL for f in FT for n in WS.FR]
    with ProcessPoolExecutor(int(os.environ.get("NPROC", 4))) as ex: R = dict(zip(J, ex.map(job, J))); R2 = dict(zip(J2, ex.map(job2, J2)))
    P("kind, mu, theta: light (weakest row) | pairs, own charge (frozen count) | together (frozen)"); out = []; FZ = json.load(open(HERE + "/kwh1_pairs_run.json"))["S"]
    for f in FT:
        for k, m, th in CELLS:
            i = MU7.index(m); s = grade(R, f, m, th, k)[0][0]; li = OP["S"][f"{f}|{th:g}|{'whole' if k == 'whole' else 'Sfull'}"][i]; z = FZ[f"{f}|{th:g}"][i]; T = ML.truepairs(); n, x = nx(k, f, m, th, T["l1"]); out.append((f, k, m, th, li, s, z)); P(f"{f} {k:5s} {m:4g} {th:4g}: {li:5.2f} | {s:.2f} ({z:.2f}) | {math.hypot(li, s):.2f} ({math.hypot(li, z):.2f}); middle N {np.median(n):.2f}, X {np.median(x):.1f}")
    P("\nthe pairs weigh only what their own halos hold (no free charge beside them): pairs | together. The model's widths are taken as they are; the error of the weight, 0.127 / 0.112, is kept")
    z = np.load(os.path.join(EXT, "wgh1", "score.npz")); DD, p0 = z["D"], np.log(z["p"]); FRn, DRn = list(WS.FR), list(WS.DR); o0 = np.zeros(4)
    for f in FT:
        for m, th in AL:
            c = []
            for nm, al, er in ALPHA:
                a, s, X = .5 * math.log(al), .5 * er / al, []
                for k in WS.SD: lp = [np.log(np.array(R2[f, n, m, th][k])) - p0[FT.index(f), r, 0, k] for r, n in enumerate(FRn)]; N = [WS.score(DD[r, k, 0], DD[r, k, 1], o0, a, s) for r in range(len(DRn))]; X.append(pick({**{n: (WS.score(DD[r, k, 0], DD[r, k, 1], lp[0], 0., s), N[r]) for r, n in enumerate(DRn)}, **{n: (WS.score(DD[0, k, 0], DD[0, k, 1], lp[r], 0., s), N[0]) for r, n in enumerate(FRn) if r}}))
                c += [max(X[0][2], 0) ** .5, max(np.mean([x[2] for x in X[1:]]), 0) ** .5]
            s = min(c); li = LT[f][f"{th:g}"][MU7.index(m)]; out.append((f, "alone", m, th, li, s, None)); P(f"{f} {m:4g} {th:4g}: {s:.2f} | {math.hypot(li, s):.2f}")
    json.dump(out, open(HERE + "/kwh1_pairs_own.json", "w"), indent=0); P("Termination line: KWH1; " + K.END); open(HERE + "/kwh1_pairs_own.out", "w").write("\n".join(LG) + "\n")
