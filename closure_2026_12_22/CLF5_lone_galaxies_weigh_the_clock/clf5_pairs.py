"""CLF5 step 4: the pairs' score at every mu, for one stiffness and for CLF3's term (section 5; D7, D8). WGH1's published files up to 3.5; its own functions, unedited, at 5, 6.3, 10. No lens shear.
python3 -B clf5_pairs.py [history] -> clf5_pairs[_history].json and .out (history: the term's powers 1.5 and 2 of ADDENDUM_A1, no vote). Needs WGH1_TREE, MGP1_SCRATCH; MGP1B = the working folder of MGP1's blind program with the true area (wgh1_scoreb.npz in it)."""
from clf5_lib import *; from concurrent.futures import ProcessPoolExecutor
W1 = os.path.join(UP, "WGH1_weighed_pairs"); sys.path[:0] = [W1, os.environ["WGH1_TREE"]]; import mgp1_lib as ML
from mgp1_lib import GYR, G, menc, m6, A0 as A0K; ALPHA = (("main", .876, .127), ("blindalpha", .852, .112)); NEW = (5., 6.3, 10.); OLD = (0., .5, .76, .95, 2., 3.5); L = []
z_ = np.linspace(0, 1, 4001); E_ = np.sqrt(.3 * (1 + z_) ** 3 + .7); LB_ = np.r_[0, np.cumsum(.5 * (1 / E_[1:] / (1 + z_[1:]) + 1 / E_[:-1] / (1 + z_[:-1])) * np.diff(z_))] * 977.792 / 70; T8 = 3.8; Zt = lambda t: np.interp(np.interp(.5, z_, LB_) - t, LB_, z_)      # redshift t Gyr after 0.5
_h = np.load(OUTD + "/halos.npz"); LMT, TXT = np.log(_h["MT"]), _h["TX"]
def edgeX(b, mu, foot): return np.interp(2 * np.log(mu / 1e3 * rM(b, foot)), LMT, TXT)                       # charge over ordinary matter inside the halo's own edge
def P(s): print(s, flush=True); L.append(s)
def runT(T, t, mu, foot, ton=0., held=None, dt=.004, power=1.5, edge=True, eps=5.):
    """mgp1_lib.run with a stiffness that follows the redshift and only the charge inside each halo's own edge pushed"""
    b1, b2 = 1.3 * 10 ** T["l1"], 1.3 * 10 ** T["l2"]; h6 = (m6(b1, foot), m6(b2, foot)); r, v = T["r"].copy(), T["v"].copy(); n = int(round(t / dt)); h = t / n * GYR
    def acc(r, i):
        d = np.sqrt((r * r).sum(1)); m1, m2 = np.maximum(menc(T["M1"], T["Rv1"], d), b1), np.maximum(menc(T["M2"], T["Rv2"], d), b2); p = m1 + m2
        if i * t / n >= ton - 1e-9:
            k = mu * (1 + Zt(i * t / n)) ** power if power else mu; Q1, Q2 = m1 - b1, m2 - b2
            if edge: Q1, Q2 = np.minimum(Q1, b1 * edgeX(b1, k, foot)), np.minimum(Q2, b2 * edgeX(b2, k, foot))
            if held is None: q1, q2 = np.minimum(h6[0], d * np.sqrt(A0K[foot] / (G * np.maximum(Q2, 1e6)))), np.minimum(h6[1], d * np.sqrt(A0K[foot] / (G * np.maximum(Q1, 1e6))))
            else: q1 = q2 = np.full(len(d), float(held))
            x = k / 1e3 * d; p = p - (1 + x) * np.exp(-x) * (Q1 * q2 / (1 + q2) + Q2 * q1 / (1 + q1))
        return r * (-G * p / (d * d + eps * eps) / d + ML.OL * ML.H0 ** 2)[:, None]
    a = acc(r, 0)
    for i in range(n): v += .5 * h * a; r += h * v; a = acc(r, i + 1); v += .5 * h * a
    return dict(T, r=r, v=v)
def fcT(a):
    """wgh1_score.fc with runT"""
    f, nm, mu, al, pw = a; T = ML.truepairs(); T = dict(T, M1=T["M1"] * al, M2=T["M2"] * al, Rv1=T["Rv1"] * al ** (1 / 3), Rv2=T["Rv2"] * al ** (1 / 3)); o = dict(WS.FR[nm]); b = o.pop("back", False); T = ML.run(T, T8, dt=.004, back=True) if b else T; q = runT(T, T8, mu, f, power=pw, **o); return [ML.widths(ML.project(q, seed=5 if k == 0 else 4 + k))[0][0].tolist() for k in WS.SD]
import wgh1_score as WS
POW = {"TERM": 1.5, "P1.5": 1.5, "P2": 2.}; HIST = len(sys.argv) > 1 and sys.argv[1] == "history"; KIND = (("P1.5", (6.3, 8., 10.)), ("P2", (6.3, 8., 10.))) if HIST else (("ONE", NEW), ("TERM", MUT)); KGR = KIND if HIST else (("ONE", OLD + NEW), ("TERM", MUT)); TAG = "clf5_pairs_history" if HIST else "clf5_pairs"
def job(j): return WS.fc(j[1:]) if j[0] == "ONE" else fcT(j[1:] + (POW[j[0]],))
def blind(_):
    """MGP1's blind program: new values for one stiffness, and the term"""
    os.chdir(os.environ["MGP1B"]); sys.path.insert(0, os.getcwd()); import replay as RB; PB = np.load("P.npy", allow_pickle=True).item(); Z = RB.dirs(len(PB["x"]), 12); W = lambda q: RB.widths(q[0], q[1], PB["mt"], PB["w"], Z)[0][:, 0]; x, v, _ = RB.run(PB, S=0, T=3.8, dt=.004); s0 = W((x, v)); B = dict(PB); B["x"], B["v"], _ = RB.run(PB, S=0, T=3.8, dt=.004, back=True); sb = W((PB["x"], PB["v"])); o = {}; a0 = RB.acc; st = {}; n = 950
    def acc(x, P_, S, mu, foot, mfix, **k):
        """replay.acc with the term: stiffness by redshift, charge inside the edge only"""
        i = st["i"]; st["i"] += 1; f = {"can": "canonical", "alt": "alt"}[foot]; d = np.sqrt((x ** 2).sum(1) + 1e-6); b1, b2 = P_["b1"], P_["b2"]; M1, M2 = RB.Menc(d, P_["M1"], P_["r1"]), RB.Menc(d, P_["M2"], P_["r2"]); u = mu * (1 + Zt(i * 3.8 / n)) ** st["p"]; Q1, Q2 = np.maximum(M1 - b1, 0), np.maximum(M2 - b2, 0); F = M1 + M2
        if st["e"]: Q1, Q2 = np.minimum(Q1, b1 * edgeX(b1, u, f)), np.minimum(Q2, b2 * edgeX(b2, u, f))
        a = RB.a0u(foot); m1, m2 = (np.minimum(RB.mheld(b, a), d * np.sqrt(a / (RB.G * np.maximum(q, 1e5)))) for b, q in ((b1, Q2), (b2, Q1))) if mfix is None else (mfix, mfix); return x * (-RB.G * (F - (1 + u * d) * np.exp(-u * d) * (Q1 * m2 / (1 + m2) + Q2 * m1 / (1 + m1))) / d ** 3 + 67.8 ** 2 * .693)[:, None]
    tri = lambda ft, m: [W(RB.run(Y, mu=m, foot=ft, T=3.8, dt=.004, **k)) / s for Y, k, s in ((PB, {}, s0), (B, {}, sb), (PB, dict(mfix=3.), s0))]
    for ft in ("can", "alt"):
        for m in () if HIST else NEW: o["ONE", ft, m] = tri(ft, m)
    ref = RB.run(PB, mu=2., foot="can", T=3.8, dt=.004)
    st.update(i=0, p=0., e=False); RB.acc = acc; t = RB.run(PB, mu=2., foot="can", T=3.8, dt=.004); o["check"] = float(np.abs(t[0] - ref[0]).max())
    st.update(e=True)
    def one(Y, ft, m, k, s): st["i"] = 0; return W(RB.run(Y, mu=m, foot=ft, T=3.8, dt=.004, **k)) / s
    for ft in ("can", "alt"):
        for kd, ms in KIND:
          for m in ms if kd in POW else (): st["p"] = POW[kd]; o[kd, ft, m] = [one(Y, ft, m, k, s) for Y, k, s in ((PB, {}, s0), (B, {}, sb), (PB, dict(mfix=3.), s0))]
    return o
def pick(rows):
    """rows: name -> (score, score of the same row without slow fall): the weakest row, its squared excess"""
    n = min(rows, key=lambda k: rows[k][0]); return n, rows[n][0], rows[n][0] ** 2 - rows[n][1] ** 2
if __name__ == "__main__":
    T = ML.truepairs(); a, b = ML.run(T, .8, mu=2., foot="alt", dt=.004), runT(T, .8, 2., "alt", power=0, edge=False); d = np.abs(a["r"] - b["r"]).max(); P(f"{'PASS' if d < 1e-9 else 'FAIL'} runT with a constant stiffness and no edge gives MGP1's run: largest difference {d:.1e} kpc; redshift at start and end {Zt(0.):.3f}, {Zt(T8):.3f}"); assert d < 1e-9
    J = [(k, f, n, m, 1.) for k, ms in KIND for f in FT for n in WS.FR for m in ms] + [(k, f, "main", m, al) for _, al, _e in ALPHA for k, ms in KGR for f in FT for m in ms] + [("ONE", "canonical", "main", None, al) for _, al, _e in ALPHA]
    with ProcessPoolExecutor(int(os.environ.get('NPROC', 4))) as ex: fb = ex.submit(blind, 0); R = dict(zip(J, ex.map(job, J))); BL = fb.result()
    P(f"{'PASS' if BL['check'] < 1e-9 else 'FAIL'} the same for the blind program: {BL['check']:.1e} Mpc"); assert BL["check"] < 1e-9
    z = np.load(os.path.join(EXT, "wgh1", "score.npz")); D, p0 = z["D"], np.log(z["p"]); FRn, DRn = list(WS.FR), list(WS.DR); SD = WS.SD; zb = np.load(os.path.join(os.environ["MGP1B"], "wgh1_scoreb.npz")); rb = [str(x) for x in zb["rows"]]; Db, pb = zb["D"], zb["p"]; MUB = [("can", m) for m in (0., .5, .76, .95, 2., 3.5)] + [("alt", m) for m in (0., .5, .76, .95, 2., 3.5)]; out = {k: {} for k, _ in KGR}; o0 = np.zeros(4); pub = {n: json.load(open(f"{W1}/wgh1_score_{n}.json")) for n, _, _e in ALPHA}; worst = 0.
    for kind, ms in KGR:
        for i, f in enumerate(FT):
            for m in ms:
                c = []
                for nm, al, er in ALPHA:
                    a, s = .5 * math.log(al), .5 * er / al; X = []
                    for k in SD:
                        lp = [(p0[i, r, 1 + OLD.index(m), k] if kind == "ONE" and m in OLD else np.log(R[kind, f, n, m, 1.][k])) - p0[i, r, 0, k] for r, n in enumerate(FRn)]; q = np.log(R[kind, f, "main", m, al][k]) - np.log(R["ONE", "canonical", "main", None, al][k]); N = [WS.score(D[r, k, 0], D[r, k, 1], o0, a, s) for r in range(len(DRn))]
                        X.append(pick({**{n: (WS.score(D[r, k, 0], D[r, k, 1], lp[0], a, s), N[r]) for r, n in enumerate(DRn)}, **{n: (WS.score(D[0, k, 0], D[0, k, 1], lp[r], a, s), N[0]) for r, n in enumerate(FRn) if r}, "halos times alpha": (WS.score(D[0, k, 0], D[0, k, 1], q, a, s), N[0])}))
                    if kind == "ONE" and m in OLD: w = pub[nm][f"{f}|{int(m) if m == int(m) else m}"]; worst = max(worst, abs(w["pub"] - X[0][1]), abs(w["mean"] - np.mean([x[1] for x in X[1:]])))
                    sb = lambda D_, e, p: (lambda y, v: (lambda A: math.sqrt(((y - A) ** 2 / v).sum() + ((A - a) / s) ** 2))(((y / v).sum() + a / s ** 2) / ((1 / v).sum() + 1 / s ** 2)))(np.log(D_) - np.log(p), e ** 2 + .05 ** 2)
                    pp = pb[MUB.index((f[:3], m))] if kind == "ONE" and m in OLD else BL[kind, f[:3], m]; Nb = [sb(Db[r, 0], Db[r, 1], np.ones(4)) for r in range(len(rb))]; y = pick({**{n: (sb(Db[r, 0], Db[r, 1], pp[0]), Nb[r]) for r, n in enumerate(rb)}, "back first": (sb(Db[0, 0], Db[0, 1], pp[1]), Nb[0]), "held 3": (sb(Db[0, 0], Db[0, 1], pp[2]), Nb[0])})
                    c += [(max(X[0][2], 0) ** .5, X[0][1], f"published draw, {X[0][0]}, {nm}"), (max(np.mean([x[2] for x in X[1:]]), 0) ** .5, float(np.mean([x[1] for x in X[1:]])), f"other draws, {nm}"), (max(y[2], 0) ** .5, y[1], f"blind program, {y[0]}, {nm}")]
                b = min(c); out[kind][f"{f}|{m:g}"] = dict(S=float(b[0]), raw=float(b[1]), where=b[2]); P(f"{kind} {f} mu {m:g}: S_pairs {b[0]:.2f} (score {b[1]:.2f}; {b[2]}); all six " + " ".join(f"{x[0]:.2f}" for x in c))
    HIST or P(f"{'PASS' if worst < .06 else 'FAIL'} WGH1's published scores to mu 3.5 come back: largest difference {worst:.3f}"); json.dump(out, open(f"{HERE}/{TAG}.json", "w"), indent=0); open(f"{HERE}/{TAG}.out", "w").write("\n".join(L) + "\n")
