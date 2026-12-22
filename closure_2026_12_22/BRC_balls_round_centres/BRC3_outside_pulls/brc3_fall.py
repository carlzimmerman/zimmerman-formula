"""BRC3 question 3: do companions of lone galaxies fall as light says? nice -n 10 python3 -W ignore -B brc3_fall.py table | need <foot> <red|blue> | grade. Rules: CANDIDATES.md section 3.
table: the engine's fall of a companion (ordinary matter m_b, cold m m_b held close) toward a host with a counted halo, over the pull on light at the same place: Q(r; host mass). need, grade: CLF4's step B, its own code, read only, with the pull LVM1's law times Q. L = measured light over the light that the speeds call for.
CLF4_SCRATCH holds the output of CLF4's own 'clf4_fall.py speeds'. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math; sys.dont_write_bytecode = True; ARGS = sys.argv[:]; import numpy as np
import brc3_lib as B
MODE = ARGS[1]; C4 = os.path.join(B.REPO, "closure_2026_12_22", "CLF4_moving_galaxy"); SC4 = os.environ.setdefault("CLF4_SCRATCH", os.path.join(B.SC, "clf4")); TAB = os.path.join(SC4, "q_table.npz"); CASE = ("weightless", "m 1", "m 2.6", "tides", "m 2.6, T1 off", "m 2.6, T2 off"); QM = .1
if MODE == "table":
    LGH = np.arange(10.0, 13.51, .25); RT = np.geomspace(15, 1500, 26); O = np.ones((2, len(CASE), len(LGH), len(RT))); X = np.zeros((2, len(LGH), len(RT), 6)); OUT = []
    def P(*a): print(*a, flush=True); OUT.append(" ".join(str(q) for q in a))
    P("BRC3 fall of a companion over the pull on light. Host with a counted halo; companion's ordinary matter one tenth of the host's. Information only; footings never pooled")
    def comp(mb, mc):
        """one Gaussian for the cold held close: the inner part of the counted halo that holds mc"""
        rr = np.geomspace(.05, 1, 400) * B.halo(mb)[2]; c = B.cold(rr, mb); mc = min(mc, c[-1]); return mc, (np.interp(.5 * mc, c, rr) / 1.538) ** 2
    for a, lm in enumerate(LGH):
        M = 10 ** lm; Lh, Sh = B.gauss(M); mb = QM * M; hx = 1.5 * B.halo(M)[2]
        for b, r in enumerate(RT):
            xc = np.array([r, 0, 0.]); host = [np.zeros(3)] * 8; hm = [M] + list(Lh); hv = [2 * B.rd(M) ** 2] + list(Sh); N = B.GK * (M + B.cold(r, M)) / r ** 2; rt = np.geomspace(.02, 1, 300) * B.halo(mb)[2]; ct = B.cold(rt, mb); tid = ct + mb - 2 * rt ** 3 / r ** 3 * (M + B.cold(r, M)); k = int(np.argmax(tid < 0)) if (tid < 0).any() else len(rt) - 1
            def run(ms, mc):
                mcc, vc = comp(ms, mc) if mc > 0 else (0, 1.); p = [xc, xc] if mcc > 0 else [xc]; mu = hm + [ms] + ([mcc] if mcc > 0 else []); va = hv + [2 * B.rd(ms) ** 2] + ([vc] if mcc > 0 else []); ty = [0] + [1] * 7 + [0] + ([1] if mcc > 0 else []); mo = [-1] * 8 + [0] + ([1] if mcc > 0 else []); o = []
                for t, X_ in ((1, 100.), (2, 1.)): F = B.balls(np.array(host + p), mu, va, ty, mo, np.array([np.zeros(3), xc]), t, X_=(X_,), xd=xc, hx=hx, h=.02, eps=.02, rmin=max(1., .03 * r))[0][:, 0, :, 0]; o.append(-F)              # inward
                return o[0], o[1], ms, mcc
            l1, l2, ms, _ = run(1e-7 * M, 0); l1, l2 = l1[:, 0] / ms, l2[:, 0] / ms; light = N + l1 + l2; O[:, 0, a, b] = 1
            for c, mc in ((1, 1. * mb), (2, 2.6 * mb), (3, float(ct[k]))):
                f1, f2, ms, mcc = run(mb, mc); t1, t2 = f1.sum(1) / (ms + mcc), f2.sum(1) / (ms + mcc); O[:, c, a, b] = (N + t1 + t2) / light
                if c == 2: O[:, 4, a, b] = (N + t2) / (N + l2); O[:, 5, a, b] = (N + t1) / (N + l1); X[:, a, b] = np.stack([0 * l1 + N, l1, l2, t1, t2, f1[:, 0] / ms], 1)
    np.savez(TAB + ".tmp.npz", Q=O, LG=LGH, R=RT, X=X); os.replace(TAB + ".tmp.npz", TAB)
    for f, ft in enumerate(B.FEET):
        for lm in (11., 11.5, 12.):
            a = int(np.argmin(abs(LGH - lm))); P(f"\n[{ft}] host 10^{lm:g} Msun of ordinary matter. r kpc: " + " ".join(f"{r:6.0f}" for r in RT[4:21:2]))
            for c, nm in enumerate(CASE[1:], 1): P(f"   Q, {nm:15s}               " + " ".join(f"{q:6.3f}" for q in O[f, c, a, 4:21:2]))
            for j, nm in ((1, "T1 on light over Newton"), (2, "T2 on light over Newton"), (3, "T1 on companion"), (4, "T2 on companion"), (5, "T1 on its stars")): P(f"   {nm:24s}         " + " ".join(f"{q:6.3f}" for q in (X[f, a, :, j] / X[f, a, :, 0])[4:21:2]))
    open(os.path.join(B.HERE, "brc3_fall_table.out"), "w").write("\n".join(OUT) + "\n"); sys.exit()
s = open(os.path.join(C4, "clf4_fall.py")).read(); old = 'OUT = open(os.devnull if MODE == "need" else HERE + ("/clf4_fall_MUTATE.out" if MUT else "/clf4_fall.out"), "w")'; assert old in s; s = s.replace(old, 'OUT = open(os.devnull, "w")'); i = s.index("wd = lambda L, e:"); g = {"__name__": "clf4", "__file__": os.path.join(C4, "clf4_fall.py")}; sys.argv = ["x", "lib"]; exec(compile(s[:i], "clf4_fall", "exec"), g)
CL = ("none",) + CASE[1:]; g["COL"] = [(c, 0.) for c in CL]; RR, LMs, XN, A0, a_law, VAR = (g[k] for k in ("RR", "LMs", "XN", "A0", "a_law", "VAR"))
def pulls(foot):
    Z = np.load(TAB); f = B.FEET.index(foot); o = np.zeros((len(RR), len(CL), len(XN), 4)); lr = np.log(np.clip(RR, Z["R"][0], Z["R"][-1])); LG = Z["LG"]
    for ix, x in enumerate(XN):
        for t in range(4):
            lg = np.clip(math.log10(x) + LMs[t], LG[0], LG[-1] - 1e-9); a = int((lg - LG[0]) / (LG[1] - LG[0])); u = (lg - LG[a]) / (LG[1] - LG[0]); p = a_law(x * 10 ** LMs[t], 0., A0[foot]); o[:, 0, ix, t] = p
            for c in range(1, len(CL)): o[:, c, ix, t] = p * np.interp(lr, np.log(Z["R"]), (1 - u) * Z["Q"][f, c, a] + u * Z["Q"][f, c, a + 1])
    return o
if MODE == "need": f, q = ARGS[2:4]; AC = pulls(f); np.savez(f"{SC4}/brc3_need_{f}_{q}.npz", **{v: g["need"](q, v, AC) for v in VAR}); print("need", f, q, "done"); sys.exit()
OUT = []; BAD = 0
def P(*a): print(*a, flush=True); OUT.append(" ".join(str(q) for q in a))
s2 = s[i:]; exec(compile("from lvm1_grade import Light, cov, je, LT, MO", "imp", "exec"), g); Light, cov, je, LT, MO, light = (g[k] for k in ("Light", "cov", "je", "LT", "MO", "light")); S = Light(); lone = LT["lone"]; R = {}; LC = {}; P("BRC3 companions. L = measured light over the light that the speeds call for if companions fall as this energy says; 1 = no conflict. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED")
for ft in B.FEET:
    NN = {(q, v): z[v] for q in ("red", "blue") for z in [np.load(f"{SC4}/brc3_need_{ft}_{q}.npz")] for v in VAR}; dv = max(abs(NN[q, v][0, 0] / MO[f"lone|{v}|{q}"][0, B.FEET.index(ft)] - 1) for q in ("red", "blue") for v in VAR); ok = dv < .01; BAD += not ok; P(f"\n[{ft}] {'PASS' if ok else 'FAIL'} Q = 1 returns LVM1's star masses: largest difference {dv:.4f} over all rows"); T = {}
    for row, var, keep in [(v, v, None) for v in VAR] + [("hosts below z 0.16", "main", S.z < .16), ("hosts with a companion", "main", LT["comp"])]:
        fL = []
        for q, c in (("red", True), ("blue", False)):
            sel = lone & (S.red == c) & (True if keep is None else keep); key = (ft, row if keep is not None else "all", q)
            if key not in LC: LC[key] = light(S, ft, sel, S.weights(sel, "lone", c))
            fL.append(LC[key])
        for ic, cs in enumerate(CL): o = [fL[iq](NN[q, var][:, ic]) for iq, q in enumerate(("red", "blue"))]; e = [np.hypot(x[1], x[2]) for x in o]; w = 1 / np.array(e) ** 2; L = float((w * [x[0] for x in o]).sum() / w.sum()); T[row, cs] = (L, float(np.hypot(w.sum() ** -.5, .1 * L)), o[0][0], o[1][0])
    rows = list(dict.fromkeys(k[0] for k in T))
    for ic, cs in enumerate(CL):
        d = {r: (1 - T[r, cs][0]) / T[r, cs][1] for r in rows}; weak = min(rows, key=d.get); worst = max(rows, key=d.get); wd = "HOLDS" if d["main"] < 3 else "RULED OUT" if d[weak] > 5 else "STRAINED"; a = T["main", cs]; R[f"{ft}|{cs}"] = dict(word=wd, main=a, dist=d); P(f"   {cs:15s} star masses needed, red / blue {NN['red','main'][0,ic]:5.2f} / {NN['blue','main'][0,ic]:5.2f}; L main {a[0]:.2f} +- {a[1]:.2f}, {d['main']:+.1f} errors below 1; harshest row {worst} {d[worst]:+.1f}, kindest {weak} {d[weak]:+.1f} -> {wd}")
    P(f"   WORD on companions (m 2.6 votes): {R[ft + '|m 2.6']['word']}; m 1 {R[ft + '|m 1']['word']}; tides {R[ft + '|tides']['word']}")
json.dump(R, open(os.path.join(B.HERE, "brc3_fall.json"), "w"), indent=1, default=float); open(os.path.join(B.HERE, "brc3_fall.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(BAD > 0)
