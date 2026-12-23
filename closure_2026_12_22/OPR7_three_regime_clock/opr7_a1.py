"""OPR7 ADDENDUM_A1: mu(z) = mu_L (1+z)^p. python3 -B opr7_a1.py cheap (G1, G2, G5, G7) | growth <p> <mu_L> (G3, G4) | lens (G6) | join"""
import os, sys, json, math, io, contextlib; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); SC = os.environ["OPR7_SCRATCH"]; sys.path.insert(0, HERE); PS, ML, THS = (1.5, 2.0, 2.5), (5, 6.3, 8, 10), (0.5, 0.8, 0.95); mode = sys.argv[1]
if mode == "growth":
    s = open(f"{HERE}/opr7_growth.py").read(); s = s[:s.index('if sys.argv[1] == "check"')]; s = s.replace('if sys.argv[1] == "join":', "if False:"); g = {"__file__": f"{HERE}/opr7_growth.py", "__name__": "g"}; exec(compile(s, "opr7_growth.py", "exec"), g); import numpy as np
    from scipy.optimize import brentq
    G, sol, row = g["G"], g["sol"], g["row"]; N3 = G["N3"]; K = np.array([2.0, 5.0, 10.0]); Z = np.array([2.2, 3.0, 4.2])
    def T(so, kJ):
        keep = {k: N3[k] for k in ("kgrid", "nk", "zgrid", "lnz")}; N3.update(kgrid=K, nk=3, zgrid=Z, lnz=np.log(1 / (1 + Z)))
        try: return so(kJ)
        finally: N3.update(keep)
    ref = T(sol[0], lambda a: np.inf); kc = np.geomspace(4, 3000, 26); fn = f"{SC}/a1_member.npy"
    if os.path.exists(fn): M = np.load(fn)
    else: M = np.array([(T(sol[0], lambda a, q=q: q / a) / ref) ** 2 for q in kc]); np.save(fn, M)
    p, m = float(sys.argv[2]), float(sys.argv[3]); h = lambda a: m * a ** -p; out = {}
    for t in THS + (0,):
        X = (T(sol[t], h) / ref) ** 2; eq = np.array([[np.exp(np.interp(math.log(max(1 - X[i, j], 1e-12)), np.log(1 - M[::-1, i, j]), np.log(kc[::-1]))) for j in range(3)] for i in range(3)]); out[str(t)] = dict(row(sol[t], h), kc=float(eq.min()), kc_all=eq.tolist())
    json.dump(out, open(f"{SC}/a1_growth_{p:g}_{m:g}.json", "w")); print(p, m, {t: (round(r["dchi2"], 3), round(100 * r["amp"], 3), round(r["T2"], 4), round(r["kc"], 1)) for t, r in out.items()})
if mode == "cheap":
    import numpy as np, mpmath as mp, opr7_time as OT, clf3_term as T; s = open(f"{HERE}/opr7_health.py").read(); g = {"__file__": f"{HERE}/opr7_health.py"}; exec(compile(s[:s.index("# --- (a)")] + s[s.index("mp.mp.dps = 60"):s.index("def Pakd")], "opr7_health.py", "exec"), g); q0, Hz, Sbg, coeff, Pclf, H0 = (g[k] for k in ("q0", "Hz", "Sbg", "coeff", "Pclf", "H0")); Om = g["Oc"] + g["Ob"]; Or = g["Or"]; L = []; R = {}
    def P(s): L.append(s); print(s, flush=True)
    for f in OT.A0:
        w = 9; dep = 0
        for th in THS:
            for p in PS:
                for m in ML:
                    for z in (1e9, 1e6, 3400, 1100, 100, 10, 2, 0.5, 0):
                        mz = m * (1 + z) ** p; a, b = coeff(Pclf(th), mp.mpf(Sbg(z, mz, f)), mp.mpf(mz)); w = min(w, min(float((b + a * k * k) / (mp.mpf(mz) ** 2 + k * k)) for k in np.geomspace(Hz(z), 1e6, 9)))
        P(f"{'PASS' if w > 0 else 'FAIL'} G1(b) {f}: least inertia over (mu^2 + k^2) {w:.3f}, redshift 1e9 to 0"); R[f"b_{f}"] = bool(w > 0)
    r1 = r2 = 0
    for p in PS:
        for m in ML:
            for z in np.r_[0, np.geomspace(1e-2, 1e9, 200)]: q = q0(z, m * (1 + z) ** p); dl = -0.5 * (3 * Om * (1 + z) ** 3 + 4 * Or * (1 + z) ** 4) * H0 ** 2 / Hz(z) ** 2; r1 = max(r1, p * q / 3); r2 = max(r2, abs(-p * dl + 2 * p * p) * q / 2)
    P(f"{'PASS' if max(r1, r2) < .01 else 'FAIL'} G1(c) background, all redshifts: charge lost per e-fold against dilution {r1:.1e}; clock mass term at the horizon {r2:.1e}"); worst = 0; cc = 306601.4
    for f in OT.A0:
        for Mb in (1e10, 1e11):
            for q in (5.41, "max"):
                th, m = 0.8, 5; fam = T.family(th); km = OT.GN / OT.A0[f]; qq = 0.95 / T.halo(km * Mb * (m / 1e3) ** 2, th, fam)[1] if q == "max" else q; st = OT.start(f, Mb, qq, th, m, fam); H = OT.Halo(f, Mb, th, st[1], st[2], m / 1e3); q_ = H.ck.Z[0] * H.a0 / cc ** 2; E = H.energy(); pu = H.pump(-2.5 * 0.0689 * m / 1e3); a = 2.5 * q_; b = q_ / 2 * (2 * 6.25 + 2.5 * 1.5) * (H0 * st[0] / 1e3) ** 2; worst = max(worst, a, b); P(f"     held halo today {f} {Mb:.0e} Msun, {qq:.2f} M_b, theta 0.8, mu 5, p 2.5: depth |Xi|/c^2 {q_:.1e}; charge lost per e-fold {a:.1e}; clock mass term against its gradient at the edge {b:.1e}; energy put in over 1 Gyr {pu/abs(sum(E)):.3f} of the halo's own")
    P(f"{'PASS' if worst < .01 else 'FAIL'} G1(c) inside held halos today: largest {worst:.1e}"); R["c"] = bool(max(r1, r2, worst) < 0.01)
    for p in PS: P(f"G2 p {p:g}: mu at z 4e8 {5*(1+4e8)**p:.2e} (line 8.89e6), at 3400 {5*3401**p:.2e} (line 198.25) for mu_L 5: {'PASS' if 5*(1+4e8)**p >= 8.89e6 and 5*3401**p >= 198.25 else 'FAIL'}"); R[f"G2_{p:g}"] = bool(5 * (1 + 4e8) ** p >= 8.89e6 and 5 * 3401 ** p >= 198.25)
    json.dump(R, open(f"{HERE}/opr7_a1_cheap.json", "w"), indent=1); open(f"{HERE}/opr7_a1_cheap.out", "w").write("\n".join(L) + "\n")
if mode == "join":
    J = lambda n: json.load(open(f"{HERE}/opr7_{n}.json")); L = []; C, CU, LE, GP, B, HL = J("a1_cheap"), J("curves"), J("lensing"), J("groups"), J("a1_bare"), J("health"); G3 = {(p, m): json.load(open(f"{SC}/a1_growth_{p:g}_{m:g}.json")) for p in PS for m in ML}; sig = json.load(open(f"{SC}/growth_check.json"))["sig"]; ALL = [(t, p, m) for t in THS for p in PS for m in ML]
    def P(s): L.append(s); print(s)
    for (p, m), a in G3.items(): P(f"p {p:g} mu_L {m:4g}: G3 dchi2 {max(r['dchi2'] for r in a.values()):.4f}, amplitude {100*max(abs(r['amp']) for r in a.values()):.3f} %, least T^2 {min(r['T2'] for r in a.values()):.4f}; G4 equal-loss k_c at theta 0/0.5/0.8/0.95: " + "/".join(f"{a[t]['kc']:.0f}" for t in ("0", "0.5", "0.8", "0.95")) + " per Mpc")
    json.dump({f"{p:g}|{m:g}": a for (p, m), a in G3.items()}, open(f"{HERE}/opr7_a1_growth.json", "w"), indent=1)
    def show(R): return "nothing" if not R else "; ".join(f"theta {t:g} p {p:g}: mu_L " + ", ".join(f"{r[2]:g}" for r in R if r[:2] == (t, p)) for t in THS for p in PS if any(r[:2] == (t, p) for r in R)) + f" ({len(R)} of 36)"
    for f in ("canonical", "alt"):
        k = lambda r: f"{f}|{r[0]:g}|{r[2]:g}"; ends = lambda D, r, ok: not any(ok(D[f"{f}|{r[0]:g}|{m:g}"]) for m in (5, 6.3, 8, 10) if m >= r[2])
        for line in (30, 100):
            g = {"G1": lambda r: HL[f"a{r[0]}"] and C[f"b_{f}"] and C["c"], "G2": lambda r: C[f"G2_{r[1]:g}"], "G3": lambda r: all(q["dchi2"] <= 4 and abs(q["amp"]) <= 3 * sig and q["T2"] >= 0.835 for t in ("0", f"{r[0]:g}") for q in [G3[r[1:]][t]]), "G4": lambda r: G3[r[1:]][f"{r[0]:g}"]["kc"] >= line, "G5": lambda r: CU[k(r)]["PASS"], "G6": lambda r: not ends(LE, r, lambda q: q["status"] == "PASS") or B[f]["status"] == "PASS", "G7": lambda r: not ends(GP, r, lambda q: q["PASS"])}
            run = ALL; w = None
            if line == 30: P(f"== {f}"); [P(f"   {n} alone: {show([r for r in ALL if g[n](r)])}") for n in g]
            for n in g:
                new = [r for r in run if g[n](r)]
                if not new: w = f"FAILS AT {n}; left before it: {show(run)}"; break
                run = new
            P(f"   WORD, forest line {line} per Mpc: {w or 'left for G8: ' + show(run)}")
    open(f"{HERE}/opr7_a1_join.out", "w").write("\n".join(L) + "\n")
