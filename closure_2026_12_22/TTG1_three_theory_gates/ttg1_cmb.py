#!/usr/bin/env python3
"""TTG1 G14, first calculation (C1-C4): the action's linear equations inside CLASS (ttg1_build_class.py), scored with the record's likelihood (F1A / CSA1).
    TTG1_SCRATCH=<scratch with cls/ built> python3 -B ttg1_cmb.py run <tag> ...   (one CLASS run per tag, resumable)
    TTG1_SCRATCH=... python3 -B ttg1_cmb.py score [MUTATE]                        -> ttg1_cmb.out ; MUTATE = range term off, must fail, exit 1.
Information only; footings never pooled. kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, math, json, subprocess, hashlib, time
sys.dont_write_bytecode = True
from ttg1_lib import *
sys.path.insert(0, os.path.join(REPO, "closure_2026_11_07/F1A_primary_cmb_audit"))
L6 = json.load(open(os.path.join(REPO, "closure_2026_11_19/CSA1_cmb_stronghold_symmetric_audit/parts/fit_L6P.json"))); B5 = {f: json.load(open(os.path.join(REPO, f"closure_2026_11_19/CSA1_cmb_stronghold_symmetric_audit/parts/fit_{k}.json"))) for f, k in (("canonical", "B5c"), ("alt", "B5a"))}
LTH = 7000; TC = 2.7255
def pars(tag):
    if tag.startswith("R_"): return json.load(open(os.path.join(SCR, "refit.json")))["L6P_" + "_".join(tag.split("_")[1:4])]["pars"]     # the six numbers refitted for that case
    return B5[tag.split("_")[1]]["pars"] if tag.startswith("B5") else L6["pars"]
_W = {}
def web_today(p):
    key = tuple(sorted(p.items()))
    if key not in _W:
        import camb
        q = camb.CAMBparams(); q.set_cosmology(H0=100 * p["h"], ombh2=p["ob"], omch2=p["oc"], tau=p["tau"], mnu=0.0, num_massive_neutrinos=0, nnu=3.046, TCMB=TC); q.InitPower.set_params(As=math.exp(p["lnA"]) * 1e-10, ns=p["ns"]); q.set_matter_power(redshifts=[0.0], kmax=100.0); q.NonLinear = camb.model.NonLinear_none
        r = camb.get_results(q); k, z, P = r.get_matter_power_spectrum(minkh=1e-5, maxkh=140, npoints=3000); h = p["h"]; Om = (p["ob"] + p["oc"]) / h ** 2; _W[key] = (web((k * h, P[0] / h ** 3), Om, h), float(r.get_sigma8()[0]), (k * h, P[0] / h ** 3))
    return _W[key]
ZW = [0, 0.15, 0.3, 0.5, 0.75, 1, 1.5, 2, 3, 4, 6]
def web_own(root, p):
    """power of ordinary matter at the redshifts ZW from a growth run of the patched code itself"""
    o = {}
    for f in __import__("glob").glob(root + "_z*_tk.dat"): L_ = open(f).readlines(); hd = [q.split(":")[1].strip() for q in [l for l in L_ if l.startswith("#")][-1].lstrip("# ").split("  ") if ":" in q]; d = np.loadtxt(f); o[round(float(L_[0].split("redshift z=")[1]), 2)] = (d[:, 0] * p["h"], d[:, hd.index("d_b")])
    k = o[0.0][0]; pr = 2 * math.pi ** 2 / k ** 3 * math.exp(p["lnA"]) * 1e-10 * (k / 0.05) ** (p["ns"] - 1); return k, np.array([pr * np.interp(np.log(k), np.log(o[z][0]), o[z][1]) ** 2 for z in ZW])
def table(tag):
    """tag = <pars>_<foot>_n<8|10>_w<web factor>[_x0|_N|_s]   -> file of ln a, W, T/4.
    The slope is read at the pull the action names, |grad phi|, from ordinary matter's own waves as this code grows them (iterated to 0.5 per cent). _x0 = range term off (MUTATE) and _N = slope read at Newton's pull of standard growth
    (the first version, before the review); _s = the factor put on the finished pull instead of before the slope is read"""
    f = os.path.join(SCR, "tab_" + tag + ".txt"); t = tag.split("_"); p = pars(tag); foot, n, w = t[1], int(t[2][1:]), float(t[3][1:]); Om = (p["ob"] + p["oc"]) / p["h"] ** 2; fb = p["ob"] / (p["ob"] + p["oc"]); Or = 4.18e-5 / p["h"] ** 2
    if os.path.exists(f): return f
    x = np.linspace(-16, 0.01, 4000); a = np.exp(x); E = p["h"] / 0.674 * np.sqrt(Om / a ** 3 + Or / a ** 4 + 1 - Om - Or); x0 = 1e-12 if "x0" in t else 1.0; W0 = web_today(p); T = T4(E, foot, n) * x0
    def write(y, g=f): open(g, "w").write(f"{len(x)} 1e-5\n" + "".join(f"{q:.8f} {u:.8e} {v:.8e}\n" for q, u, v in zip(x, WM(y), T))); return g
    if "x0" in t or "N" in t: return write(w * fb * W0[0] * np.maximum(growth(Om, np.minimum(a, 1.0)), 1e-9) / a ** 2 / A0[foot])
    if "s" in t: b = np.loadtxt(table("_".join(t[:3]) + "_w1"), skiprows=1); g_ = np.logspace(-14, 4, 4000); return write(w * np.interp(-np.log(b[:, 1]), -np.log(WM(g_)), g_))
    std = web_pull(W0[2], Om, p["h"], foot, n, a, w, fb); xw = -np.log1p(np.array(ZW, float)); base = web_pull(W0[2], Om, p["h"], foot, n, np.exp(xw), w, fb); y, r, log = std, np.ones(len(ZW)), []
    for it in range(8):
        root = os.path.join(SCR, f"wb_{tag}_{it}"); d = dict(ini(tag, True), root=root, z_pk=",".join(map(str, ZW))); d["P_k_max_1/Mpc"] = 40.0; open(root + ".ini", "w").write("".join(f"{k} = {v}\n" for k, v in d.items())); q = subprocess.run(["nice", "-n", "10", os.path.join(SCR, "cls/class"), root + ".ini"], capture_output=True, text=True, env=dict(os.environ, TTG1_TAB=write(y, root + ".tab")))
        if q.returncode: raise RuntimeError(tag + (q.stdout + q.stderr)[-500:])
        r2 = web_pull(web_own(root, p), Om, p["h"], foot, n, np.exp(xw), w, fb) / base; ch = float(abs(np.log(r2 / r)).max()); r = r2; o = np.argsort(xw); y = std * np.exp(np.interp(x, xw[o], np.log(r)[o])); log.append(ch); [os.remove(g) for g in __import__("glob").glob(root + "*")]
        if ch < 0.005: break
    json.dump(dict(z=ZW, pull=(base * r).tolist(), slope=WM(base * r).tolist(), newton=(w * fb * W0[0] * growth(Om, np.exp(xw)) / np.exp(2 * xw) / A0[foot]).tolist(), steps=log), open(f[:-4] + ".json", "w")); return write(y)
def ini(tag, growth_run):
    p = pars(tag); d = {"h": p["h"], "omega_b": p["ob"], "omega_cdm": p["oc"], "A_s": math.exp(p["lnA"]) * 1e-10, "n_s": p["ns"], "tau_reio": p["tau"], "N_ur": 3.046, "T_cmb": TC, "gauge": "newtonian", "overwrite_root": "yes", "write_parameters": "no", "headers": "yes", "format": "class", "tight_coupling_trigger_tau_c_over_tau_h": 0.003, "tight_coupling_trigger_tau_c_over_tau_k": 0.002}
    if growth_run: d.update({"output": "mPk,dTk", "z_pk": "0,0.25,0.5,1,2,3", "P_k_max_1/Mpc": 5.0, "gauge": "newtonian"})
    else: d.update({"output": "tCl,pCl,lCl", "lensing": "yes", "l_max_scalars": LTH + 500})
    return d
def run(tag, growth_run=False):
    root = os.path.join(SCR, ("gr_" if growth_run else "cl_") + tag)
    if os.path.exists(root + ".done"): return root
    d = ini(tag, growth_run); d["root"] = root; open(root + ".ini", "w").write("".join(f"{k} = {v}\n" for k, v in d.items())); van = tag.endswith("vanilla"); env = dict(os.environ, TTG1_TAB="" if tag.endswith("off") or van else table(tag))
    t0 = time.time(); r = subprocess.run(["nice", "-n", "10", os.environ["TTG1_VANILLA"] if van else os.path.join(SCR, "cls/class"), root + ".ini"], capture_output=True, text=True, env=env)
    if r.returncode: raise RuntimeError(tag + (r.stdout + r.stderr)[-500:])
    open(root + ".done", "w").write(f"{time.time() - t0:.0f} s"); print(tag, "growth" if growth_run else "cls", f"{time.time() - t0:.0f} s", flush=True); return root
def cls(tag):
    import glob
    c = np.loadtxt(sorted(glob.glob(run(tag) + "*cl_lensed.dat"))[0]); f = (TC * 1e6) ** 2; o = {}
    for k, j in (("tt", 1), ("ee", 2), ("te", 3)): a = np.zeros(LTH + 1); n = min(len(c), LTH - 1); a[2:2 + n] = c[:n, j] * f; o[k] = a
    a = np.zeros(LTH + 1); a[2:2 + n] = c[:n, 5]; o["pp"] = a; return o
RUNS = [f"L6P_{f}_n{n}_w{w}" for f in FOOT for n, w in ((8, 1), (8, 0.3333), (8, 3), (10, 1))]
if __name__ == "__main__" and sys.argv[1:2] == ["run"]:
    for t in sys.argv[2:]: run(t[3:], True) if t.startswith("gr:") else run(t)
    sys.exit(0)
# ---- refit of the six standard numbers with the law in (C2, second part)
SIX = ["ob", "oc", "h", "lnA", "ns", "tau"]; STP = dict(ob=1e-4, oc=1e-3, h=0.004, lnA=0.01, ns=0.004, tau=0.005)
def f1():
    import f1a
    return f1a
def theo(p): return f1().camb_theory(**{k: p[k] for k in SIX})
_J = {}
def jac():
    """residual vectors' slopes along the six numbers and the nuisances, once, at the record's standard best fit"""
    if not _J:
        F = f1(); D0 = theo(L6["pars"]); _J["D0"] = D0; _J["dD"] = {}
        for k in SIX: q, r = dict(L6["pars"]), dict(L6["pars"]); q[k] += STP[k]; r[k] -= STP[k]; A, B = theo(q), theo(r); _J["dD"][k] = {c: (A[c] - B[c]) / (2 * STP[k]) for c in ("tt", "ee", "te")}
    return _J
def step(D, nuis):
    """one Gauss-Newton step on (six numbers + nuisances)"""
    F = f1(); P, A = F.lik("Pcut"), F.lik("A"); J = jac(); nP, nA = np.array(nuis["Pcut"]), np.array(nuis["A"]); rP, rA = P.resid(D, nP), A.d - A.model(D, *nA); JP, JA = [], []; e = 1e-2
    for k in SIX: D2 = {c: D[c] + e * STP[k] * J["dD"][k][c] for c in D}; JP.append((rP - P.resid(D2, nP)) / (e * STP[k])); JA.append((rA - (A.d - A.model(D2, *nA))) / (e * STP[k]))
    for j in range(9): y = nP.copy(); d = 1e-3 * max(1, abs(y[j])); y[j] += d; JP.append((rP - P.resid(D, y)) / d); JA.append(0 * rA)
    for j in range(2): y = nA.copy(); y[j] += 1e-3; JP.append(0 * rP); JA.append((rA - (A.d - A.model(D, *y))) / 1e-3)
    JP, JA = np.array(JP).T, np.array(JA).T; M = JP.T @ P.Ci @ JP + JA.T @ A.Ci @ JA; b = JP.T @ P.Ci @ rP + JA.T @ A.Ci @ rA
    for j, s_ in ((0, .0025), (7, .01), (8, .01)): M[6 + j, 6 + j] += 1 / s_ ** 2; b[6 + j] += (1 - nP[j]) / s_ ** 2
    for j, (lo, hi) in enumerate(P.BOUNDS):
        if min(nP[j] - lo, hi - nP[j]) < 1e-6: M[6 + j, 6 + j] += 1e12
    for j in range(1, 7): M[6 + j, 6 + j] += 1e-4
    sc = np.sqrt(np.diag(M)); return np.linalg.solve(M / np.outer(sc, sc), b / sc) / sc
def refit(extra, its=4):
    """best six numbers for theory = standard + extra (extra held fixed; checked afterwards with fresh runs at the new numbers)"""
    F = f1(); p = dict(L6["pars"]); add = lambda D: {k: D[k] + extra[k] for k in ("tt", "ee", "te")} if extra else D; D = add(theo(p)); g = F.PA(D, {k: np.array(v) for k, v in L6["chi2"]["nuis"].items()}); best = g["PA"]; first = best
    for _ in range(its):
        dx = step(D, g["nuis"]); done = True
        for lam in (1, 0.5, 0.2):
            q = {k: p[k] + lam * dx[i] for i, k in enumerate(SIX)}; q["tau"] = max(q["tau"], 0.01); D2 = add(theo(q)); g2 = F.PA(D2, {k: np.array(v) for k, v in g["nuis"].items()})
            if g2["PA"] < best - 1e-3: done = best - g2["PA"] < 0.01; p, D, g, best = q, D2, g2, g2["PA"]; break
        if done: break
    return p, first, best
def refit_all(tags):
    off = cls("L6P_off"); f = os.path.join(SCR, "refit.json"); R = json.load(open(f)) if os.path.exists(f) else {}
    for t in tags:
        if t in R: continue
        ex = None if t == "L6P_off" else (lambda c: {k: c[k] - off[k] for k in ("tt", "ee", "te")})(cls(t)); p, a, b = refit(ex); R = json.load(open(f)) if os.path.exists(f) else {}; R[t] = dict(pars=p, first=a, best=b); json.dump(R, open(f, "w"), indent=1); print(t, f"{a:.3f} -> {b:.3f}", {k: round(v, 5) for k, v in p.items()}, flush=True)
if __name__ == "__main__" and sys.argv[1:2] == ["refit"]: refit_all(sys.argv[2:]); sys.exit(0)

# ---- C1 to C4
def tk(tag):
    """k in 1/Mpc and contrasts of ordinary and cold matter at the redshifts of the growth run"""
    import glob
    r = run(tag, True); o = {}
    for f in sorted(glob.glob(r + "_z*_tk.dat")):
        L_ = open(f).readlines(); z = float(L_[0].split("redshift z=")[1]); hd = [q.split(":")[1].strip() for q in [l for l in L_ if l.startswith("#")][-1].lstrip("# ").split("  ") if ":" in q]; d = np.loadtxt(f); o[round(z, 2)] = (d[:, 0] * pars(tag)["h"], d[:, hd.index("d_b")], d[:, hd.index("d_cdm")])
    return o
def words(MUT):
    import types
    OUT, BAD = [], []
    def P(s=""): print(s, flush=True); OUT.append(str(s))
    def check(n, ok, m):
        ok = bool(ok); P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
        if not ok: BAD.append(n)
        return ok
    P(f"TTG1 G14{' MUTATE (range term off)' if MUT else ''}: the action's linear equations in a Boltzmann code, the record's primary CMB likelihood. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED")
    F = f1(); nu = {k: np.array(v) for k, v in L6["chi2"]["nuis"].items()}; off, van = cls("L6P_off"), cls("L6P_vanilla"); cam = theo(L6["pars"]); base = F.PA(cam, nu)["PA"]; on_ = lambda c, ref, D: {k: D[k] + c[k] - ref[k] for k in ("tt", "ee", "te")}; score = lambda c, ref=off, D=cam: F.PA(on_(c, ref, D), nu)["PA"]
    check("known", abs(base - 3732.755) < 0.01 and abs(score(off, van) - base) < 0.02, f"the record's theory returns {base:.3f}; the patched code with the law off differs from the untouched code by {score(off, van) - base:+.4f} in chi^2")
    src = open(os.path.join(REPO, "closure_2026_12_21/SYN_joins_and_outside_equations/SYN11A_join/syn11a_linear.py")).read(); g = {"__name__": "rec", "__file__": os.path.join(REPO, "closure_2026_12_21/SYN_joins_and_outside_equations/SYN11A_join/syn11a_linear.py")}; a_, so = sys.argv, sys.stdout; sys.argv = ["x"]; sys.stdout = open(os.devnull, "w")
    try: exec(compile(src[:src.index('P("\\n== 1. The reduced')], "syn11a_linear.py", "exec"), g)
    finally: sys.argv, sys.stdout = a_, so
    RF = json.load(open(os.path.join(SCR, "refit.json"))); LN = json.load(open(os.path.join(HERE, "ttg1_lens.json"))); W = {}; x0 = "_x0" if MUT else ""; G0 = tk("L6P_off")
    for f in FOOT:
        P(f"\n[{f}]"); t = np.loadtxt(table(f"L6P_{f}_n8_w1{x0}"), skiprows=1); z = 1100.0; w = float(np.interp(-math.log(1 + z), t[:, 0], t[:, 1])); T_ = float(np.interp(-math.log(1 + z), t[:, 0], t[:, 2])); k = np.geomspace(1e-4, 50, 200); share = (w / (1 + w * T_ / ((1 + z) ** 2 * k ** 2))).max() * FB
        zz = np.concatenate([[0], np.geomspace(0.02, 1e6, 200)]); dv = {}
        for n in (8, 10): dv[n] = max(abs(g["back"](1 / (1 + q), XI[f, n], n, rad=True)["K"] / 3 / (g["H0"] * math.sqrt(g["Om"] * (1 + q) ** 3 + g["Or"] * (1 + q) ** 4 + 1 - g["Om"] - g["Or"])) - 1) for q in zz)
        c1 = check(f"C1_{f}", share < 1e-6 and max(dv.values()) < 1e-4, f"law's share of the pull at z 1100 at most {share:.1e} of Newton's, k up to 50 per Mpc (line 1e-6); H(z) moves by at most {max(dv.values()):.1e} for z 0 to 1e6, so the sound horizon by no more (line 1e-4)")
        if not MUT: j_ = json.load(open(table(f"L6P_{f}_n8_w1")[:-4] + ".json")); P(f"   the pull at which the slope is read (range term's weakening included), a0: " + ", ".join(f"z {a:g} {b:.2e}" for a, b in zip(j_["z"], j_["pull"]) if a in (0, 0.5, 1, 2, 3)) + "; Newton's pull of the same matter, where the first version read it: " + ", ".join(f"{b:.2e}" for a, b in zip(j_["z"], j_["newton"]) if a in (0, 0.5, 1, 2, 3)) + "; slope " + ", ".join(f"{b:.0f}" for a, b in zip(j_["z"], j_["slope"]) if a in (0, 0.5, 1, 2, 3)))
        d = score(cls(f"L6P_{f}_n8_w1{x0}")) - base; P(f"   C2 at the standard numbers, nuisances fitted again: change {d:+.3f} (line 0.5) -> {'met' if abs(d) <= 0.5 else 'more, so the six numbers are fitted again, line 4'}")
        if MUT: ex = on_(cls(f"L6P_{f}_n8_w1{x0}"), off, {k_: 0 * off[k_] for k_ in off}); p, a, b = refit(ex); c2 = check(f"C2_{f}", b - 3732.755 <= 4, f"six numbers fitted again: {b:.3f}, change {b - 3732.755:+.3f} (line 4); lnA {p['lnA']:.3f}, tau {p['tau']:.3f}"); c3 = c4b = True
        else:
            q = RF[f"L6P_{f}_n8_w1"]; D = theo(q["pars"]); fresh = F.PA(on_(cls(f"R_{f}_n8_w1"), cls(f"R_{f}_n8_w1_off"), D), nu)["PA"]; c2 = check(f"C2_{f}", max(q["best"], fresh) - 3732.755 <= 4, f"six numbers fitted again: {q['best']:.3f}, change {q['best'] - 3732.755:+.3f}; a fresh run of the code at those numbers {fresh:.3f}, change {fresh - 3732.755:+.3f} (line 4). lnA {q['pars']['lnA']:.3f}, tau {q['pars']['tau']:.3f}, h {q['pars']['h']:.4f}")
            v = {nm: RF[f"L6P_{f}_{tg}"]["best"] - 3732.755 for nm, tg in (("web pull x 1/3", "n8_w0.3333"), ("x 3", "n8_w3"), ("n = 10", "n10_w1"))}; q = RF[f"L6P_{f}_n8_w0.3333"]; fr = F.PA(on_(cls(f"R_{f}_n8_w0.3333"), cls(f"R_{f}_n8_w0.3333_off"), theo(q["pars"])), nu)["PA"] - 3732.755; c3 = check(f"C3_{f}", max(list(v.values()) + [fr]) <= 4, "after the refit: " + ", ".join(f"{a} {b:+.3f}" for a, b in v.items()) + f" (fresh run at x 1/3: {fr:+.3f}; line 4)"); P(f"   beside, the factor 1/3 put on the finished pull instead of before the slope is read: {RF[f'L6P_{f}_n8_w0.3333_s']['best'] - 3732.755:+.3f}")
            s2 = []
            for tg, kk in (("n8_w1", "n8_w1"), ("n8_w0.3333", "n8_w0.3333"), ("n8_w3", "n8_w3"), ("n10_w1", "n10_w1")): a, b = score(cls(f"L6P_{f}_{tg}")) - base, LN[f"{f}_{kk}"]["dchi2"]; s2.append((tg, a, b))
            c4b = check(f"C4_second_calculation_{f}", all(abs(a - b) <= max(0.3 * abs(a), 0.05) for _, a, b in s2), "change at the standard numbers, Boltzmann code against the separate calculation: " + "; ".join(f"{t_} {a:+.3f} / {b:+.3f}" for t_, a, b in s2))
        G1 = tk(f"L6P_{f}_n8_w1{x0}"); m = lambda G_, k_, z_, all_=True: float(np.interp(math.log(k_), np.log(G_[z_][0]), FB * G_[z_][1] + (1 - FB) * G_[z_][2] if all_ else G_[z_][1])); tot = {(k_, z_): 100 * (m(G1, k_, z_) / m(G0, k_, z_) - 1) for k_ in (0.05, 0.2) for z_ in (2.0, 0.0)}; gas = 100 * (m(G1, 3.0, 3.0, False) / m(G0, 3.0, 3.0, False) - 1); c4 = check(f"C4_growth_{f}", max(map(abs, tot.values())) <= 2 and abs(gas) <= 5, "all matter, per cent over standard: " + ", ".join(f"k {a} z {b:g} {v_:+.3f}" for (a, b), v_ in tot.items()) + f" (line 2); gas k 3, z 3 {gas:+.3f} (line 5)")
        W[f] = "PASS" if c1 and c2 and c3 and c4 and c4b else "FAILS"; P(f"   G14 by the frozen lines [{f}]: {W[f]}")
    P(f"\nWords: {W}\nchecks failed: {BAD}"); t_ = "_MUTATE" if MUT else ""; json.dump(W, open(os.path.join(HERE, f"ttg1_cmb{t_}.json"), "w")); open(os.path.join(HERE, f"ttg1_cmb{t_}.out"), "w").write("\n".join(OUT) + "\n"); return 1 if BAD or "FAILS" in W.values() else 0
if __name__ == "__main__" and sys.argv[1:2] == ["score"]: sys.exit(words("MUTATE" in sys.argv))
