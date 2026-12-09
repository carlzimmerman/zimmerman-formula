#!/usr/bin/env python3
"""JGS1 (JGS1_CRITERIA.md, committed alone first): one joint grader for all seventeen rows per footing, and one sweep over
a stated family of completions (a step screen whose length depends on the external field, the halo edge, cold share 5.41).

    OMP_NUM_THREADS=1 nice -n 15 python3 -I -B jgs1.py local   [--mutate]  -> jgs1_local[_MUTATE].json   (G1, G3: the Sun)
    OMP_NUM_THREADS=1 nice -n 15 python3 -I -B jgs1.py bins    [--mutate]  -> jgs1_bins[_MUTATE].json    (G2: DR4 seven bins)
    OMP_NUM_THREADS=1 nice -n 15 python3 -I -B jgs1.py g2      [--mutate]  -> jgs1_g2[_MUTATE].json      (G2: pooled S4 / EXT)
    OMP_NUM_THREADS=1 nice -n 15 python3 -I -B jgs1.py sparc   [--mutate]  -> jgs1_sparc[_MUTATE].json   (G10a)
    OMP_NUM_THREADS=1 nice -n 15 python3 -I -B jgs1.py edge                -> jgs1_edge.json             (G11a, G13a bound)
    OMP_NUM_THREADS=1 nice -n 15 python3 -I -B jgs1.py grade   [--mutate]  -> jgs1_grade[_MUTATE].json / .out, tables, Lean

The graders are the record's own, exec'd from their pinned source text (TSS1 -> TWR1 / CW1 / ARA6 / frozen DR4 pipeline;
SGS1 -> PD1 P2; EHS1 -> EFG1 / TAS1; LFX1's committed ZN4 cells). --mutate reverses the step's inequality in every hook
(extra field zeroed OUTSIDE L) and is run at form B's length only. kappa = 1/2 and 5.41 FITTED; footings never pooled;
information only; adopts nothing; changes no gate word."""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, json, math, time, hashlib, resource, signal, textwrap, csv, gzip, itertools
sys.dont_write_bytecode = True
import numpy as np

T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE))
MODE = sys.argv[1] if len(sys.argv) > 1 else ""; MUT = "--mutate" in sys.argv
if MODE not in ("local", "bins", "g2", "sparc", "edge", "grade") or (MUT and MODE == "edge"): sys.exit(__doc__)
SFX = MODE + ("_MUTATE" if MUT else "")
OUT, FAILS = [], []; RES = dict(lane="JGS1", mode=MODE, mutate=MUT, checks={})
def P(s=""): print(s, flush=True); OUT.append(str(s))
def peak_gb(): return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 ** 3 if sys.platform == "darwin" else 1024 ** 2)
def check(name, ok, msg):
    ok = bool(ok); P(f"{name} {'PASS' if ok else 'FAIL'}: {msg}"); RES["checks"][name] = dict(ok=ok, msg=msg)
    if not ok: FAILS.append(name)
STOP = {"flag": False}; signal.signal(signal.SIGTERM, lambda *_: STOP.__setitem__("flag", True))
def dump(path, obj): tmp = path + ".tmp"; json.dump(obj, open(tmp, "w"), indent=1, default=float); os.replace(tmp, path)
def finish(code):
    rss = peak_gb()
    try: nice = os.nice(0)
    except Exception: nice = None
    if MODE != "grade":
        check("KR", rss < 3.5 and (nice is None or nice >= 15) and os.environ["OMP_NUM_THREADS"] == "1", f"one thread, niceness {nice} (>= 15), peak RSS {rss:.3f} GB (line 3.5 GB)")
    RES.update(peak_rss_gb=rss, wall_s=time.time() - T0, failed=FAILS)
    P(f"\nfailed checks: {len(FAILS)} {FAILS}; wall {time.time() - T0:.0f} s; peak RSS {rss:.3f} GB")
    dump(os.path.join(HERE, f"jgs1_{SFX}.json"), RES); open(os.path.join(HERE, f"jgs1_{SFX}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(code)
P(f"JGS1 {SFX}; kappa = 1/2 and 5.41 FITTED; footings never pooled; information only; adopts nothing; changes no gate word")

# ------------------------------------------------------------------ the family (criteria section 2)
FOOT = ("canonical", "alt")
AU_M, PC_M = 1.495978707e11, 3.0856775814913673e16
LGRID = [("0", 0.0)] + [(f"k{k}", 10 ** (k / 16) * 1e3 * AU_M) for k in range(77)] + [("25pc", 25 * PC_M), ("21.68pc", 21.68 * PC_M), ("22.85pc", 22.85 * PC_M)]
LGRID.sort(key=lambda t: t[1]); LLAB = [a for a, _ in LGRID]; LVAL = {a: b for a, b in LGRID}
TGRID = [10 ** (k / 8) for k in range(-216, -183)]; TLAB = [f"T{k}" for k in range(-216, -183)]; TVAL = dict(zip(TLAB, TGRID))
GSTAR = [1e-12, 3e-12, 1e-11, 1.5e-11, 2e-11, 3e-11, 5e-11, 1e-10, 1.5e-10, 1e-9]
FORMB = "25pc"
if MUT: LPTS = [("0", 0.0), (FORMB, LVAL[FORMB])]; TPTS = []          # MUTATE: form B's member (and the bare control)
else: LPTS = LGRID; TPTS = list(zip(TLAB, TGRID))
P(f"family: {len(LGRID)} lengths (0, 1 kAU - {LGRID[-1][1] / PC_M:.1f} pc), {len(TGRID)} tidal T*, {len(GSTAR)} g_*; graded here: {len(LPTS)} lengths, {len(TPTS)} T*")

# ------------------------------------------------------------------ TSS1's pinned preamble (TWR1 constants, CW1 solver, pins)
TSS_PATH = os.path.join(REPO, "closure_2026_12_08/TSS1_smooth_tidal_screen/tss1.py")
TWR_PATH = os.path.join(REPO, "closure_2026_12_08/TWR1_tidal_window_reopened/twr1.py")
def tss_ns(submode):
    src = open(TSS_PATH).read(); cut = src.index("# ================================================================================================ SUN")
    pre = src[:cut]
    a = 'RB=os.path.join(REPO, "rebuild_2026_10_22"), MUT=False,'; assert pre.count(a) == 1
    pre = pre.replace(a, f'RB=os.path.join(REPO, "rebuild_2026_10_22"), MUT={MUT},')       # TWR1's own MUT switch: X > rscr
    old = sys.argv; sys.argv = ["tss1.py", submode]
    g = dict(__file__=TSS_PATH, __name__="tss1_jgs1"); exec(compile(pre, "tss1.py (preamble)", "exec"), g); sys.argv = old
    P(f"TSS1 preamble exec'd (pins checked by it), TWR1's MUT = {g['NS_T']['MUT']}")
    return g, src

def block(src, a, b):
    i = src.index(a); j = src.index(b, i); assert src.count(a) == 1, a; return textwrap.dedent(src[i:j])

# ================================================================================================ LOCAL: G1, G3
if MODE == "local":
    g, _ = tss_ns("sun"); NS_T = g["NS_T"]; TWR = open(TWR_PATH).read()
    exec(compile(block(TWR, "def qcurve(sv):", "# ---------------- KG"), "twr1.py:qcurve", "exec"), NS_T)
    exec(compile(block(TWR, "def xsmin(sv, line, rM, a0):", "CAS = {}"), "twr1.py:xsmin", "exec"), NS_T)
    G, MS, AU, A0, GCAS, HEES, PARK, T_HOST = (NS_T[k] for k in ("G", "MS", "AU", "A0", "GCAS", "HEES", "PARK", "T_HOST"))
    Screened, eta_newton, planets, xsmin = NS_T["Screened"], NS_T["eta_newton"], NS_T["planets"], NS_T["xsmin"]
    PLAN = g["PLAN"]; CQ1 = g["CQ1"]
    P(f"TWR1 AU {AU:.10g} m vs this lane's {AU_M:.10g} m")
    def sun_row(foot, rs_m):
        a0 = A0[foot]; rM = math.sqrt(G * MS / a0); eta = eta_newton(GCAS, a0); sv = Screened(eta, "PQ", rscr=rs_m / rM)
        an = {nm: abs(float(sv.gamma_avg(np.array([r * AU / rM]))[0]) - 1) for nm, (r, _) in PLAN.items()}           # |g_x / g_N|
        ratio = {nm: an[nm] * G * MS / (PLAN[nm][0] * AU) ** 2 / PLAN[nm][1] for nm in PLAN}
        Q2 = sv.q() * 1.5 * a0 / rM
        return dict(rs_AU=rs_m / AU, Q2=Q2, Q2_park=Q2 / PARK, Q2_hees=Q2 / HEES, planet_ratio=ratio, worst_planet=max(ratio.values()),
                    nl_ppn=max(an.values()), g3_pass=bool(max(ratio.values()) <= 1 and max(an.values()) <= 2.3e-5))
    R = dict(xs={}, rows={})
    for foot in FOOT:
        a0 = A0[foot]; rM = math.sqrt(G * MS / a0); sv = Screened(eta_newton(GCAS, a0), "PQ")
        xp, _, _ = xsmin(sv, PARK, rM, a0); xh, _, _ = xsmin(sv, HEES, rM, a0)
        R["xs"][foot] = dict(x_s_park=xp, x_s_hees=xh, rs_park_m=xp * rM, rs_hees_m=xh * rM, rs_park_AU=xp * rM / AU, rs_hees_AU=xh * rM / AU, rM_AU=rM / AU)
        P(f"[{foot}] r_M {rM / AU:.1f} AU; r_s,min Park {xp * rM / AU:.1f} AU (x {xp:.6f}), Hees {xh * rM / AU:.1f} AU")
    if not MUT:
        e = max(abs(R["xs"][f]["x_s_park"] / CQ1["G1_G2"][f]["x_s_min"] - 1) for f in FOOT)
        check("K0_cassini", e <= 1e-9, f"r_s,min(Park) reproduces cq1.json x_s,min 0.732825 / 0.841395, max rel {e:.1e} (line 1e-9)")
    pts = [(lab, L) for lab, L in LPTS] + [(lab, (2 * G * MS / (T - T_HOST)) ** (1 / 3)) for lab, T in TPTS]
    for foot in FOOT:
        R["rows"][foot] = {}
        for lab, rs in pts:
            if STOP["flag"]: P("SIGTERM"); finish(143)
            r = sun_row(foot, rs); r["g1_rule_pass"] = bool(rs >= R["xs"][foot]["rs_park_m"]) if not MUT else bool(r["Q2_park"] <= 1)
            R["rows"][foot][lab] = r
        P(f"[{foot}] {len(pts)} Sun rows; peak RSS {peak_gb():.3f} GB")
        for lab in ("0", "k10", "k12", "k14", "k16", "k20", FORMB):
            if lab in R["rows"][foot]:
                r = R["rows"][foot][lab]; P(f"   L {lab} ({r['rs_AU']:.0f} AU): Q2 {r['Q2_park']:.4g} x Park; G1 rule {r['g1_rule_pass']}; worst planet {r['worst_planet']:.3g}; NL-PPN {r['nl_ppn']:.2g}; G3 {r['g3_pass']}")
    RES.update(R); finish(1 if FAILS else 0)

# ================================================================================================ BINS: G2 seven bins
if MODE == "bins":
    g, src = tss_ns("bins")
    blk = block(src, "    SUN = json.load(open(os.path.join(HERE, f\"tss1_sun{ADD}.json\")))\n    SRC_DATA", "    # MUTATE: S on the phantom density")
    exec(compile(blk, "tss1.py:bins setup", "exec"), g)
    template, chi2, GPQ, popF, TAU0, mix, Sfun = (g[k] for k in ("template", "chi2", "GPQ", "popF", "TAU0", "mix", "Sfun"))
    INF = math.inf; TSTAR = g["TSTAR"]; TWS1J = g["TWS1J"]
    def gam_L(f, L):
        scr = (popF["r3d"] > L) if MUT else (popF["r3d"] < L)
        return np.where(scr, 1.0, GPQ[f])
    def gam_T(f, T): return mix(Sfun(TAU0 / T, INF), GPQ[f])
    R = {}
    for f in FOOT:
        R[f] = {}
        for lab, L in LPTS:
            t = template(gam_L(f, L), f); R[f][lab] = dict(chi2=chi2(t), template=t.tolist(), frac_screened=float(np.mean(gam_L(f, L) == 1.0)))
        for lab, T in TPTS:
            t = template(gam_T(f, T), f); R[f][lab] = dict(chi2=chi2(t), template=t.tolist())
        t = template(np.ones_like(GPQ[f]), f); R[f]["ALL"] = dict(chi2=chi2(t), template=t.tolist())
        P(f"[{f}] {len(R[f])} templates; L 0 chi2 {R[f]['0']['chi2']:.3f}; all screened {R[f]['ALL']['chi2']:.3f}; form B {R[f][FORMB]['chi2']:.3f}; peak RSS {peak_gb():.3f} GB")
    if not MUT:
        e1 = max(abs(R[f]["0"]["chi2"] - {"canonical": 48.83, "alt": 84.54}[f]) for f in FOOT); e2 = max(abs(R[f]["ALL"]["chi2"] - 27.67) for f in FOOT)
        e3 = max(abs(chi2(template(gam_T(f, TSTAR[f]), f)) - TWS1J["graded"][f]["F1"]["chi2"]) for f in FOOT)
        check("K0_bins_bare", e1 <= 0.01, f"L = 0 gives the bare law's 48.83 / 84.54, max |d| {e1:.4f} (line 0.01)")
        check("K0_bins_newton", e2 <= 0.01, f"every pair screened gives 27.67, max |d| {e2:.4f} (line 0.01)")
        check("K0_bins_tidal", e3 <= 1e-3, f"tidal step at TWS1's T* gives TWS1's chi2, max |d| {e3:.1e} (line 1e-3)")
    RES.update(rows=R, RB=list(map(float, g["RBD"])), n_pairs=int(len(popF["s_obs"]))); finish(1 if FAILS else 0)

# ================================================================================================ G2: pooled estimator
if MODE == "g2":
    g, src = tss_ns("g2")
    blk = block(src, "    CW1J = json.load(open(os.path.join(REPO, \"cw_lanes_2026_11_04", "    def gpool(f, n, T, set_=\"S4\"):")
    exec(compile(blk, "tss1.py:g2 setup (TWR1's pipeline block)", "exec"), g)
    SAVED, fit, vt_custom, GP, MSP, EXT, SPQ, A0, T_HOST, mix, Sfun = (g[k] for k in ("SAVED", "fit", "vt_custom", "GP", "MSP", "EXT", "SPQ", "A0", "T_HOST", "mix", "Sfun"))
    INF = math.inf; TSTAR = g["TSTAR"]; TWR1J = g["TWR1J"]
    CK = os.path.join(HERE, f"jgs1_{SFX}_ckpt.json"); C = json.load(open(CK)) if os.path.exists(CK) else {}
    def gamma_of(f, pop, spec):
        gpq = SPQ[f].gamma_avg((pop["g_true"] / A0[f]) ** -0.5)
        kind, v = spec
        if kind == "L":
            if math.isinf(v): return np.ones_like(gpq)
            scr = (pop["r3d"] > v) if MUT else (pop["r3d"] < v); return np.where(scr, 1.0, gpq)
        tau = (2 * GP * pop["Mt"] * MSP / pop["r3d"] ** 3 + T_HOST) / v; return mix(Sfun(tau, INF), gpq)
    def gpool(f, lab, spec, set_):
        pops = SAVED[f] if set_ == "S4" else EXT; out = []
        for k_, pop in enumerate(pops):
            kk = f"{set_}|{f}|{lab}|{k_}"
            if kk not in C:
                if STOP["flag"]: dump(CK, C); P("SIGTERM: checkpoint written"); sys.exit(143)
                gam = gamma_of(f, pop, spec)
                C[kk] = fit(f, vt_custom(pop, np.sqrt(np.maximum(gam, 0))), pop, np.random.default_rng([20261208, 0 if f == "canonical" else 1, k_, 0 if set_ == "S4" else 1]))
            out.append(C[kk])
        return float(np.mean(out)), out
    pts = [(lab, ("L", L)) for lab, L in LPTS] + [(lab, ("T", T)) for lab, T in TPTS] + [("ALL", ("L", math.inf))]
    if not MUT: pts += [("TWS1", ("T", None))]
    R = {}
    for f in FOOT:
        R[f] = {}
        for lab, spec in pts:
            if lab == "TWS1": spec = ("T", TSTAR[f])
            m4, e4 = gpool(f, lab, spec, "S4"); me, ee = gpool(f, lab, spec, "EXT")
            R[f][lab] = dict(S4=m4, S4_each=e4, EXT=me, EXT_each=ee, EXT_spread=float(np.std(ee)))
            if len(C) % 40 == 0: dump(CK, C)
        dump(CK, C)
        P(f"[{f}] {len(R[f])} points; L 0 S4 {R[f]['0']['S4']:.5f}; all screened {R[f]['ALL']['S4']:.5f}; form B {R[f][FORMB]['S4']:.5f}; peak RSS {peak_gb():.3f} GB")
    if not MUT:
        r0 = {f: TWR1J["G2"][f]["rows"] for f in FOOT}
        e1 = max(abs(R[f]["0"]["S4"] - r0[f][0]["mean"]) for f in FOOT); e2 = max(abs(R[f]["ALL"]["S4"] - r0[f][-1]["mean"]) for f in FOOT)
        e3 = max(abs(R[f]["TWS1"]["S4"] - {"canonical": 1.17875, "alt": 1.22625}[f]) for f in FOOT)
        check("K0_g2_bare", e1 <= 1e-4, f"L = 0 reproduces TWR1's bare row 1.146875 / 1.206875, max |d| {e1:.1e} (line 1e-4)")
        check("K0_g2_newton", e2 <= 1e-4, f"every pair screened reproduces 0.9925 / 1.013125, max |d| {e2:.1e} (line 1e-4)")
        check("K0_g2_tidal", e3 <= 1e-4, f"tidal step at TWS1's T* reproduces 1.17875 / 1.22625, max |d| {e3:.1e} (line 1e-4)")
    RES.update(rows=R)
    if os.path.exists(CK): os.remove(CK)
    finish(1 if FAILS else 0)

# ================================================================================================ SPARC: G10a
if MODE == "sparc":
    SG = os.path.join(REPO, "closure_2026_12_08/SGS1_sparc_grader_under_soft_screen/sgs1.py")
    src = open(SG).read(); mk = "# ------------------------------------------------------------------ main"; assert src.count(mk) == 1
    old = sys.argv; sys.argv = [SG, "dry"]; g = dict(__file__=SG, __name__="sgs1_jgs1"); exec(compile(src[:src.index(mk)], "sgs1.py (to main)", "exec"), g); sys.argv = old
    assert g["PIN_OK"], "SGS1 pins do not match"
    tide0, Sfun0 = g["tide"], g["Sfun"]
    def tide_j(q, gg, Mbs, reading):
        if reading == "R": return np.broadcast_to(q["Rm"][:, None], gg.shape)
        return tide0(q, gg, Mbs, reading)
    def Sfun_j(T, n, Ts):
        if n == "STEP": return ((T < Ts) if MUT else (T >= Ts)).astype(float)      # S = 0 inside L (MUTATE: outside L)
        return Sfun0(T, n, Ts)
    g["tide"], g["Sfun"] = tide_j, Sfun_j
    g["setup"](); LINE = g["LINE"]
    S1 = json.load(open(os.path.join(REPO, "closure_2026_12_08/SGS1_sparc_grader_under_soft_screen/sgs1_stage1.json")))
    R = {}
    for f in FOOT:
        u = g["run"](f, None, None); fixk = {r["name"]: r["k"] for r in u["rows"]}; base = u["all"]["rms"]; R[f] = dict(base=base, rows={})
        for lab, L in LPTS:
            if L == 0: a = u
            else: a = g["run"](f, ("STEP", L, "R"), fixk)
            nscr = sum(x["S_n"] - x["S_sum"] for x in a["rows"])
            R[f]["rows"][lab] = dict(rms=a["all"]["rms"], holds=bool(a["all"]["rms"] <= LINE), points_screened=float(nscr))
        for lab, T in TPTS:
            a = g["run"](f, (math.inf, T, "T_A"), fixk); R[f]["rows"][lab] = dict(rms=a["all"]["rms"], holds=bool(a["all"]["rms"] <= LINE))
        P(f"[{f}] unscreened rms {base:.5f} (line {LINE}); form B L {R[f]['rows'][FORMB]['rms']:.5f}; largest L {R[f]['rows'][LPTS[-1][0]]['rms']:.5f}")
    if not MUT:
        ref = {f: S1["K0"]["footings"][f]["rms"] for f in FOOT} if "K0" in S1 else None
        e = max(abs(R[f]["base"] - ref[f]) for f in FOOT) if ref else float("nan")
        check("K0_sparc", ref is not None and e <= 1e-4, f"L = 0 reproduces SGS1 K0's PD1 rms ({', '.join(f'{ref[f]:.5f}' for f in FOOT) if ref else 'missing'}), max |d| {e:.1e} (line 1e-4)")
    RES.update(rows=R, line=LINE); finish(1 if FAILS else 0)

# ================================================================================================ EDGE: G11a, G13a
if MODE == "edge":
    EH = json.load(open(os.path.join(REPO, "closure_2026_12_08/EHS1_one_edge_halo_scan/ehs1.json")))
    EH2 = json.load(open(os.path.join(REPO, "closure_2026_12_08/EHS1_one_edge_halo_scan/ehs1_hf230.json")))
    LF = json.load(open(os.path.join(REPO, "closure_2026_12_08/LFX1_like_for_like_fail_ledger/lfx1_g13a.json")))
    from scipy.stats import chi2 as CH
    FS = ["0.15", "0.2", "0.3", "0.4", "0.5", "0.6", "0.75", "0.9", "1.1", "1.3", "1.5"]
    EDGES = [("rule6", None, None)] + [(f"{v}|{fs}", v, fs) for v in ("N", "D") for fs in FS]
    def g11(run):
        five = all(run["groups"][k]["inside"] for k in ("G100", "G200", "G300", "G1M", "G3M"))
        p = float(CH.sf(run["chi2"], run["n"])) if "n" in run else float(run.get("p", 0.0))
        return dict(five_inside=five, chi2=run["chi2"], p=p, word="PASSES" if (five and p >= 0.01) else "FAILS",
                    groups={k: (run["groups"][k]["logA"], run["groups"][k]["nsig"]) for k in run["groups"]})
    # G13a surrogate: EHS1 stage 2's dsig_law, exec'd from its source with its own imports
    src = open(os.path.join(REPO, "closure_2026_12_08/EHS1_one_edge_halo_scan/ehs1.py")).read()
    sys.path.insert(0, os.path.join(REPO, "closure_2026_12_08/EFG1_external_field_on_g11a")); import efg1_core as C_; sys.path.pop(0)
    sys.path.insert(0, os.path.join(REPO, "closure_2026_12_08/TAS1_turnaround_shell")); import tas1_shell as TSH; sys.path.pop(0)
    ns = dict(np=np, math=math, C=C_, TSH=TSH); exec(compile(block(src, "EDG = np.logspace(np.log10(0.15)", "RTA, MTA = 7.85, 9.6e14"), "ehs1.py:dsig_law", "exec"), ns)
    dsig_law, RC = ns["dsig_law"], ns["RC"]; RTA, MB = 7.85, 9.6e14 / 6.41
    A0E = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
    st2 = EH["stage2"]; e_s2 = 0.0
    for f in FOOT:
        fb = st2[f]["best_f"]; r = dsig_law(MB, A0E[f], fb * RTA) / dsig_law(MB, A0E[f], 1e9); e_s2 = max(e_s2, float(np.max(np.abs(r / np.array(st2[f]["ratio"]) - 1))))
    check("K0_g13a_route", e_s2 <= 1e-9, f"dsig_law reproduces EHS1 stage 2's ratios at its best f, max rel {e_s2:.1e} (line 1e-9)")
    outer = RC >= 1.42 * 0.999
    cell = {f: {fs_: {h: LF["cells"][f"OFF|{fs_}"][f][h]["G-OUT-M3"] for h in ("h0672", "h0686")} for fs_ in ("0.034", "0.0615")} for f in FOOT}
    e_z = max(abs(cell[f][fs_][h]["Z"] - LF["formB_ref"][f][fs_][h]) for f in FOOT for fs_ in cell[f] for h in cell[f][fs_])
    e_z1 = max(abs((c["meas"] - c["pred"] * 1.0) / c["s"] - c["Z"]) for f in FOOT for fs_ in cell[f] for c in cell[f][fs_].values())
    check("K0_g13a", e_z <= 1e-9 and e_z1 <= 1e-9, f"G13a surrogate at R = 1 reproduces ZN4's form B Z (cells vs formB_ref {e_z:.1e}; (meas - pred)/s vs Z {e_z1:.1e}; line 1e-9)")
    R = {}
    for f in FOOT:
        R[f] = {}
        k0 = EH["runs"][f"K0r6|{f}"]
        for lab, v, fs in EDGES:
            if v is None: run = k0; Rf = 1.0; ratio = [1.0] * len(RC)
            else:
                run = EH["runs"][f"S|{f}|0|{v}|{fs}"]
                ratio = (dsig_law(MB, A0E[f], float(fs) * RTA) / dsig_law(MB, A0E[f], 1e9)).tolist(); Rf = float(max(np.array(ratio)[outer]))
            w11 = g11(run)
            zs = {fs_: {h: (c["meas"] - c["pred"] * Rf) / c["s"] for h, c in cell[f][fs_].items()} for fs_ in cell[f]}
            g13 = "PASSES" if any(all(abs(z) <= 2 for z in zs[fs_].values()) for fs_ in zs) else "FAILS"
            hf = None
            if v is not None and f"S|{f}|{v}|{fs}" in EH2["runs"]: hf = g11(EH2["runs"][f"S|{f}|{v}|{fs}"])
            R[f][lab] = dict(G11a=w11, G13a=dict(R=Rf, Z=zs, word=g13, ratio=ratio, bound=v is not None), HF230=hf,
                             phi=None if fs is None else float(fs) / 0.49)
        e6 = abs(R[f]["rule6"]["G11a"]["chi2"] - k0["chi2"])
        P(f"[{f}] rule 6: G11a {R[f]['rule6']['G11a']['word']} (chi2 {k0['chi2']:.1f}), G13a {R[f]['rule6']['G13a']['word']} (Z {R[f]['rule6']['G13a']['Z']['0.034']['h0672']:+.3f})")
        for lab, v, fs in EDGES[1:]:
            r = R[f][lab]; P(f"   {lab}: G11a {r['G11a']['word']} (five {r['G11a']['five_inside']}, chi2 {r['G11a']['chi2']:.1f}, p {r['G11a']['p']:.2g}); G13a R {r['G13a']['R']:.4f} Z(0.034,h0672) {r['G13a']['Z']['0.034']['h0672']:+.3f} -> {r['G13a']['word']} (BOUND)"
                             + (f"; HF230 {r['HF230']['word']}" if r['HF230'] else ""))
    check("K0_g11a", all(R[f]["rule6"]["G11a"]["chi2"] == EH["runs"][f"K0r6|{f}"]["chi2"] for f in FOOT), "rule-6 row equals EHS1's K0r6 (0.0)")
    RES.update(rows=R, edges=[e[0] for e in EDGES], RC=RC.tolist()); finish(1 if FAILS else 0)

# ================================================================================================ GRADE
if MODE == "grade":
    L_ = lambda m: json.load(open(os.path.join(HERE, f"jgs1_{m}{'_MUTATE' if MUT else ''}.json")))
    LOC, BIN, G2J, SPJ = L_("local"), L_("bins"), L_("g2"), L_("sparc"); EDJ = json.load(open(os.path.join(HERE, "jgs1_edge.json")))
    up = [f"{n}:{k}" for J, n in ((LOC, "local"), (BIN, "bins"), (G2J, "g2"), (SPJ, "sparc"), (EDJ, "edge")) for k, v in J["checks"].items() if not v["ok"] and k != "KR"]
    kr = [n for J, n in ((LOC, "local"), (BIN, "bins"), (G2J, "g2"), (SPJ, "sparc"), (EDJ, "edge")) if not J["checks"].get("KR", {}).get("ok", False)]
    P(f"upstream control failures: {up}; KR failures: {kr}")
    BAND = {"canonical": (1.1614, 1.1814), "alt": (1.1917, 1.2267)}; CRIT = 14.067140449340169   # chi2 isf(0.05, 7)
    D10 = {"canonical": 21.68 * PC_M, "alt": 22.85 * PC_M}; PAL4_TA = 1.1732579192983985e-29
    ALT1 = json.load(open(os.path.join(REPO, "closure_2026_12_08/ALT1_screen_alternation_g2_g6/alt1.json")))
    GE = {}
    for f in FOOT:
        b = ALT1["footings"][f]["bands"]["P4"]; a0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}[f]
        GE[f] = dict(Sun=(2.32e-10, 2.32e-10), WB=(1.9e-10, 1.9e-10), P4=(b["g_int"][0] / b["g_ratio"][1], b["g_int"][1] / b["g_ratio"][0]), SP=(0.0, 0.014 * a0))
        P(f"[{f}] external-field brackets: Sun 2.32e-10, binaries 1.9e-10, Pal 4 [{GE[f]['P4'][0]:.3g}, {GE[f]['P4'][1]:.3g}] (D10's x_e bracket beside), SPARC [0, {GE[f]['SP'][1]:.3g}]")
    # per-length words of each class
    def cls_words(f, lab):
        lo, bi, gp, sp = LOC["rows"][f][lab], BIN["rows"][f][lab], G2J["rows"][f][lab], SPJ["rows"][f]["rows"][lab]
        g1 = "PASSES" if lo["g1_rule_pass"] else "FAILS"; g3 = "PASSES" if lo["g3_pass"] else "FAILS"
        lo_, hi_ = BAND[f]; g2r = "PASSES" if (bi["chi2"] <= CRIT and lo_ <= gp["S4"] <= hi_ and lo_ <= gp["EXT"] <= hi_) else "FAILS"
        g2n = "PASSES" if abs(gp["S4"] - G2J["rows"][f]["ALL"]["S4"]) <= 0.03 else "FAILS"
        if lab.startswith("T"): g6 = "PASSES" if TVAL[lab] <= PAL4_TA else "FAILS"
        else: g6 = "PASSES" if LVAL[lab] >= D10[f] else "FAILS"
        g10a = "PASSES" if sp["holds"] else "FAILS"
        return dict(G1=g1, G2R=g2r, G2N=g2n, G3=g3, G6=g6, G10a=g10a,
                    num=dict(Q2_park=lo["Q2_park"], worst_planet=lo["worst_planet"], chi2=bi["chi2"], S4=gp["S4"], EXT=gp["EXT"], EXT_spread=gp["EXT_spread"], rms=sp["rms"]))
    labs = [l for l, _ in LPTS] + [l for l, _ in TPTS]
    CW = {f: {lab: cls_words(f, lab) for lab in labs} for f in FOOT}
    EDGE = EDJ["edges"]; EW = {f: {e: dict(G11=EDJ["rows"][f][e]["G11a"]["word"], G13=EDJ["rows"][f][e]["G13a"]["word"]) for e in EDGE} for f in FOOT}
    ROWS = [f"G{i}" for i in range(17)]; CODE = {"PASSES": 0, "FAILS": 1, "NOT DECIDED": 2, "NOT GRADED": 3, "NOT EVALUABLE": 4}
    def assign(f, member):
        """member = ('L', L_hi, L_lo, g*) or ('T', lab): length label per class (Sun, WB, P4, SP); a class straddling g* gets both."""
        if member[0] == "T": return {c: [member[1]] for c in ("Sun", "WB", "P4", "SP")}
        _, hi, lo, gs = member; out = {}
        for c, (a, b) in GE[f].items():
            s = set()
            if b >= gs: s.add(hi)
            if a < gs: s.add(lo)
            out[c] = sorted(s)
        return out
    def worst(words): return "FAILS" if "FAILS" in words else "PASSES"
    def seventeen(f, member, edge, reading, formb=False):
        a = assign(f, member); cw = CW[f]
        w1 = worst([cw[l]["G1"] for l in a["Sun"]]); w3 = worst([cw[l]["G3"] for l in a["Sun"]])
        w2 = worst([cw[l]["G2R" if reading == "R" else "G2N"] for l in a["WB"]]); w6 = worst([cw[l]["G6"] for l in a["P4"]])
        w10a = worst([cw[l]["G10a"] for l in a["SP"]]); e = EW[f][edge]
        rel = "PASSES" if formb else "NOT GRADED"
        row = dict(G0="FAILS", G1=w1, G2=w2, G3=w3, G4=rel, G5=rel, G6=w6, G7="PASSES", G8=rel, G9=rel,
                   G10="FAILS", G11=e["G11"], G12="PASSES", G13=e["G13"], G14="PASSES", G15="NOT DECIDED", G16="NOT DECIDED")
        return row, dict(G10a=w10a, G0a=rel)
    def tally(row): return tuple(sum(1 for r in ROWS if row[r] == w) for w in ("PASSES", "FAILS", "NOT DECIDED", "NOT GRADED"))
    FRZ = {"canonical": [1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2], "alt": [1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]}
    RGT2R = {"canonical": [1, 0, 0, 0, 3, 3, 1, 0, 3, 3, 1, 1, 0, 1, 0, 2, 2], "alt": [1, 0, 0, 0, 3, 3, 1, 0, 3, 3, 1, 1, 0, 1, 0, 2, 2]}
    # ---- K0 form B
    K0 = {}; ok0 = True
    for f in FOOT:
        row, sub = seventeen(f, ("L", FORMB, FORMB, 1e-9), "rule6", "R", formb=True); codes = [CODE[row[r]] for r in ROWS]
        K0[f] = dict(row=row, codes=codes, tally=tally(row), match=codes == FRZ[f], G10a=sub["G10a"]); ok0 &= codes == FRZ[f] and sub["G10a"] == "PASSES"
        P(f"[{f}] K0 form B: {' '.join(f'{r}:{row[r][:2]}' for r in ROWS)}; tally {tally(row)}; G10a {sub['G10a']}; equals FRZ1 {codes == FRZ[f]}")
    check("K0_formB" + ("_MUTANT" if MUT else ""), ok0, "form B's seventeen words (and G10a PASSES) equal FRZ1.lean's on both footings")
    if MUT:
        RES.update(K0=K0, upstream=up)
        P("MUTATE: the reversed step must make K0 (form B) FAIL: " + ("BITES" if not ok0 else "DOES NOT BITE"))
        RES["mutate_bites"] = not ok0; FAILS[:] = [x for x in FAILS if not x.startswith("K0_formB")]
        if ok0: FAILS.append("MUTATE_bites")
        finish(0 if not ok0 else 1)
    # ---- K0 form B-G: the joint grader's lines on RGT2's committed numbers
    S2 = json.load(open(os.path.join(REPO, "closure_2026_12_08/RGT2_form_bg_regrade/rgt2_grade.json")))
    SF = json.load(open(os.path.join(REPO, "closure_2026_12_08/RGT2_form_bg_regrade/rgt2_sfa1.json")))
    K0B = {}; okb = True
    import re as _re
    for f in FOOT:
        d = S2["deciding"][f]
        q2 = float(_re.search(r"Q2 ([0-9.]+) x Park", d["G1"]).group(1)); c2 = float(_re.search(r"chi2 ([0-9.]+)", d["G2"]).group(1))
        s4 = float(_re.search(r"S4 ([0-9.]+)", d["G2"]).group(1)); ex = float(_re.search(r"EXT ([0-9.]+)", d["G2"]).group(1))
        wp = float(_re.search(r"worst planet ([0-9.]+)", d["G3"]).group(1)); pp = float(_re.search(r"PPN ([0-9.e+-]+) \(", d["G3"]).group(1))
        dl = float(_re.search(r"Delta >= ([0-9.]+)", d["G6"]).group(1)); rms = 0.0563 if f == "canonical" else 0.0558
        lo_, hi_ = BAND[f]
        row = dict(G0="FAILS", G1="PASSES" if q2 <= 1 else "FAILS", G2="PASSES" if (c2 <= CRIT and lo_ <= s4 <= hi_ and lo_ <= ex <= hi_) else "FAILS",
                   G3="PASSES" if (wp <= 1 and pp <= 2.3e-5) else "FAILS", G4="NOT GRADED", G5="NOT GRADED", G6="FAILS" if dl >= 3.84 else "PASSES",
                   G7="PASSES", G8="NOT GRADED", G9="NOT GRADED", G10="FAILS", G11=EW[f]["rule6"]["G11"], G12="PASSES", G13=EW[f]["rule6"]["G13"],
                   G14="PASSES", G15="NOT DECIDED", G16="NOT DECIDED")
        codes = [CODE[row[r]] for r in ROWS]; K0B[f] = dict(row=row, codes=codes, tally=tally(row), numbers=dict(Q2=q2, chi2=c2, S4=s4, EXT=ex, worst_planet=wp, ppn=pp, delta=dl, rms=rms))
        okb &= codes == RGT2R[f] and rms <= 0.0660
        P(f"[{f}] K0 form B-G: {' '.join(f'{r}:{row[r][:2]}' for r in ROWS)}; tally {tally(row)}; equals RGT2 {codes == RGT2R[f]}")
    check("K0_formBG", okb, "RGT2's committed numbers through the joint grader's lines give RGT2's seventeen on both footings")
    NE = bool(up) or not ok0 or not okb
    # ---- the sweep
    P("\n== The sweep (" + ("NOT EVALUABLE: a control failed" if NE else "controls pass") + ")")
    Llabs = [l for l, _ in LGRID]
    SCREEN = [("L", hi, lo, gs) for hi in Llabs for lo in Llabs for gs in GSTAR] + [("T", t) for t in TLAB]
    def mkey(m): return f"T|{m[1]}" if m[0] == "T" else f"L|{m[1]}|{m[2]}|{m[3]:g}"
    def single(m): return m[0] == "L" and (m[1] == m[2] or m[3] == 1e-9)
    SW = {}; BEST = {}; EVER = {}; PAIRS = {}; TPL = {}; SUBF = {}
    MOV = ["G1", "G2", "G3", "G6", "G10", "G11", "G13"]
    tables = {}
    for f in FOOT:
        # rows separate: group screen members by (G1, G2, G3, G6, is form B's screen, subfamily), edges by (G11, G13, is rule 6)
        EG = {}
        for e in EDGE: EG.setdefault((EW[f][e]["G11"], EW[f][e]["G13"], e == "rule6"), []).append(e)
        for rd in ("R", "N"):
            key = f"{f}|{rd}"; scr_rows = {}; SG = {}
            for m in SCREEN:
                row, sub = seventeen(f, m, "rule6", rd); sw = {r: row[r] for r in ("G1", "G2", "G3", "G6")}; scr_rows[mkey(m)] = (m, sw, sub["G10a"])
                fam = "tidal" if m[0] == "T" else ("single" if single(m) else "two-length")
                isB = m[0] == "L" and m[1] == FORMB and m[2] == FORMB
                SG.setdefault((sw["G1"], sw["G2"], sw["G3"], sw["G6"], isB, fam), []).append(mkey(m))
            tables[key] = scr_rows
            best = None; best_groups = []; ever = {r: False for r in ROWS}; together = {}; tpl_best = None; tpl_groups = []
            sub_best = {"single": None, "two-length": None, "tidal": None}; sub_g2g6 = {"single": False, "two-length": False, "tidal": False}
            any_all = False; n_members = 0
            for sk, smem in SG.items():
                for ek, emem in EG.items():
                    formb = sk[4] and ek[2]; rel = "PASSES" if formb else "NOT GRADED"
                    row = dict(G0="FAILS", G1=sk[0], G2=sk[1], G3=sk[2], G4=rel, G5=rel, G6=sk[3], G7="PASSES", G8=rel, G9=rel, G10="FAILS",
                               G11=ek[0], G12="PASSES", G13=ek[1], G14="PASSES", G15="NOT DECIDED", G16="NOT DECIDED")
                    t = tally(row); passed = [r for r in ROWS if row[r] == "PASSES"]; nm = len(smem) * len(emem); n_members += nm
                    if all(row[r] == "PASSES" for r in ROWS if r != "G0"): any_all = True
                    for r in passed: ever[r] = True
                    for a_, b_ in itertools.combinations(passed, 2): together[(a_, b_)] = True
                    sc = (t[0], -t[1]); grp = dict(tally=t, row=row, n=nm, screens=smem[:6], n_screens=len(smem), edges=emem)
                    if best is None or sc > best: best, best_groups = sc, [grp]
                    elif sc == best: best_groups.append(grp)
                    tp = sum(1 for r in MOV if row[r] == "PASSES")
                    if tpl_best is None or tp > tpl_best: tpl_best, tpl_groups = tp, [grp]
                    elif tp == tpl_best: tpl_groups.append(grp)
                    fam = sk[5]; sub_best[fam] = max(sub_best[fam] or (-1, 0), sc)
                    if sk[1] == "PASSES" and sk[3] == "PASSES": sub_g2g6[fam] = True
            never_together = [f"{a_}+{b_}" for a_, b_ in itertools.combinations([r for r in ROWS if ever[r]], 2) if not together.get((a_, b_))]
            BEST[key] = dict(score=list(best), tally=best_groups[0]["tally"], n_members=sum(g_["n"] for g_ in best_groups), groups=best_groups)
            EVER[key] = ever; PAIRS[key] = never_together
            TPL[key] = dict(count=tpl_best, n_members=sum(g_["n"] for g_ in tpl_groups), groups=tpl_groups)
            SUBF[key] = dict(best={k: (None if v is None else list(v)) for k, v in sub_best.items()}, G2_and_G6=sub_g2g6)
            word = "NOT EVALUABLE" if NE else ("A MEMBER PASSES EVERY GATE BUT G0b" if any_all else "NO MEMBER PASSES")
            SW[key] = word
            P(f"\n[{f} | G2 reading {rd}] WORD: {word}   ({n_members} members graded)")
            for g_ in best_groups[:4]:
                P(f"   best tally {g_['tally']} (P/F/ND/NG): {g_['n']} members, screens e.g. {g_['screens'][:3]} ({g_['n_screens']}), edges {g_['edges'][:4]}")
            P(f"   rows passing for some member: {[r for r in ROWS if ever[r]]}; never: {[r for r in ROWS if not ever[r]]}")
            P(f"   template count (of {MOV}): best {tpl_best}, {TPL[key]['n_members']} members; e.g. screens {tpl_groups[0]['screens'][:3]}, edges {tpl_groups[0]['edges'][:3]}")
            P(f"   pairs never passing together (rows that each pass somewhere): {never_together}")
            P(f"   subfamilies: best (P, -F) {SUBF[key]['best']}; G2 and G6 both pass: {sub_g2g6}")
    # ---- G2 slice and the two-length window, per footing (information)
    P("\n== Per-length class words (L label: G1 G2R G2N G3 G6 G10a | chi2 S4 EXT rms)")
    for f in FOOT:
        P(f"[{f}]")
        for lab in labs:
            w = CW[f][lab]; n = w["num"]; Lm = LVAL.get(lab)
            P(f"   {lab:>8} {'' if Lm is None else f'{Lm / AU_M / 1e3:10.3f} kAU'}{'' if Lm is not None else f'T* {TVAL[lab]:.3g}':>14}: {w['G1'][:2]} {w['G2R'][:2]} {w['G2N'][:2]} {w['G3'][:2]} {w['G6'][:2]} {w['G10a'][:2]} | "
              f"{n['chi2']:7.2f} {n['S4']:.4f} {n['EXT']:.4f}+-{n['EXT_spread']:.4f} {n['rms']:.4f}")
    P("\n== Edge words (G11a on B21, G13a BOUND)")
    for f in FOOT:
        P(f"[{f}] " + "; ".join(f"{e} {EW[f][e]['G11'][:2]}/{EW[f][e]['G13'][:2]}" for e in EDGE))
    # ---- tables
    with gzip.open(os.path.join(HERE, "jgs1_screen_members.csv.gz"), "wt", newline="") as fh:
        wr = csv.writer(fh); wr.writerow(["footing", "reading", "member", "L_hi", "L_lo", "g_star", "T_star", "G1", "G2", "G3", "G6", "G10a"])
        for key, rows in tables.items():
            f, rd = key.split("|")
            for mk, (m, sw, g10a) in rows.items():
                wr.writerow([f, rd, mk] + ([m[1], m[2], f"{m[3]:g}", ""] if m[0] == "L" else ["", "", "", m[1]]) + [sw["G1"], sw["G2"], sw["G3"], sw["G6"], g10a])
    # committed form of the screen table: every member falls in one group of identical screen words; the group lists its
    # members' parameter values (the full per-member file above is git-ignored and regenerated by this mode in seconds)
    with open(os.path.join(HERE, "jgs1_screen_groups.csv"), "w", newline="") as fh:
        wr = csv.writer(fh); wr.writerow(["footing", "reading", "G1", "G2", "G3", "G6", "G10a", "n_members", "n_tidal", "L_hi_values", "L_lo_values", "g_star_values", "T_star_values"])
        for key, rows in tables.items():
            f, rd = key.split("|"); grp = {}
            for mk, (m, sw, g10a) in rows.items(): grp.setdefault((sw["G1"], sw["G2"], sw["G3"], sw["G6"], g10a), []).append(m)
            for k_, ms in sorted(grp.items()):
                Lm_ = [m for m in ms if m[0] == "L"]; Tm_ = [m for m in ms if m[0] == "T"]
                wr.writerow([f, rd, *k_, len(ms), len(Tm_), " ".join(sorted({m[1] for m in Lm_}, key=LLAB.index)), " ".join(sorted({m[2] for m in Lm_}, key=LLAB.index)),
                             " ".join(f"{x:g}" for x in sorted({m[3] for m in Lm_})), " ".join(m[1] for m in Tm_)])
    with open(os.path.join(HERE, "jgs1_edge_members.csv"), "w", newline="") as fh:
        wr = csv.writer(fh); wr.writerow(["footing", "edge", "phi", "G11a", "G13a", "G13a_R", "G11a_chi2", "G11a_p", "HF230_G11a"])
        for f in FOOT:
            for e in EDGE:
                r = EDJ["rows"][f][e]; wr.writerow([f, e, r["phi"], r["G11a"]["word"], r["G13a"]["word"], r["G13a"]["R"], r["G11a"]["chi2"], r["G11a"]["p"], (r["HF230"] or {}).get("word", "")])
    with open(os.path.join(HERE, "jgs1_length_classes.csv"), "w", newline="") as fh:
        wr = csv.writer(fh); wr.writerow(["footing", "label", "L_m", "T_star", "G1", "G2R", "G2N", "G3", "G6", "G10a", "Q2_park", "worst_planet", "chi2", "S4", "EXT", "EXT_spread", "rms"])
        for f in FOOT:
            for lab in labs:
                w = CW[f][lab]; n = w["num"]; wr.writerow([f, lab, LVAL.get(lab, ""), TVAL.get(lab, ""), w["G1"], w["G2R"], w["G2N"], w["G3"], w["G6"], w["G10a"],
                                                           n["Q2_park"], n["worst_planet"], n["chi2"], n["S4"], n["EXT"], n["EXT_spread"], n["rms"]])
    # ---- Lean
    def lb(b): return "true" if b else "false"
    L = ["-- JGS1: joint grader bookkeeping, written by jgs1.py grade. Codes 0 PASSES, 1 FAILS, 2 NOT DECIDED, 3 NOT GRADED.",
         "-- Lean checks the bookkeeping (word lists, tallies, per-row 'passes for some member' flags), not the physics.",
         "def count (c : Nat) (l : List Nat) : Nat := (l.filter (fun x => x == c)).length"]
    th = []
    for f in FOOT:
        F = f.capitalize()
        L += [f"def formB{F} : List Nat := {K0[f]['codes']}", f"def frz1{F} : List Nat := {FRZ[f]}",
              f"def formBG{F} : List Nat := {K0B[f]['codes']}", f"def rgt2{F} : List Nat := {RGT2R[f]}"]
        th += [f"theorem k0_formB_{f} : formB{F} = frz1{F} := by decide", f"theorem k0_formBG_{f} : formBG{F} = rgt2{F} := by decide",
               f"theorem tally_formB_{f} : count 0 formB{F} = 10 ∧ count 1 formB{F} = 5 ∧ count 2 formB{F} = 2 := by decide"]
        for rd in ("R", "N"):
            key = f"{f}|{rd}"; tag = f"{F}{rd}"
            L.append(f"def ever{tag} : List Bool := [{', '.join(lb(EVER[key][r]) for r in ROWS)}]")
            th.append(f"theorem noMemberPasses_{f}_{rd} : ((ever{tag}.drop 1).all (fun b => b)) = false := by decide")
            for i, r in enumerate(ROWS):
                if not EVER[key][r] and r in ("G10", "G11", "G13", "G15", "G16"):
                    th.append(f"theorem never_{r}_{f}_{rd} : ever{tag}.getD {i} true = false := by decide")
            bt = BEST[key]["tally"]; L.append(f"def best{tag} : Nat × Nat × Nat × Nat := ({bt[0]}, {bt[1]}, {bt[2]}, {bt[3]})")
            th.append(f"theorem bestSum_{f}_{rd} : best{tag}.1 + best{tag}.2.1 + best{tag}.2.2.1 + best{tag}.2.2.2 = 17 := by decide")
    open(os.path.join(HERE, "JGS1.lean"), "w").write("\n".join(L + th) + "\n")
    Lm = list(L); i = [k for k, s in enumerate(Lm) if s.startswith("def everCanonicalR")][0]
    flags = [EVER["canonical|R"][r] for r in ROWS]; flags[11] = True      # PLANTED FALSE: G11 passes for some member
    Lm[i] = f"def everCanonicalR : List Bool := [{', '.join(lb(b) for b in flags)}]"
    thm = [t for t in th if "never_G11_canonical_R" in t] or ["theorem never_G11_canonical_R : everCanonicalR.getD 11 true = false := by decide"]
    open(os.path.join(HERE, "JGS1_MUTATE.lean"), "w").write("\n".join(Lm + ["-- PLANTED FALSE: G11 passes for some member on canonical. Must not compile."] + thm) + "\n")
    RES.update(K0=K0, K0_BG=K0B, words=SW, best=BEST, ever=EVER, never_together=PAIRS, template=TPL, subfamilies=SUBF,
               class_words=CW, edge_words=EW, ext_brackets=GE, upstream=up, n_screen=len(SCREEN), n_edge=len(EDGE))
    finish(1 if FAILS else 0)
