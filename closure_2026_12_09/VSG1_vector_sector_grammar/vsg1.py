"""VSG1 (FROZEN_CRITERIA.md, origin 430e65b2db): the vector sectors ASG1 left NOT EVALUATED (AeST carrier A, TeVeS carrier
D) through ASG1's funnel and gate card with the record's graders, plus Part G: separation-independent velocity keys on
JGS1's G2 graders.   Usage:  python3 vsg1.py [--mutate]
kappa = 1/2 and 5.41 FITTED.  Footings never pooled.  Adopts nothing; changes no gate word.  No network."""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, json, math, time, signal, resource, itertools
from fractions import Fraction as Fr_
import numpy as np

T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
MUT = "--mutate" in sys.argv; SFX = "MUTATE" if MUT else "main"
OUT, FAILS = [], []; RES = dict(lane="VSG1", mutate=MUT, note="kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing")
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(name, ok, msg):
    ok = bool(ok); P(f"  [{'ok' if ok else 'FAIL'}] {name}: {msg}")
    if not ok: FAILS.append(name)
    RES.setdefault("checks", {})[name] = dict(ok=ok, msg=msg)
def peak_gb(): return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 ** 3 if sys.platform == "darwin" else 1024 ** 2)
def dump(path, obj): tmp = path + ".tmp"; json.dump(obj, open(tmp, "w"), indent=1, default=float); os.replace(tmp, path)
CK = os.path.join(HERE, f"vsg1_{SFX}_ckpt.json"); STATE = json.load(open(CK)) if os.path.exists(CK) else {}
def finish(code):
    RES.update(failed=FAILS, wall_s=time.time() - T0, peak_rss_gb=peak_gb())
    P(f"\nfailed checks: {len(FAILS)} {FAILS}; wall {time.time() - T0:.0f} s; peak RSS {peak_gb():.3f} GB")
    dump(os.path.join(HERE, f"vsg1_{SFX}.json"), RES); open(os.path.join(HERE, f"vsg1_{SFX}.out"), "w").write("\n".join(OUT) + "\n")
    if code == 0 and os.path.exists(CK): os.remove(CK)
    sys.exit(code)
P(f"VSG1 {SFX}; kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing; changes no gate word; no network")
FOOT = ("canonical", "alt"); CRIT = 14.067140449340169
BAND = {"canonical": (1.1614, 1.1814), "alt": (1.1917, 1.2267)}

# ================================================================== Part G: JGS1's G2 bins grader, exec'd from pinned source
P("\n================ Part G: separation-independent keys on JGS1's G2 graders")
JGS = os.path.join(REPO, "closure_2026_12_08/JGS1_joint_gate_search/jgs1.py")
src = open(JGS).read(); cut = src.index("# ================================================================================================ LOCAL")
old = sys.argv; sys.argv = [JGS, "bins"]
GJ = dict(__file__=JGS, __name__="jgs1_vsg1"); exec(compile(src[:cut], "jgs1.py (prelude)", "exec"), GJ); sys.argv = old
STOP = {"flag": False}
g, tsrc = GJ["tss_ns"]("bins")
blk = GJ["block"](tsrc, "    SUN = json.load(open(os.path.join(HERE, f\"tss1_sun{ADD}.json\")))\n    SRC_DATA", "    # MUTATE: S on the phantom density")
exec(compile(blk, "tss1.py:bins setup", "exec"), g)
template, chi2, GPQ, popF = g["template"], g["chi2"], g["GPQ"], g["popF"]
signal.signal(signal.SIGTERM, lambda *a: STOP.__setitem__("flag", True))   # ours, after JGS1's and TSS1's
LV = GJ["LVAL"]; R3D = popF["r3d"]; NPAIR = len(R3D)
if MUT: GPQ = {f: 2.0 - GPQ[f] for f in FOOT}            # MUTATE: the boost turned into a deficit; K-G2's bare row must fail
P(f"JGS1/TSS1 bins grader loaded: {NPAIR} pairs; peak RSS {peak_gb():.3f} GB")
FG = [round(0.05 * i, 2) for i in range(21)]; EG = [0, 0.5, 1, 1.1, 1.2, 1.3, 1.5, 1.75, 2, 2.5, 3]
LG = ["0", "k0", "k4", "k8", "k12", "k16", "k20", "k24", "k28", "k32", "25pc"]
def mask(fi, f):
    rng = np.random.default_rng([20261209, fi]); return rng.random(NPAIR) < f
def gam_of(fo, f, E, L, keep):
    gm = np.where(keep, 1 + E * (GPQ[fo] - 1), 1.0); return np.where(R3D < LV[L], 1.0, gm)
def gam_exp(fo, f, E, L):
    return np.where(R3D < LV[L], 1.0, 1 + f * E * (GPQ[fo] - 1))
GRID = STATE.get("G", {})
for fo in FOOT:
    GRID.setdefault(fo, {})
    for fi, f in enumerate(FG):
        keep = mask(fi, f)
        for E in EG:
            for L in LG:
                k = f"{f}|{E}|{L}"
                if k in GRID[fo]: continue
                if STOP["flag"]: STATE["G"] = GRID; dump(CK, STATE); P("SIGTERM: checkpoint written"); sys.exit(143)
                c = float(chi2(template(gam_of(fo, f, E, L, keep), fo)))
                ce = float(chi2(template(gam_exp(fo, f, E, L), fo))) if L == "0" else None
                GRID[fo][k] = dict(chi2=c, chi2_exp=ce)
        STATE["G"] = GRID; dump(CK, STATE)
    P(f"  [{fo}] {len(GRID[fo])} points; peak RSS {peak_gb():.3f} GB; {time.time() - T0:.0f} s")
# K-G2 controls
eb = max(abs(GRID[fo]["1.0|1|0"]["chi2"] - {"canonical": 48.83, "alt": 84.54}[fo]) for fo in FOOT)
en = max(max(abs(GRID[fo][f"0.0|{E}|0"]["chi2"] - 27.67) for E in EG) for fo in FOOT)
ee = max(max(abs(GRID[fo][f"{f}|0|0"]["chi2"] - 27.67) for f in FG) for fo in FOOT)
el = max(abs(GRID[fo]["1.0|1|25pc"]["chi2"] - 27.67) for fo in FOOT)
check("K_G2", max(eb, en, ee, el) <= 0.01, f"(f,E,L) = (1,1,0) gives 48.83 / 84.54 (|d| {eb:.4f}); f = 0 gives 27.67 (|d| {en:.4f}); "
      f"E = 0 gives 27.67 (|d| {ee:.4f}); (1,1,25pc) gives 27.67 (|d| {el:.4f}); line 0.01")
GBEST = {}
for fo in FOOT:
    items = sorted(GRID[fo].items(), key=lambda kv: kv[1]["chi2"])
    low = [(k, v["chi2"]) for k, v in items if v["chi2"] <= CRIT]
    best_k, best_v = items[0]
    bestL0 = min(((k, v) for k, v in GRID[fo].items() if k.endswith("|0")), key=lambda kv: kv[1]["chi2"])
    bestexp = min(((k, v) for k, v in GRID[fo].items() if v["chi2_exp"] is not None), key=lambda kv: kv[1]["chi2_exp"])
    trans = min(GRID[fo][f"{f}|1|0"]["chi2"] for f in FG if 0 < f < 1)
    GBEST[fo] = dict(min_chi2=best_v["chi2"], at=best_k, n_pass_chi2=len(low), pass_points=low[:40], best_L0=[bestL0[0], bestL0[1]["chi2"]],
                     best_expectation_form=[bestexp[0], bestexp[1]["chi2_exp"]], transonic_min_chi2=trans,
                     f0_chi2=GRID[fo]["0.0|1|0"]["chi2"])
    P(f"  [{fo}] min chi2 {best_v['chi2']:.3f} at (f|E|L) {best_k}; points with chi2 <= {CRIT:.3f}: {len(low)}; best at L = 0: {bestL0[0]} "
      f"{bestL0[1]['chi2']:.3f}; expectation form best {bestexp[0]} {bestexp[1]['chi2_exp']:.3f}; transonic (0<f<1, E 1, L 0) min {trans:.3f}")
    for L in LG:
        row = [min(GRID[fo][f'{f}|{E}|{L}']['chi2'] for f in FG) for E in EG]
        P(f"     L {L:>5}: min over f of chi2 per E {dict(zip(EG, [round(x, 2) for x in row]))}")
# S4 / EXT only where chi2 passes (criteria section 1, Part G)
def fE(k): f_, E_, _ = k.split("|"); return float(f_) * float(E_)
NEED = {}                                                      # D1: sampling of the S4 / EXT points
for fo in FOOT:
    assert all(GRID[fo][f"{f}|{E}|{L}"]["chi2"] == GRID[fo][f"{f}|{E}|0"]["chi2"] for f in FG for E in EG for L in ("k0", "k4")), "k0/k4 differ from L = 0"
    pts = []
    for L in ("0", "k8", "k12"):
        ps = [(fE(k), -v["chi2"], k) for k, v in GRID[fo].items() if k.endswith("|" + L) and v["chi2"] <= CRIT]
        if ps: pts.append(max(ps)[2])
    if GBEST[fo]["n_pass_chi2"]: pts.append(GBEST[fo]["at"])
    pts += [f"{f}|{E}|0" for f, E in ((0.5, 0.5), (0.5, 1), (1.0, 1), (1.0, 1.5))]
    NEED[fo] = list(dict.fromkeys(pts))
    P(f"  [{fo}] D1 S4 / EXT points: {NEED[fo]}")
if any(NEED[fo] for fo in FOOT):
    P("  chi2 passes somewhere: computing JGS1's pooled S4 / EXT at those points")
    g2, tsrc2 = GJ["tss_ns"]("g2")
    blk2 = GJ["block"](tsrc2, "    CW1J = json.load(open(os.path.join(REPO, \"cw_lanes_2026_11_04", "    def gpool(f, n, T, set_=\"S4\"):")
    exec(compile(blk2, "tss1.py:g2 setup", "exec"), g2)
    SAVED, fit, vt_custom, SPQ, EXT, A0g = (g2[k] for k in ("SAVED", "fit", "vt_custom", "SPQ", "EXT", "A0"))
    def gpool(fo, f, E, L, set_):
        pops = SAVED[fo] if set_ == "S4" else EXT; out = []
        for k_, pop in enumerate(pops):
            gpq = SPQ[fo].gamma_avg((pop["g_true"] / A0g[fo]) ** -0.5)
            if MUT: gpq = 2.0 - gpq
            keep = np.random.default_rng([20261209, int(round(f * 20)), k_]).random(len(gpq)) < f
            gam = np.where(pop["r3d"] < LV[L], 1.0, np.where(keep, 1 + E * (gpq - 1), 1.0))
            out.append(fit(fo, vt_custom(pop, np.sqrt(np.maximum(gam, 0))), pop, np.random.default_rng([20261208, 0 if fo == "canonical" else 1, k_, 0 if set_ == "S4" else 1])))
        return float(np.mean(out))
    for fo in FOOT:
        for k in NEED[fo]:
            f, E, L = k.split("|"); f, E = float(f), float(E); sk = f"S4|{fo}|{k}"
            if sk not in STATE:
                if STOP["flag"]: dump(CK, STATE); P("SIGTERM: checkpoint written"); sys.exit(143)
                STATE[sk] = [gpool(fo, f, E, L, "S4"), gpool(fo, f, E, L, "EXT")]; dump(CK, STATE)
            s4, ex = STATE[sk]; lo, hi = BAND[fo]
            GRID[fo][k].update(S4=s4, EXT=ex, G2R="PASSES" if (GRID[fo][k]["chi2"] <= CRIT and lo <= s4 <= hi and lo <= ex <= hi) else "FAILS")
            P(f"   [{fo}] {k}: chi2 {GRID[fo][k]['chi2']:.3f} S4 {s4:.4f} EXT {ex:.4f} -> G2R {GRID[fo][k]['G2R']}")
G2PASS = {fo: [k for k in NEED[fo] if GRID[fo][k].get("G2R") == "PASSES"] for fo in FOOT}
MONO = {}
for fo in FOOT:
    row = [GRID[fo][f"{f}|{E}|0"] for f, E in ((0.5, 0.5), (0.5, 1), (1.0, 1), (1.0, 1.5))]
    s4s = [r["S4"] for r in row]; exs = [r["EXT"] for r in row]
    MONO[fo] = bool(all(np.diff(s4s) > 0) and all(np.diff(exs) > 0))
    top = [k for k in NEED[fo][:3]]
    below = all(GRID[fo][k]["S4"] < BAND[fo][0] and GRID[fo][k]["EXT"] < BAND[fo][0] for k in top)
    P(f"  [{fo}] D1 monotonicity row fE 0.25/0.5/1/1.5: S4 {[round(x, 4) for x in s4s]}, EXT {[round(x, 4) for x in exs]}; monotone {MONO[fo]}; "
      f"largest-fE passing points below the band: {below}")
    MONO[fo] = dict(monotone=MONO[fo], largest_fE_below_band=below, S4=s4s, EXT=exs)
RES["partG_D1"] = dict(points=NEED, mono=MONO)
GWORD = {fo: ("G2R PASSES FOR SOME KEY" if G2PASS[fo] else ("NO SEPARATION-INDEPENDENT KEY PASSES G2R" + ("" if (MONO[fo]["monotone"] and MONO[fo]["largest_fE_below_band"]) else " (READING INCOMPLETE: D1's monotone reading does not hold)"))) for fo in FOOT}
for fo in FOOT: P(f"  PART G WORD [{fo}]: {GWORD[fo]} {G2PASS[fo][:10]}")
RES["partG"] = dict(best=GBEST, word=GWORD, pass_points=G2PASS, grid={fo: GRID[fo] for fo in FOOT})
del g, popF, template                                         # free the bins population before Part V

# ================================================================== Part V: ASG1's graders, exec'd from pinned source
P("\n================ Part V: the vector-sector carriers through ASG1's funnel and card")
ASG = os.path.join(REPO, "closure_2026_12_09/ASG1_action_grammar_search/asg1.py")
asrc = open(ASG).read(); acut = asrc.index("# ================================================================== enumeration")
old = sys.argv; sys.argv = [ASG] + (["--mutate"] if MUT else [])
GA = dict(__file__=ASG, __name__="asg1_vsg1"); exec(compile(asrc[:acut], "asg1.py (to enumeration)", "exec"), GA); sys.argv = old
signal.signal(signal.SIGTERM, lambda *a: STOP.__setitem__("flag", True))
for n in GA["FAILS"]: check(f"ASG1_{n}", False, "an ASG1 control failed inside the exec'd source")
ROWS, CW, FRZ_ROW, LVALA, tally, worst = GA["ROWS"], GA["CW"], GA["FRZ_ROW"], GA["LVAL"], GA["tally"], GA["worst"]
G, MSUN, AU, PC, KPC, C = GA["G"], GA["MSUN"], GA["AU"], GA["PC"], GA["KPC"], GA["C"]
A0, nu_law, TEST, LMAX_PC = GA["A0"], GA["nu_law"], GA["TEST"], GA["LMAX_PC"]
MPC = 1e3 * KPC; LABS = GA["LG_LABELS"][1:]          # JGS1's 80 lengths

# ---- controls on the record's AeST formulas
def mass_pull_sun(mu, sign=+1): return sign * G * MSUN * mu ** 2 / 2
mu_c3 = math.sqrt(2) / (1.41 * MPC); pull = mass_pull_sun(mu_c3, -1 if MUT else +1)
check("K_C3", abs(pull / 7.0e-26 - 1) <= 0.02, f"mass term's extra pull GM mu^2/2 for the Sun at L_eq = sqrt(2)/mu = 1.41 Mpc: {pull:.3e} m/s^2 (C3: 7.0e-26, rel line 0.02)")
def alpha1_static(KB, J): return -4 * (2 + KB * J) / (1 + J)
a1 = alpha1_static(Fr_(1, 5), Fr_(1)); Jbig = Fr_(10) ** 12; a1inf = alpha1_static(Fr_(1, 5), Jbig)
check("K_AS3", a1 == Fr_(-22, 5) and abs(float(a1inf) + 0.8) < 1e-10, f"alpha1 = -4(2 + K_B J)/(1 + J): {a1} at K_B = 1/5, J = 1 (AS3 -22/5); {float(a1inf):.12f} at J = 1e12 (-4 K_B = -0.8)")
phis2 = GA["gw_dev"]("D", None)
check("K0_Dkill", abs(phis2 / 1.81e-6 - 1) <= 1e-2, f"ASG1's D GW number 2 phi_s = {phis2:.4e} (1.81e-6, rel line 1e-2)")
for f in FOOT:
    hl = GA["health"]("Q", "simple", "na", "Lstep", "25pc", f); d = GA["f1"]("Q", "simple", 1, "Lstep", "25pc", "rules", f)
    row = GA["card"]("Q", "simple", "na", (0.0, 0.0), "Lstep", "25pc", "rules", f, GA["gw_dev"]("Q", (0.0, 0.0)), hl) if (d <= 1e-3 and hl["ok"]) else None
    ok = row is not None and row == tuple(FRZ_ROW[r] for r in ROWS)
    check(f"K0_formB_{f}", ok, f"ASG1's card on the planted form B: (i) {d:.2e}, (ii) {hl['ok']}, row {'= FRZ1 (10/5/2/0)' if ok else row}")

# ---- carrier A
KB_G = [1e-6, 2.5e-5, 1e-4, 1e-3, 0.01, 0.05, 0.078, 0.2, 0.5]; LS_G = [10, 1e2, 1e3, 1e4, math.inf]
MU_G = [0.1, 1, 3, 10, 30, 100, 300, 1000, math.inf]            # 1/mu in Mpc
BR_G = ["static", "zero", "transonic"]; FR_G = ["CMB", "host"]; LF_G = ["physical", "short"]
GR_G = ["none"] + LABS; XA_G = ["none", "rules", "dust"]
C7_FAIL = {0.01, 0.05, 0.078, 0.5}
DEV = {}
def law_dev_A(f, ls, imu, br, fr):
    k = (f, ls, imu, br, fr)
    if k in DEV: return DEV[k]
    a0 = A0[f]; worst_ = 0.0
    a0e = a0 * (1 + 1 / ls) if math.isfinite(ls) else a0
    for T in TEST:
        gN, r = T["gN"], T["r"]; glaw = nu_law(gN / a0) * gN
        g = nu_law(gN / a0e) * gN
        if math.isfinite(imu):
            mu = 1 / (imu * MPC); wN = gN / glaw; rM = math.sqrt(G * T["Mb"] * MSUN / a0)
            dmu = wN * (mu * r) ** 2 / 2 + (1 - wN) * (mu ** 2 * r ** 3 / rM) * np.abs(np.log(mu * r) / 3 + 1 / 9)
            g = g * (1 + dmu)
        if fr == "CMB" and br in ("zero", "transonic"): g = gN        # moving galaxies lose their charge (AS3)
        worst_ = max(worst_, float(np.max(np.abs(g / glaw - 1))))
    DEV[k] = worst_; return worst_
def card_A(f, KB, ls, imu, br, fr, lf, gr, X):
    r = {}
    g0a = "NOT GRADED" if fr == "host" else "PASSES"
    g0b = "FAILS" if X == "rules" else "PASSES"; r["G0"] = worst([g0a, g0b])
    cw = CW[f]
    if gr != "none":
        w = cw[gr]; r.update(G1=w["G1"], G2=w["G2R"], G3=w["G3"], G6=w["G6"]); g10a = w["G10a"]
    elif br == "zero":
        r.update(G1="PASSES", G3="PASSES", G6="PASSES", G2="PASSES" if G2PASS[f] and any(k.startswith("0.0|") and k.endswith("|0") for k in G2PASS[f]) else "FAILS"); g10a = cw["0"]["G10a"]
    elif br == "transonic":
        r.update(G1="NOT GRADED", G3="NOT GRADED", G6="NOT GRADED", G2="PASSES" if any(k.endswith("|1|0") and 0 < float(k.split("|")[0]) < 1 for k in G2PASS[f]) else "FAILS"); g10a = cw["0"]["G10a"]
    else:
        w = cw["0"]; r.update(G1=w["G1"], G2=w["G2R"], G3=w["G3"], G6=w["G6"]); g10a = w["G10a"]
    if lf == "short" and gr == "none" and br != "zero": r["G1"] = "NOT GRADED"; r["G2"] = "NOT GRADED"
    r["G4"] = "PASSES"; r["G5"] = "PASSES"; r["G7"] = "PASSES"
    r["G8"] = "FAILS" if gr != "none" else "NOT GRADED"
    r["G9"] = "PASSES" if br == "zero" else ("FAILS" if 4 * KB > 1e-4 else "NOT GRADED")
    r["G10"] = worst([g10a, "FAILS"]); r["G11"] = "FAILS"; r["G13"] = "FAILS"
    lmax = LVALA[gr] if gr != "none" else 0.0
    r["G12"] = "PASSES" if lmax <= LMAX_PC * PC * (1 + 1e-9) else "NOT GRADED"
    r["G14"] = {"none": "FAILS", "rules": "PASSES"}.get(X) or ("FAILS" if KB in C7_FAIL else "NOT GRADED")
    r["G15"] = "NOT DECIDED"; r["G16"] = "NOT DECIDED" if lmax <= LMAX_PC * PC * (1 + 1e-9) else "NOT GRADED"
    return tuple(r[x] for x in ROWS)

def score(t): return (t[0], -t[1], -t[3])
def run_carrier(name, f, it, evaluate):
    cnt = dict(total=0, stop_i=0, stop_ii=0, stop_iii=0, prov_ii=0, graded=0); groups = {}; ever = set(); opt = None
    for m in it:
        cnt["total"] += 1
        res = evaluate(m)
        if res[0] != "graded": cnt["stop_" + res[0]] += 1; continue
        _, row, prov = res; cnt["graded"] += 1; cnt["prov_ii"] += int(prov); t = tally(row)
        for gg, w in zip(ROWS, row):
            if w == "PASSES": ever.add(gg)
        gk = "|".join(row)
        if gk not in groups: groups[gk] = dict(row=dict(zip(ROWS, row)), tally=list(t), n=0, examples=[])
        gr_ = groups[gk]; gr_["n"] += 1
        if len(gr_["examples"]) < 8: gr_["examples"].append(m)
        ot = (t[0] + t[3], t[1], t[2], 0)
        if opt is None or score(ot) > score(opt["tally"]): opt = dict(tally=list(ot), member=m, row=dict(zip(ROWS, row)))
    gl = sorted(groups.values(), key=lambda q: score(q["tally"]), reverse=True)
    beats = [q for q in gl if q["tally"][0] >= 11 and q["tally"][1] <= 5 and q["tally"][3] == 0]
    ties = [q for q in gl if tuple(q["tally"]) == (10, 5, 2, 0)]
    word = "BEATS FORM B" if beats else ("TIES" if ties else "NO MEMBER BEATS FORM B IN THIS GRAMMAR")
    never = [x for x in ROWS if x not in ever]
    P(f"  [{f}] carrier {name}: funnel {cnt}")
    for q in gl[:6]:
        P(f"     tally {q['tally']} n {q['n']:,}: e.g. {q['examples'][0]}; " + " ".join(f"{k}:{v[:2]}" for k, v in q["row"].items()))
    P(f"     word {word}; rows passing for no graded member {never}")
    if opt: P(f"     (information, post hoc) optimistic ceiling {opt['tally']} at {opt['member']}; NOT GRADED rows there: "
              f"{[k for k, v in opt['row'].items() if v == 'NOT GRADED']}")
    return dict(funnel=cnt, groups=gl[:40], n_groups=len(gl), word=word, never=never, optimistic=opt,
                beats=[dict(tally=q["tally"], n=q["n"], row=q["row"], examples=q["examples"]) for q in beats],
                ties=[dict(tally=q["tally"], n=q["n"], examples=q["examples"]) for q in ties])

def eval_A(f):
    def ev(m):
        KB, ls, imu, br, fr, lf, gr, X = m
        if law_dev_A(f, ls, imu, br, fr) > 1e-3: return ("i",)
        if gr != "none": return ("ii",)                              # CQ5 / I1: the beta_L graft is ill-posed
        return ("graded", card_A(f, KB, ls, imu, br, fr, lf, gr, X), True)
    return ev
# ---- carrier D
DL_G = [1, 1e-3, 1e-6, 1e-9, 5e-10, 0]; CM_G = ["off", "on"]; K_G = [0.01, 0.1]
FS = ["simple", "standard", "exp", "deep", "flipped"]; EXT = ["even", "odd", "newton"]
SD_G = [("none", None)] + [("Lstep", l) for l in LABS]; XD_G = ["none", "rules", "action"]
def eval_D(f):
    def ev(m):
        dl, cm, K, F, E, (key, sc), X = m
        if GA["f1"]("D", F, 1, key, sc, X, f) > 1e-3: return ("i",)
        hl = GA["health"]("D", F, E, key, sc, f)
        if not hl["ok"]: return ("ii",)
        gw = 0.0 if cm == "on" else dl * phis2
        if gw > 1e-15: return ("iii",)
        row = dict(zip(ROWS, GA["card"]("D", F, E, None, key, sc, X, f, gw, hl)))
        row["G4"] = "PASSES" if gw <= 1e-15 else "FAILS"
        row["G5"] = "PASSES" if (dl == 1 or cm == "on") else ("FAILS" if dl <= 1e-3 else "NOT GRADED")
        return ("graded", tuple(row[x] for x in ROWS), hl["prov"])
    return ev

RES["partV"] = {}
for f in FOOT:
    itA = itertools.product(KB_G, LS_G, MU_G, BR_G, FR_G, LF_G, GR_G, XA_G)
    nA = len(KB_G) * len(LS_G) * len(MU_G) * len(BR_G) * len(FR_G) * len(LF_G) * len(GR_G) * len(XA_G)
    itD = itertools.product(DL_G, CM_G, K_G, FS, EXT, SD_G, XD_G)
    nD = len(DL_G) * len(CM_G) * len(K_G) * len(FS) * len(EXT) * len(SD_G) * len(XD_G)
    P(f"\n  [{f}] a0 {A0[f]:.4e}: carrier A {nA:,} members, carrier D {nD:,} members")
    rA = run_carrier("A (AeST)", f, itA, eval_A(f)); rD = run_carrier("D (TeVeS)", f, itD, eval_D(f))
    assert rA["funnel"]["total"] == nA and rD["funnel"]["total"] == nD
    words = [rA["word"], rD["word"]]
    word = "BEATS FORM B" if "BEATS FORM B" in words else ("TIES" if "TIES" in words else "NO MEMBER BEATS FORM B IN THIS GRAMMAR")
    # (i)'s reach of the mass length, both branches of the frame, information
    reach = {f"{imu}": law_dev_A(f, math.inf, imu, "static", "host") for imu in MU_G}
    lsr = {f"{ls}": law_dev_A(f, ls, math.inf, "static", "host") for ls in LS_G}
    P(f"  [{f}] (i) deviation by 1/mu (Mpc): " + ", ".join(f"{k} {v:.3g}" for k, v in reach.items()))
    P(f"  [{f}] (i) deviation by lambda_s: " + ", ".join(f"{k} {v:.3g}" for k, v in lsr.items()))
    P(f"  [{f}] zero-speed / transonic in the CMB frame: deviation {law_dev_A(f, math.inf, math.inf, 'zero', 'CMB'):.3f} (galaxies lose the law)")
    P(f"  WORD [{f}]: {word}  (A: {rA['word']}; D: {rD['word']}; Part G: {GWORD[f]})")
    RES["partV"][f] = dict(A=rA, D=rD, word=word, mass_length_dev=reach, lambda_s_dev=lsr, nA=nA, nD=nD)
if MUT:
    P("\nMUTATE: ASG1's Lstep inverted, mass-term sign flipped, gamma_PQ -> 2 - gamma_PQ; each must bite")
    k0 = [c for c in FAILS if c.startswith("K0_formB")]; kc3 = "K_C3" in FAILS; kg2 = "K_G2" in FAILS
    FAILS[:] = [c for c in FAILS if not (c.startswith("K0_formB") or c in ("K_C3", "K_G2"))]
    check("MUTATE_bites", len(k0) == 2 and kc3 and kg2, f"K0_formB failed on {len(k0)} of 2 footings; K_C3 failed {kc3}; K_G2 failed {kg2}")
finish(1 if FAILS else 0)
