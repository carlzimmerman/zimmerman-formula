# PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
"""PA14 (PA14_CRITERIA.md): dark-medium halos from the medium's own formation physics (class D, collisionless, w = 0):
self-similar secondary infall (Fillmore & Goldreich 1984, Bertschinger 1985, epsilon = 1), halo mass from the observed
baryons times (1 + X) (no abundance matching), turnaround in the record's native background (omega_b, no h). Graded by
PA12's joint gate G* (imported read-only) on SPARC half A.
    python3 -I -B pa14.py [ALL|MUTATE]      -> pa14.out / pa14.json   (MUTATE -> pa14_MUTATE.out / .json, exits 1)
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing."""
import os, sys, json, math, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np
from scipy.integrate import solve_ivp
from scipy.signal import argrelextrema
HERE = os.path.dirname(os.path.abspath(__file__))
ARG = sys.argv[1] if len(sys.argv) > 1 else "ALL"
MUT = ARG == "MUTATE"; TAG = "_MUTATE" if MUT else ""
D1 = ARG == "D1"; OTAG = "_D1" if D1 else TAG          # D1 (PA14_DEPARTURE_D1_POST_RESULT.md): M(lambda_1) from the compiler's interpolator
sys.argv = [sys.argv[0]]
sys.path.insert(0, os.path.join(HERE, "..", "PA12_self_interacting_grader_second_repair"))
import pa12 as P12                                   # read-only (it imports pa10, pa8, pa7, pa5 read-only; changes directory)
os.chdir(HERE)
P7 = P12.P7; P5 = P12.P5; Q8 = P12.Q8; GAL = P12.GAL; NM = P12.NM; FEET = P12.FEET; UPS = P12.UPS; I50 = P12.I50
LINE = P12.LINE; BAN = P5.BANNER; GK = P7.GK
CACHE = os.path.join(HERE, "cache"); os.makedirs(CACHE, exist_ok=True)

X = 5.41; X_NAT = None                                # X_NAT set below from the native background
OMB = 0.0223081; NAT_OM, NAT_h = 0.2976016, 0.6856427
RHOC100 = 3 * 0.1 ** 2 / (8 * math.pi * GK)          # 3 (100 km/s/Mpc)^2 / (8 pi G) in Msun/kpc^3 (h = 1)
DTA = 9 * math.pi ** 2 / 16                          # EdS mean overdensity inside turnaround
X_NAT = (NAT_OM - OMB / NAT_h ** 2) / (OMB / NAT_h ** 2)
P_TA = 1.0 if MUT else 8 / 9                         # MUTATE: r_ta ~ t^1 instead of t^(8/9)

# ---------------------------------------------------------------- self-similar secondary infall (epsilon = 1)
A_EDS = math.pi ** 2 / 8
LG = np.geomspace(1e-5, 1.0, 301)
def make_M(lg, M, slope=0.75):
    ll = np.log(lg); lv = np.log(M)
    def Mof(lam):
        x = math.log(lam)
        if x <= ll[0]: return math.exp(lv[0] + slope * (x - ll[0]))
        if x >= ll[-1]: return 1.0
        return math.exp(np.interp(x, ll, lv))
    return Mof
def orbit(Mof, tau_max, rtol=1e-10, reflect=1e-5, p=P_TA):
    def f(u, y):
        tau = math.exp(u); s = y[0]; lam = s / tau ** p
        return [tau * y[1], -tau * A_EDS * tau ** (2 / 3) * Mof(lam) / s ** 2]
    segs = []; u0 = 0.0; y0 = [1.0, 0.0]; umax = math.log(tau_max); sapo = 1.0
    while u0 < umax:
        def hit(u, y): return y[0] - reflect * sapo
        hit.terminal = True; hit.direction = -1
        def apo(u, y): return y[1]
        apo.direction = -1
        sol = solve_ivp(f, (u0, umax), y0, rtol=rtol, atol=1e-14, dense_output=True, method="DOP853", events=(hit, apo))
        assert sol.status >= 0, sol.message
        segs.append(sol)
        if len(sol.t_events[1]): sapo = float(sol.y_events[1][-1][0])
        if sol.status == 1:
            u0 = float(sol.t_events[0][0]); yy = sol.y_events[0][0]; y0 = [yy[0], -yy[1]]
        else: break
    return segs
def sample(segs, n):
    umax = segs[-1].t[-1]; uu = np.linspace(0, umax, n); s = np.empty(n)
    for sg in segs:
        m = (uu >= sg.t[0]) & (uu <= sg.t[-1]); s[m] = sg.sol(uu[m])[0]
    return uu, s
def mass_profile(uu, s, lg, p=P_TA):
    tau = np.exp(uu); lam = s / tau ** p
    du = uu[1] - uu[0]; wt = (2 / 3) * tau ** (-2 / 3) * du; wt[0] *= 0.5; wt[-1] *= 0.5
    o = np.argsort(lam); cl = np.cumsum(wt[o]); ls = lam[o]
    tail = tau[-1] ** (-2 / 3); lend = lam[uu > uu[-1] - 1.0].max(); la = 3 * lend
    Mn = np.interp(lg, ls, cl) + tail
    Ma = float(np.interp(np.log(la), np.log(lg), np.log(Mn)))
    Mn = np.where(lg < la, np.exp(Ma) * (lg / la) ** 0.75, Mn)
    return Mn / Mn[-1], la
def solve_ss(tau_max, n, tol=2e-3, maxit=40, M0=None):
    M = np.minimum(LG ** 0.75, 1.0) if M0 is None else np.asarray(M0, float); hist = []
    for it in range(maxit):
        uu, s = sample(orbit(make_M(LG, M), tau_max), n)
        Mn, la = mass_profile(uu, s, LG)
        d = float(np.max(np.abs(np.log(Mn) - np.log(M)))); hist.append(d)
        a = 0.5 if (it < 4 and M0 is None) else 0.9
        M = np.exp(a * np.log(Mn) + (1 - a) * np.log(M))
        print(f"  ss tau_max {tau_max:g} it {it} change {d:.2e} lambda_a {la:.2e}", flush=True)
        if d < tol: break
    tau = np.exp(uu); lam = s / tau ** P_TA
    i = argrelextrema(lam, np.greater)[0]; i = i[tau[i] > 1.0 + 1e-6]
    def slp(a, b):
        sel = (LG >= a) & (LG <= b)
        return float(np.polyfit(np.log(LG[sel]), np.log(M[sel]), 1)[0]) if sel.sum() >= 3 else float("nan")
    wins = [slp(la, 3 * la), slp(3 * la, 1e-2), slp(1e-2, 3e-2)]; slope = wins[0]
    return dict(lg=LG.tolist(), M=M.tolist(), la=la, iters=it + 1, last_change=d, hist=hist,
                caustic1=float(lam[i[0]]) if len(i) else float("nan"), slope=slope, slope_windows=wins, M1=float(M[-1]),
                M_at_caustic1=float(np.interp(lam[i[0]], LG, M)) if len(i) else float("nan"), tau_max=tau_max, n=n)

# ---------------------------------------------------------------- stages
def stage(name, fn):
    p = os.path.join(CACHE, f"{name}{TAG}.json")
    if os.path.exists(p): return json.load(open(p))
    t = time.time(); r = fn(); r["_sec"] = round(time.time() - t, 1); r = {"banner": BAN, **r}; json.dump(r, open(p, "w"), indent=1); return r
OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
def finish(res, code):
    json.dump(res, open(os.path.join(HERE, f"pa14{OTAG}.json"), "w"), indent=1)
    open(os.path.join(HERE, f"pa14{OTAG}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(code)

# ---------------------------------------------------------------- the compiler
def Mfun(SS):
    ll = np.log(np.asarray(SS["lg"])); lv = np.log(np.asarray(SS["M"]))
    def M(lam):
        x = np.log(np.clip(lam, 1e-300, 1.0))
        return np.exp(np.where(x < ll[0], lv[0] + 0.75 * (x - ll[0]), np.interp(x, ll, lv)))
    return M
def mb_of(q, U): return (np.asarray(U) * q["meta"]["L36"] + 1.33 * q["meta"]["MHI"]) * 1e9
def rta_of(Mta, Xs=X, omb=OMB): return (3 * Mta / (4 * math.pi * DTA * (1 + Xs) * omb * RHOC100)) ** (1 / 3)
def halo(names, SS, mode="TA", Xs=X, omb=OMB, kmult=1.0, perm=None, Ulist=UPS):
    """{name: g_medium (Npts, nU) in m/s^2}; M_ta from the observed baryons, no abundance matching."""
    Mf = Mfun(SS); m1 = SS["M_at_caustic1"]; out = {}
    for gi, nm in enumerate(names):
        q = GAL[nm]; src = GAL[names[perm[gi]]] if perm is not None else q
        Mta = (1 + Xs) * mb_of(src, Ulist) * kmult / (m1 if mode == "C1" else 1.0)
        rta = rta_of(Mta, Xs, omb)
        Mmed = Xs / (1 + Xs) * Mta[None, :] * Mf(q["R"][:, None] / rta[None, :])
        out[nm] = P7.gh_from_M(q, Mmed)
    return out
def subset_of(f): return P7.subset_mask(NM, f)

if __name__ == "__main__":
    P(BAN); P(f"PA14{OTAG}: class D (collisionless, w = 0) halos from self-similar secondary infall; SPARC half A, {len(NM)} galaxies.")
    P(f"X = {X}; omega_b = {OMB}; rho_b0 = {OMB * RHOC100:.6f} Msun/kpc^3; EdS turnaround overdensity {DTA:.6f}; r_ta exponent {P_TA:.6f}")
    RES = dict(banner=BAN, lane="PA14" + TAG, criteria="PA14_CRITERIA.md", note="kappa = 1/2 and 5.41 FITTED; Path A result; adopts nothing")

    # ---------------- K1 / K2: the infall solution
    if MUT: SS = stage("ss_main", lambda: solve_ss(1e3, 150000))
    else:
        S2 = stage("ss_K2", lambda: solve_ss(3e3, 300000))
        SS = stage("ss_main", lambda: solve_ss(1e4, 600000, maxit=12, M0=S2["M"]))
    w = SS["slope_windows"]
    if D1:
        m1_frozen = SS["M_at_caustic1"]; SS = dict(SS); SS["M_at_caustic1"] = float(Mfun(SS)(np.array(SS["caustic1"])))
        P(f"D1 (POST-RESULT): M(lambda_1) {m1_frozen:.7f} (linear, frozen) -> {SS['M_at_caustic1']:.7f} (compiler's log-log)")
    K1 = dict(slope=SS["slope"], caustic1=SS["caustic1"], M1=SS["M1"], last_change=SS["last_change"],
              a=bool(w[0] > w[1] > w[2] and abs(w[0] - 0.75) <= 0.04), b=bool(abs(SS["caustic1"] - 0.364) <= 0.010),
              c=bool(abs(SS["M1"] - 1) < 1e-12 and SS["last_change"] < 2e-3))
    K1["ok"] = K1["a"] and K1["b"] and K1["c"]; RES["K1"] = K1
    P(f"K1 self-similar: local slopes [l_a,3l_a] / [3l_a,1e-2] / [1e-2,3e-2] = {w[0]:.4f} / {w[1]:.4f} / {w[2]:.4f} (rising inward, innermost 0.75 +- 0.04) {K1['a']}; caustic1 {SS['caustic1']:.4f} (0.364 +- 0.010) {K1['b']}; "
      f"M(1) {SS['M1']:.12f}, last change {SS['last_change']:.2e} {K1['c']}; lambda_a {SS['la']:.2e}; iters {SS['iters']}; M(caustic1) {SS['M_at_caustic1']:.5f}")
    if MUT:
        P("MUTATE: r_ta ~ t^1. K1 must fail." + (" It FAILS: mutation caught, exit 1." if not K1["ok"] else " It PASSES: mutation NOT caught."))
        finish(RES, 1 if not K1["ok"] else 0)
    sel = (np.asarray(SS["lg"]) >= S2["la"])
    dK2 = float(np.max(np.abs(np.log10(np.asarray(SS["M"])[sel]) - np.log10(np.asarray(S2["M"])[sel]))))
    RES["K2"] = dict(max_dex=dK2, ok=bool(dK2 <= 0.01), la_K2=S2["la"]); P(f"K2 resolution (tau_max 3e3 vs 1e4): max {dK2:.5f} dex on lambda >= {S2['la']:.2e} -> {RES['K2']['ok']}")

    # ---------------- K0: PA7 and form B through this harness
    def s_K0():
        r = {}
        ref = json.load(open(os.path.join(HERE, "..", "PA7_forward_halo_compiler_sparc", "pa7_A.json")))["D"]
        ok = True
        for sh, cw in P7.COMBOS:
            k = f"D|{sh}-{cw}|none"; g = P12.gstar(NM, P7.d_rows(NM, sh, cw, "none"))
            d = abs(g["rms"] - ref[k]["Z"]["rms"]); ok &= (d < 1e-9 and g["U"] == ref[k]["Z"]["U"])
            r[k] = dict(gstar=g, pa7_rms=ref[k]["Z"]["rms"], diff=d)
        refB = json.load(open(os.path.join(HERE, "..", "PA12_self_interacting_grader_second_repair", "pa12_A.json")))["formB"]
        for f in FEET:
            g = P12.gstar_formB(NM, f); d = max(abs(g["rms"] - refB[f]["rms"]), abs(g["rms_fixed"] - refB[f]["rms_fixed"]))
            ok &= d < 1e-9; r[f"formB_{f}"] = dict(gstar=g, diff=d)
            r[f"formB_sub_{f}"] = P12.gstar_formB(NM, f, subset_of(f))
        r["ok"] = bool(ok); return r
    K0 = stage("K0", s_K0); RES["K0"] = K0
    P(f"K0 PA7 via harness: " + ", ".join(f"{k} {v['gstar']['rms']:.11f} (diff {v['diff']:.1e})" for k, v in K0.items() if k.startswith("D|")))
    for f in FEET: P(f"K0 form B {f}: free {K0['formB_' + f]['gstar']['rms']:.6f} U {K0['formB_' + f]['gstar']['U']:.2f}, fixed {K0['formB_' + f]['gstar']['rms_fixed']:.4f}, G* {K0['formB_' + f]['gstar']['word']} (diff {K0['formB_' + f]['diff']:.1e})")
    P(f"K0 -> {K0['ok']}")

    # ---------------- K3: compiler identities
    Mf = Mfun(SS); errs = []
    for nm in NM[:20]:
        q = GAL[nm]
        for U in (0.3, 0.5, 1.2):
            mb = float(mb_of(q, U)); Mta = (1 + X) * mb; rta = float(rta_of(np.array(Mta)))
            errs.append(abs(X / (1 + X) * Mta * float(Mf(np.array(1.0))) / (X * mb) - 1))
            errs.append(abs(4 * math.pi / 3 * DTA * (1 + X) * OMB * RHOC100 * rta ** 3 / Mta - 1))
            Mc = (1 + X) * mb / SS["M_at_caustic1"]
            errs.append(abs(X / (1 + X) * Mc * float(Mf(np.array(SS["caustic1"]))) / (X * mb) - 1))
    RES["K3"] = dict(max_rel=float(max(errs)), ok=bool(max(errs) < 1e-9)); P(f"K3 identities max rel err {max(errs):.2e} -> {RES['K3']['ok']}")

    # ---------------- K4: planted pass / fail through G*
    def s_K4():
        r = {}; gTA = halo(NM, SS, "TA"); gTAf = halo(NM, SS, "TA", kmult=10 ** 0.5)
        for lab, model in (("planted_pass", gTA), ("planted_fail", gTAf)):
            rng = np.random.default_rng(1414); rf, rx = [], []
            for nm in NM:
                q = dict(GAL[nm]); gt = gTA[nm][:, I50]
                V = np.sqrt((q["GB"][:, I50] + gt) * q["Rm"]) / 1e3; V = np.abs(V + rng.normal(0, 1, len(V)) * q["eV"])
                q["GO"] = (V * 1e3) ** 2 / q["Rm"]; q["OK"] = q["OK"] & (V > 0)[:, None]
                lgp = np.log10(np.maximum(q["GB"] + model[nm], 1e-300)); rf.append(P5.fit_mean(q, lgp)); rx.append(P12.fixed_row(q, lgp))
            r[lab] = P12.gstar_from_rows(rf, rx)
        r["ok"] = bool(r["planted_pass"]["word"] == "PASSES" and r["planted_fail"]["word"] == "FAILS"); return r
    K4 = stage("K4", s_K4); RES["K4"] = K4
    P(f"K4 planted pass: free {K4['planted_pass']['rms']:.4f} U {K4['planted_pass']['U']:.2f} fixed {K4['planted_pass']['rms_fixed']:.4f} {K4['planted_pass']['word']}; "
      f"planted fail (x10^0.5): free {K4['planted_fail']['rms']:.4f} U {K4['planted_fail']['U']:.2f} fixed {K4['planted_fail']['rms_fixed']:.4f} {K4['planted_fail']['word']} -> {K4['ok']}")

    # ---------------- rows
    def parts(g):
        why = []
        if g["rms"] > LINE: why.append("free rms")
        if not (0.5 <= g["U"] <= 0.8): why.append("U window")
        if g["rms_fixed"] > LINE: why.append("fixed rms")
        return why
    def s_rows():
        r = {}
        for mode in ("TA", "C1"):
            g = halo(NM, SS, mode); r[mode] = dict(all=P12.gstar(NM, g), sub={f: P12.gstar(NM, g, subset_of(f)) for f in FEET})
            r[mode]["parts_failing"] = parts(r[mode]["all"])
        return r
    ROWS = stage("rows_D1" if D1 else "rows", s_rows); RES["rows"] = ROWS

    # ---------------- twins on real half A (TA)
    def s_twins():
        r = {}; base = ROWS["TA"]["all"]; perm = np.random.default_rng(11).permutation(len(NM))
        for k, kw in (("X_x2", dict(Xs=2 * X)), ("omega_b_x4", dict(omb=4 * OMB)), ("shuffle", dict(perm=perm))):
            t = P12.gstar(NM, halo(NM, SS, "TA", **kw)); rel = abs(t["rms"] / base["rms"] - 1)
            r[k] = dict(gstar=t, rel_move=rel, bites=bool(rel >= 0.05 or t["word"] != base["word"]))
        r["n_bite"] = sum(int(v["bites"]) for v in r.values()); r["ok"] = bool(r["n_bite"] >= 2); return r
    TW = stage("twins", s_twins); RES["twins"] = TW
    for k in ("X_x2", "omega_b_x4", "shuffle"):
        P(f"twin {k}: free {TW[k]['gstar']['rms']:.4f} (move {100 * TW[k]['rel_move']:.1f} %) U {TW[k]['gstar']['U']:.2f} fixed {TW[k]['gstar']['rms_fixed']:.4f} bites {TW[k]['bites']}")
    P(f"twins biting {TW['n_bite']} of 3 -> {TW['ok']}")

    trusted = all(RES[k]["ok"] for k in ("K0", "K1", "K2", "K3", "K4", "twins")); RES["trusted"] = trusted
    P(f"controls all pass: {trusted}")
    P("")
    P("row | free rms | U | fixed-Upsilon rms | G* | parts failing | T2.SPARC alone || canonical: form B free / fixed / G* | alt: form B free / fixed / G*")
    words = {}
    for mode in ("TA", "C1"):
        g = ROWS[mode]["all"]; w = g["word"] if trusted else "NOT EVALUABLE"
        words[mode] = {f: w for f in FEET}
        fb = {f: K0["formB_" + f]["gstar"] for f in FEET}
        P(f"{mode} | {g['rms']:.4f} | {g['U']:.2f} | {g['rms_fixed']:.4f} | {w} | {', '.join(ROWS[mode]['parts_failing']) or '-'} | {g['word_free_only']} || "
          f"{fb['canonical']['rms']:.4f} / {fb['canonical']['rms_fixed']:.4f} / {fb['canonical']['word']} | {fb['alt']['rms']:.4f} / {fb['alt']['rms_fixed']:.4f} / {fb['alt']['word']}")
        for f in FEET: P(f"   {mode} word, {f} footing: {w}; subset g_b < 0.1 a0 ({f}): free {ROWS[mode]['sub'][f]['rms']:.4f} fixed {ROWS[mode]['sub'][f]['rms_fixed']:.4f} (form B {K0['formB_sub_' + f]['rms']:.4f} / {K0['formB_sub_' + f]['rms_fixed']:.4f})")
    if not trusted: lane = "NOT EVALUABLE"
    elif any(ROWS[m]["all"]["word"] == "PASSES" for m in ("TA", "C1")): lane = "A MEDIUM-FORMED ROW PASSES G* ON HALF A"
    else: lane = "NO REGISTERED MEDIUM-FORMED ROW PASSES G* ON HALF A"
    RES["words"] = words; RES["lane_word"] = {f: lane for f in FEET}
    lab = " via D1 (POST-RESULT)" if D1 else ""
    P(f"LANE WORD canonical{lab}: {lane}"); P(f"LANE WORD alt{lab}: {lane}")

    # ---------------- information (no word)
    def s_info():
        r = {}
        r["TA_X_native"] = dict(X=X_NAT, gstar=P12.gstar(NM, halo(NM, SS, "TA", Xs=X_NAT)))
        scan = []
        for lk in np.arange(0.0, 2.0001, 0.02):
            g = P12.gstar(NM, halo(NM, SS, "TA", kmult=10 ** lk)); scan.append(dict(log10_k=round(float(lk), 2), **g))
        best = min(scan, key=lambda d: d["rms"]); r["POST_HOC_multiplier_scan"] = scan; r["POST_HOC_best"] = best
        r["PA7_D_M-Du_none"] = K0["D|M-Du|none"]["gstar"]
        # medium vs observed at the outermost point, Upsilon 0.5 (diagnostic)
        g = halo(NM, SS, "TA"); rat = []
        for nm in NM:
            q = GAL[nm]; need = q["GO"][-1] - q["GB"][-1, I50]
            if need > 0: rat.append(math.log10(g[nm][-1, I50] / need))
        r["log10_medium_over_needed_outer_median"] = float(np.median(rat)); r["n_ratio"] = len(rat)
        rta = [float(rta_of(np.array((1 + X) * mb_of(GAL[nm], 0.5)))) for nm in NM]
        r["r_ta_kpc_U05"] = dict(min=min(rta), median=float(np.median(rta)), max=max(rta))
        lam = [float(GAL[nm]["R"][0] / t) for nm, t in zip(NM, rta)]; r["lambda_innermost_min"] = min(lam)
        r["n_points_below_lambda_a"] = int(sum(int(np.sum(GAL[nm]["R"] / t < SS["la"])) for nm, t in zip(NM, rta)))
        r["n_points"] = int(sum(len(GAL[nm]["R"]) for nm in NM))
        return r
    INF = stage("info", s_info); RES["info"] = INF
    P("")
    P(f"info TA at X native {INF['TA_X_native']['X']:.4f}: free {INF['TA_X_native']['gstar']['rms']:.4f} U {INF['TA_X_native']['gstar']['U']:.2f} fixed {INF['TA_X_native']['gstar']['rms_fixed']:.4f}")
    b = INF["POST_HOC_best"]
    P(f"info POST HOC best multiplier k = 10^{b['log10_k']:.2f} on M_ta: free {b['rms']:.4f} U {b['U']:.2f} fixed {b['rms_fixed']:.4f} G* {b['word']}")
    passing = [d["log10_k"] for d in INF["POST_HOC_multiplier_scan"] if d["word"] == "PASSES"]
    free_ok = [d["log10_k"] for d in INF["POST_HOC_multiplier_scan"] if d["word_free_only"] == "PASSES"]
    P(f"info POST HOC k range where G* passes: {passing[:1] + passing[-1:] if passing else 'none'}; where T2.SPARC alone passes: {free_ok[:1] + free_ok[-1:] if free_ok else 'none'}")
    P(f"info PA7 D M-Du none (LCDM inputs) same galaxies: free {INF['PA7_D_M-Du_none']['rms']:.4f} U {INF['PA7_D_M-Du_none']['U']:.2f} fixed {INF['PA7_D_M-Du_none']['rms_fixed']:.4f}")
    P(f"info medium / needed at the outermost point (U 0.5), median log10 {INF['log10_medium_over_needed_outer_median']:+.3f} over {INF['n_ratio']} galaxies")
    P(f"info r_ta at U 0.5: {INF['r_ta_kpc_U05']}; smallest lambda at a data point {INF['lambda_innermost_min']:.2e}; data points below lambda_a: {INF['n_points_below_lambda_a']} of {INF['n_points']}")
    finish(RES, 0)
