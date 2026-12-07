# PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
"""PA15 (FROZEN_CRITERIA.md): PA13's exothermic two-state dark medium re-graded on SPARC half A with a frozen grid ladder
(K5, tolerance 0.002) and PA12's joint gate G* (imported read-only). Physics loaded read-only from pa13.py (prefix up to
its grid line). Ellipticals and X-COP as information beside QX18 / QX20.
    nice -n 15 python3 -I -B pa15.py [ALL|MUTATE]   -> pa15.out / pa15.json  (MUTATE -> pa15_MUTATE.out / .json, exit 1 if K7 misses)
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing."""
import os, sys, json, math, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ARG = sys.argv[1] if len(sys.argv) > 1 else "ALL"; MUT = ARG == "MUTATE"; TAG = "_MUTATE" if MUT else ""
sys.argv = [sys.argv[0]]
sys.path.insert(0, os.path.join(HERE, "..", "PA12_self_interacting_grader_second_repair"))
import pa12 as P12                                   # read-only grader (imports pa10, pa8, pa7, pa5 read-only; changes directory)
os.chdir(HERE)
P13F = os.path.join(HERE, "..", "PA13_exothermic_two_state_medium", "pa13.py")
_src = open(P13F).read(); _cut = _src.index("RG = np.geomspace(1e-3, RMAX, 3200)")
P13 = {"__file__": P13F, "__name__": "pa13_prefix"}; _sv = sys.argv; sys.argv = [P13F]
try: exec(compile(_src[:_cut], P13F, "exec"), P13)   # read-only: PA13's physics, nothing copied
finally: sys.argv = _sv; os.chdir(HERE)
P7, P5, QX5 = P13["P7"], P13["P5"], P13["QX5"]
assert P7 is P12.P7, "PA7 module differs between PA12 and PA13"
NM = list(P13["NM"]); assert NM == list(P12.NM), "half-A list differs"
GAL, UPS, I50, GK, ACC, FEET, COMBOS = P7.GAL, P13["UPS"], P13["I50"], P13["GK"], P13["ACC"], P13["FEET"], P13["COMBOS"]
B0, RMAX, LINE = P13["B0"], P13["RMAX"], P12.LINE
halo_g, mb_grid, lm_lc, deplete, f_esc, cot, cin, sig_m = (P13[k] for k in ("halo_g", "mb_grid", "lm_lc", "deplete", "f_esc", "cumtrapz_out", "cumtrapz_in", "sig_m"))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
PA7J = json.load(open(os.path.join(REPO, "particle_path_a", "PA7_forward_halo_compiler_sparc", "pa7_A.json")))
PA12J = json.load(open(os.path.join(REPO, "particle_path_a", "PA12_self_interacting_grader_second_repair", "pa12_A.json")))
PA13J = json.load(open(os.path.join(REPO, "particle_path_a", "PA13_exothermic_two_state_medium", "pa13.json")))
OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
def grid(n): return np.geomspace(1e-3, RMAX, n)
def rows(p, sh, cw, n, dl=None, mshift=0.0, info=False):
    rg = grid(n); out = {}; inf = []
    for gi, nm in enumerate(NM):
        q = GAL[nm]; dM, dc = (dl[0][gi], dl[1][gi]) if dl is not None else (0.0, 0.0)
        lM, lc = lm_lc(q, sh, cw, dM, dc, mshift); r = halo_g(q, lM, lc, p, rg, mb_grid(q, rg), info)
        if info: out[nm], d = r; d["name"] = nm; inf.append(d)
        else: out[nm] = r
    return (out, inf) if info else out
def k5_of(ga, gb): return max(float(np.max(np.abs(np.log10(np.maximum(ga[nm], 1e-300)) - np.log10(np.maximum(gb[nm], 1e-300))))) for nm in NM)
def gs(gd, mask=None): return P12.gstar(NM, gd, mask)
def mc_gstar(g):
    r = np.array([x["rms"] for x in g]); u = np.array([x["U"] for x in g]); x_ = np.array([x["rms_fixed"] for x in g])
    rm, um, xm = float(np.median(r)), float(np.median(u)), float(np.median(x_))
    return dict(rms_med=rm, U_med=um, fixed_med=xm, p16=float(np.percentile(r, 16)), p84=float(np.percentile(r, 84)),
                fixed_p16=float(np.percentile(x_, 16)), fixed_p84=float(np.percentile(x_, 84)), frac_pass=float(np.mean([x["gate"] for x in g])),
                word="PASSES" if (rm <= LINE and 0.5 <= um <= 0.8 and xm <= LINE) else "FAILS",
                word_free_only="PASSES" if (rm <= LINE and 0.5 <= um <= 0.8) else "FAILS")

if __name__ == "__main__":
    t0 = time.time(); RES = {"mode": ARG}
    P(P5.BANNER); P(f"PA15{TAG} half A: {len(NM)} galaxies (PA12 list == PA13 list). Benchmark B0 {B0} (unverified inputs). Halo rows use no a0.")

    # ---------------- K0: PA12's grader reproduces its own form-B rows and PA7's D
    K0 = {"ok": True}
    for f in FEET:
        g = P12.gstar_formB(NM, f); ref = PA12J["formB"][f]
        d = max(abs(g["rms"] - ref["rms"]), abs(g["rms_fixed"] - ref["rms_fixed"])); K0["formB_" + f] = dict(gstar=g, diff=d)
        K0["ok"] &= bool(d < 1e-9 and g["U"] == ref["U"])
    for sh, cw in COMBOS:
        k = f"D|{sh}-{cw}|none"; g = gs(P7.d_rows(NM, sh, cw, "none")); d = abs(g["rms"] - PA7J["D"][k]["Z"]["rms"])
        K0[k] = dict(rms=g["rms"], diff=d); K0["ok"] &= bool(d < 1e-6)
    for f in FEET:
        g = K0["formB_" + f]["gstar"]; P(f"K0 form B {f}: free {g['rms']:.6f} U {g['U']:.2f}, fixed {g['rms_fixed']:.6f}, G* {g['word']} (T2 alone {g['word_free_only']}); diff {K0['formB_' + f]['diff']:.1e}")
    P("K0 PA7 D via P12.gstar: " + ", ".join(f"{k[2:-5]} diff {v['diff']:.1e}" for k, v in K0.items() if k.startswith("D|")) + f" -> {K0['ok']}")

    # ---------------- K5 ladder (section 2)
    LAD = {}; NSTAR = None
    for n in ((6400,) if MUT else (6400, 12800, 25600)):
        ga = rows(B0, "M", "DM", n); gb = rows(B0, "M", "DM", 2 * n); k5 = k5_of(ga, gb)
        LAD[n] = dict(k5=k5, ok=bool(k5 <= 0.002), rms_free_n=gs(ga)["rms"], rms_free_2n=gs(gb)["rms"], rms_fixed_n=gs(ga)["rms_fixed"], rms_fixed_2n=gs(gb)["rms_fixed"])
        P(f"K5 rung {n} vs {2 * n}: max {k5:.6f} dex -> {LAD[n]['ok']}; pooled free {LAD[n]['rms_free_n']:.6f} / {LAD[n]['rms_free_2n']:.6f}, fixed {LAD[n]['rms_fixed_n']:.6f} / {LAD[n]['rms_fixed_2n']:.6f}")
        if LAD[n]["ok"]: NSTAR = n; G_STAR_MDM = ga; break
    K5 = dict(ladder=LAD, n_star=NSTAR, ok=NSTAR is not None)
    n_use = NSTAR if NSTAR else 25600
    if NSTAR is None: G_STAR_MDM = rows(B0, "M", "DM", n_use)
    P(f"K5 -> {K5['ok']} (n* = {NSTAR})")
    if NSTAR and not MUT:
        K5["other_combos"] = {}
        for sh, cw in COMBOS[1:] if COMBOS[0] == ("M", "DM") else [c for c in COMBOS if c != ("M", "DM")]:
            K5["other_combos"][f"{sh}-{cw}"] = k5_of(rows(B0, sh, cw, NSTAR), rows(B0, sh, cw, 2 * NSTAR))
        P("K5 information, other combos at n*: " + ", ".join(f"{k} {v:.6f}" for k, v in K5["other_combos"].items()))

    # ---------------- K2-K4 (PA13's tests, re-run)
    rng = np.random.default_rng(13); RG = grid(n_use)
    FE, KK = np.meshgrid([0.0, 0.3, 0.7, 1.0], np.geomspace(1e-3, 1e3, 13)); FE, KK = FE.ravel(), KK.ravel()
    nn = 20000; dt = 1.0 / nn; fr_ = lambda y: np.stack([-KK * y[0] ** 2, (1 - FE) * KK * y[0] ** 2])
    y = np.stack([np.ones_like(KK), np.zeros_like(KK)])
    for _ in range(nn):
        a = fr_(y); b = fr_(y + 0.5 * dt * a); c_ = fr_(y + 0.5 * dt * b); d = fr_(y + dt * c_); y = y + dt / 6 * (a + 2 * b + 2 * c_ + d)
    e2 = float(np.max(np.abs((y[0] + y[1]) / (1 - FE * KK / (1 + KK)) - 1))); K2 = dict(max_rel_err=e2, ok=bool(e2 < 1e-6))
    d3 = []
    for V, u, ve in [(V, u, ve) for V in (0.0, 30.0, 150.0) for u, ve in ((450.0, 300.0), (450.0, 600.0), (200.0, 260.0), (100.0, 400.0))]:
        nv = rng.normal(size=(1000000, 3)); nv /= np.linalg.norm(nv, axis=1)[:, None]
        sp = np.linalg.norm(np.array([V, 0, 0])[None, :] + u * nv, axis=1); d3.append(abs(float(np.mean(sp > ve)) - float(f_esc(np.array(V), u, ve))))
    K3 = dict(max_abs_err=float(max(d3)), ok=bool(max(d3) < 2e-3))
    Mh, ah = 1e10, 2.0; mbh = (Mh * RG ** 2 / (RG + ah) ** 2)[None, :]
    phi = -GK * Mh / RMAX - cot(GK * mbh / RG[None, :], np.log(RG)); phx = -GK * Mh / (RG + ah)
    dphi = (phi - phi[:, -1:])[0]; dphx = phx - phx[-1]; e4a = float(np.max(np.abs(dphi[:-50] / dphx[:-50] - 1)))
    V0 = 150.0; rS = V0 ** 2 / (4 * math.pi * GK * RG ** 2); MS_ = V0 ** 2 * RG / GK
    s2 = cot(rS * GK * MS_ / RG, np.log(RG)) / rS; sel = (RG > 0.1) & (RG < 30); s2x = V0 ** 2 / 2 * (1 - (RG / RMAX) ** 2)
    e4b = float(np.max(np.abs(s2[sel] / s2x[sel] - 1))); K4 = dict(hernquist=e4a, sis=e4b, ok=bool(e4a < 1e-3 and e4b < 1e-3))
    P(f"K2 {e2:.2e} -> {K2['ok']}; K3 {K3['max_abs_err']:.2e} -> {K3['ok']}; K4 Hernquist {e4a:.2e}, SIS {e4b:.2e} -> {K4['ok']}")

    # ---------------- K1: sigma x 0 = PA7 D (through P12.gstar)
    S0 = dict(B0, s0=0.0); K1 = {}
    for sh, cw in COMBOS:
        r = gs(rows(S0, sh, cw, n_use))["rms"]; ref = PA7J["D"][f"D|{sh}-{cw}|none"]["Z"]["rms"]; K1[f"{sh}-{cw}"] = dict(rms=r, diff=abs(r - ref))
    K1ok = all(v["diff"] < 1e-6 for v in K1.values())
    P("K1 sigma x 0 vs PA7 D: " + ", ".join(f"{k} diff {v['diff']:.1e}" for k, v in K1.items()) + f" -> {K1ok}")

    # ---------------- K6 / K7 (G*; MUTATE: T2 alone)
    def mock_grade(gen):
        rngm = np.random.default_rng(9400); rws, rwx = [], []
        for nm in NM:
            q = GAL[nm]; m = dict(q)
            V = np.sqrt(np.maximum(q["GB"][:, I50] + gen[nm][:, I50], 0) * q["Rm"]) / 1e3
            V = np.abs(V + rngm.normal(0, 1, len(V)) * q["eV"]); m["GO"] = np.maximum((V * 1e3) ** 2 / q["Rm"], 1e-300)
            m["OK"] = q["OK"] & (V > 0)[:, None]
            lgp = np.log10(np.maximum(q["GB"] + G_STAR_MDM[nm], 1e-300)); rws.append(P5.fit_mean(m, lgp)); rwx.append(P12.fixed_row(m, lgp))
        g = P12.gstar_from_rows(rws, rwx)
        if MUT: g = dict(g, gate=g["gate_free"], word=g["word_free_only"])          # MUTATE: fixed part of G* removed
        return g
    k6 = mock_grade(G_STAR_MDM); k7 = mock_grade(rows(B0, "M", "DM", n_use, mshift=0.5))
    K6 = dict(rms=k6["rms"], U=k6["U"], rms_fixed=k6["rms_fixed"], word=k6["word"], ok=bool(k6["gate"]))
    K7 = dict(rms=k7["rms"], U=k7["U"], rms_fixed=k7["rms_fixed"], word=k7["word"], ok=bool(not k7["gate"]))
    gl = "T2 alone (MUTATE)" if MUT else "G*"
    P(f"K6 planted pass ({gl}): free {k6['rms']:.4f} U {k6['U']:.2f} fixed {k6['rms_fixed']:.4f} -> {k6['word']} -> {K6['ok']}")
    P(f"K7 planted fail +0.5 dex ({gl}): free {k7['rms']:.4f} U {k7['U']:.2f} fixed {k7['rms_fixed']:.4f} -> {k7['word']} -> {K7['ok']}")
    fail_trusted = K0["ok"] and K1ok and K2["ok"] and K3["ok"] and K4["ok"] and K5["ok"] and K6["ok"]; pass_trusted = fail_trusted and K7["ok"]
    RES["trust"] = dict(K0=K0, K1=K1, K1ok=K1ok, K2=K2, K3=K3, K4=K4, K5=K5, K6=K6, K7=K7, fail_trusted=fail_trusted, pass_trusted=pass_trusted)
    P(f"trust: a FAIL word {'can' if fail_trusted else 'CANNOT'} be read; a PASS word {'can' if pass_trusted else 'CANNOT'} be read")
    if MUT:
        RES["sec"] = round(time.time() - t0, 1); P(f"MUTATE: K7 {'caught (MUTATE DOES NOT BITE)' if K7['ok'] else 'MISSED, as required: the fixed part of G* is what catches it'}; run time {RES['sec']} s")
        json.dump({"banner": P5.BANNER, **RES}, open(os.path.join(HERE, "pa15_MUTATE.json"), "w"), indent=1, default=float)
        open(os.path.join(HERE, "pa15_MUTATE.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(0 if K7["ok"] else 1)

    # ---------------- form B beside, per footing
    MASK = {f: P7.subset_mask(NM, f) for f in FEET}
    FB = {f: dict(all=K0["formB_" + f]["gstar"], sub=P12.gstar_formB(NM, f, MASK[f])) for f in FEET}; RES["formB"] = FB

    # ---------------- rows
    DLS = P7.draws(NM, 20, 7000); ROWS = {}
    P(f"rows at n* = {n_use} | Z free / U / fixed | G* Z (T2 alone) | MC median free [16, 84] / U / fixed [16, 84] | frac pass | G* MC (T2 alone)")
    for sh, cw in COMBOS:
        gz = G_STAR_MDM if (sh, cw) == ("M", "DM") else rows(B0, sh, cw, n_use); z = gs(gz); zs = {f: gs(gz, MASK[f]) for f in FEET}
        mc = mc_gstar([gs(rows(B0, sh, cw, n_use, dl=dl)) for dl in DLS])
        wz = z["word"] if (fail_trusted and (not z["gate"] or pass_trusted)) else "NOT EVALUABLE"
        wm = mc["word"] if (fail_trusted and (mc["word"] == "FAILS" or pass_trusted)) else "NOT EVALUABLE"
        ROWS[f"{sh}-{cw}"] = dict(Z=z, Zsub=zs, MC=mc, word_Z=wz, word_MC=wm)
        P(f"B0 {sh}-{cw} | {z['rms']:.4f} / {z['U']:.2f} / {z['rms_fixed']:.4f} | {wz} ({z['word_free_only']}) | {mc['rms_med']:.4f} [{mc['p16']:.4f}, {mc['p84']:.4f}] / {mc['U_med']:.2f} / {mc['fixed_med']:.4f} [{mc['fixed_p16']:.4f}, {mc['fixed_p84']:.4f}] | {mc['frac_pass']:.2f} | {wm} ({mc['word_free_only']})")
    RES["rows"] = ROWS
    anyp = any(r["word_Z"] == "PASSES" or r["word_MC"] == "PASSES" for r in ROWS.values())
    alln = all(r["word_Z"] == "NOT EVALUABLE" and r["word_MC"] == "NOT EVALUABLE" for r in ROWS.values())
    LW = "NOT EVALUABLE (grader not trusted)" if alln else ("A ROW PASSES ON HALF A" if anyp else "NO REGISTERED ROW PASSES ON HALF A")
    RES["lane_word_SPARC"] = {f: LW for f in FEET}
    for f in FEET:
        P(f"SPARC half A class word, {f} footing: {LW}. Form B under G*: free {FB[f]['all']['rms']:.4f} U {FB[f]['all']['U']:.2f} fixed {FB[f]['all']['rms_fixed']:.4f} -> {FB[f]['all']['word']} (T2 alone {FB[f]['all']['word_free_only']})")
        P(f"   subset g_B < 0.1 a0 ({f}): rows Z free/fixed " + ", ".join(f"{k} {v['Zsub'][f]['rms']:.4f}/{v['Zsub'][f]['rms_fixed']:.4f}" for k, v in ROWS.items()) + f"; form B {FB[f]['sub']['rms']:.4f}/{FB[f]['sub']['rms_fixed']:.4f}")
        P(f"   fixed-Upsilon rms of rows / form B ({f}): " + ", ".join(f"{k} {v['Z']['rms_fixed'] / FB[f]['all']['rms_fixed']:.2f}x" for k, v in ROWS.items()))

    # ---------------- twins
    TW = {}; base = ROWS["M-DM"]["Z"]
    for k, p in (("W_w_inf", dict(B0, w=None)), ("V_vkick_50", dict(B0, vk=50.0)), ("S_sigma_x0", S0)):
        t = gs(rows(p, "M", "DM", n_use)); rf = t["rms"] / base["rms"] - 1; rx = t["rms_fixed"] / base["rms_fixed"] - 1
        TW[k] = dict(rms=t["rms"], U=t["U"], rms_fixed=t["rms_fixed"], word=t["word"], rel_free=rf, rel_fixed=rx,
                     bites=bool(abs(rf) >= 0.05 or abs(rx) >= 0.05 or t["word"] != base["word"]))
        P(f"twin {k}: free {t['rms']:.4f} ({rf:+.1%}) U {t['U']:.2f} fixed {t['rms_fixed']:.4f} ({rx:+.1%}) G* {t['word']} -> {'bites' if TW[k]['bites'] else 'DOES NOT BITE'}")
    RES["twins"] = TW

    # ---------------- outside claims (information)
    _, inf = rows(B0, "M", "DM", n_use, info=True)
    e1 = np.array([d["evac_1kpc"] for d in inf]); RES["claims"] = dict(evac_1kpc_median=float(np.median(e1)), evac_1kpc_min=float(e1.min()), evac_1kpc_max=float(e1.max()),
                                                                      n_fesc1_at_1kpc=int(sum(d["fesc_1kpc"] >= 0.999 for d in inf)))
    P(f"claim check (M-DM, Z, U 0.50): evacuation of M(<1 kpc) median {np.median(e1):.3f} [{e1.min():.3f}, {e1.max():.3f}] (claim 0.94-0.98); f_esc = 1 at 1 kpc in {RES['claims']['n_fesc1_at_1kpc']} of {len(NM)}")

    # ---------------- ellipticals: forward information (section 7)
    LAW_EL = dict(canonical=0.210, alt=0.189); LAW_XC = dict(canonical=0.467, alt=0.435)
    EL = QX5["ellipticals"](); rg = grid(n_use); ELR = {}
    for sh, cw in COMBOS:
        lo, hi = float(P7.SHMR_TAB[(sh, cw)][0]), float(P7.SHMR_TAB[(sh, cw)][-1]); res_m, res_d, clamp = [], [], []
        for e in EL:
            a = e["Re"] / 1.8153; Mkr = e["Mbar"](1e15); R = np.array([2.0, 4.0, 8.0]) * e["Re"]; q = {"R": R}
            lms = math.log10(Mkr); clamp.append(bool(lms < lo or lms > hi))
            lM = P7.lm200_of_ms(np.full(len(UPS), lms), sh, cw); lc = np.log10(P7.c_rel(lM, cw))
            mb = np.tile((Mkr * rg ** 2 / (rg + a) ** 2)[None, :], (len(UPS), 1))
            gm = halo_g(q, lM, lc, B0, rg, mb)[:, 0]; gd = halo_g(q, lM, lc, S0, rg, mb)[:, 0]
            gb = np.array([GK * e["Mbar"](r) / r ** 2 * ACC for r in R]); go = np.array([GK * e["Mtot"](r) / r ** 2 * ACC for r in R])
            res_m += list(np.log10(go) - np.log10(gb + gm)); res_d += list(np.log10(go) - np.log10(gb + gd))
        ELR[f"{sh}-{cw}"] = dict(medium_mean=float(np.mean(res_m)), D_mean=float(np.mean(res_d)), medium_minus_D=float(np.mean(res_m) - np.mean(res_d)),
                                 n_clamped=int(sum(clamp)), n_points=len(res_m))
        P(f"ellipticals {sh}-{cw} (info, 21 points): mean log g_obs - log g_pred: medium {np.mean(res_m):+.3f}, D {np.mean(res_d):+.3f}; law +{LAW_EL['canonical']:.3f} canonical / +{LAW_EL['alt']:.3f} alt; M* outside SHMR table: {sum(clamp)} of 7")
    RES["ellipticals"] = ELR

    # ---------------- X-COP: medium vs collisionless from PA13's depletion (section 7)
    xc = QX5["xcop"](); XCR = {}; allv = []
    for nmx, pts13 in PA13J["hot"]["XC"].items():
        pts = sorted([p for p in xc if p["name"] == nmx], key=lambda p: p["r_kpc"]); assert len(pts) == len(pts13)
        dl = [math.log10(1 - d["depletion"] * (1 - p["M_b"] / p["M_obs"])) for d, p in zip(pts13, pts)]; XCR[nmx] = dl; allv += dl
    RES["xcop"] = dict(per_cluster=XCR, mean=float(np.mean(allv)), min=float(np.min(allv)), n=len(allv))
    P(f"X-COP (info, {len(allv)} radii, PA13 depletion): medium minus collisionless, Delta log g mean {np.mean(allv):+.5f}, most negative {np.min(allv):+.5f}; law short by +{LAW_XC['canonical']:.3f} canonical / +{LAW_XC['alt']:.3f} alt")
    P("Ellipticals and X-COP are information only (no gate in PA13's criteria); discs, early-types and clusters are not combined into one word.")
    RES["sec"] = round(time.time() - t0, 1); P(f"run time {RES['sec']} s")
    P("kappa = 1/2 and 5.41 FITTED. Footings never pooled. Form B, rule 6 and P9 stay ADOPTED. Adopts nothing.")
    json.dump({"banner": P5.BANNER, **RES}, open(os.path.join(HERE, "pa15.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "pa15.out"), "w").write("\n".join(OUT) + "\n")
