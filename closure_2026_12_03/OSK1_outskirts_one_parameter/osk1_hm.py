#!/usr/bin/env python3
"""OSK1 step 3a (FROZEN_CRITERIA.md, 518643e0df, section 4): halo-model matter-power ratios at z = 0 for WLJ2's case Ec3
(the law exact inside the third caustic: rule 6's layout) and for Ec3 x m (H_m beyond R_3), transfers TA and TB.
WLJ2's wlj2_hm.py definitions are exec'd read-only up to its run section; lay_exact is copied (cited) with the branch beyond
R_set multiplied by m: bar + CB[i] + m t (CR - CR[i]). TA: halos above v* keep the reference. TB: every halo that keeps the
reference gets C(R_3) + m [C - C(R_3)] beyond R_3 = 0.0728 r_ta. m per footing from osk1_fit.json (TA m-hat for TA, TB m-hat for TB).
  OMP_NUM_THREADS=1 nice -n 17 python3 -I -B osk1_hm.py   -> osk1_hm.json / .out
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing."""
import io, contextlib, json, math, os, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
WD = os.path.join(REPO, "closure_2026_11_14", "WLJ2_power_and_lensing_amplitude_exact_junction"); WSRC = os.path.join(WD, "wlj2_hm.py")
src = open(WSRC).read(); cut = src.index('RES = dict(lane="WLJ2", part="halo-model ratios"')
G = {"__file__": WSRC, "__name__": "wlj2_hm_lib"}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src[:cut], WSRC, "exec"), G)
OUT = []
def P(s=""): OUT.append(s); print(s, flush=True)
T0 = time.time()
F, L, XL, C = G["F"], G["L"], G["XL"], G["C"]; layout, Bar, CUR = G["layout"], G["Bar"], G["CUR"]; OPTR = G["OPTR"]; FOOTS = G["FOOTS"]
RHO3 = 0.0728
def lay_exact_m(foot, z, col, mult, bfac, opt, m, tr):
    """WLJ2's lay_exact (copied) with H_m: beyond R_set the added cold mass x m; TB: reference halos x m beyond rho3 r_ta."""
    optR = OPTR(opt)
    vb = math.inf if math.isinf(bfac) else bfac * C.vstar_kms(foot, z)
    def ref_m(hb, why):
        if tr != "B":                                    # TA: the reference unchanged (TB runs its own code even at m = 1, so KA4-TB tests it)
            CUR[0] = 0.0; rR, MR, inf = layout(hb, foot, mode="Rb", **optR); return rR, MR, dict(inf, **why)
        R3 = RHO3 * hb["rta"]; CUR[0] = R3
        rR, MR, inf = layout(hb, foot, mode="Rb", **optR); CUR[0] = 0.0
        bar = Bar(hb, foot, rR, **optR); CR = MR - bar; i = int(np.argmin(np.abs(rR - R3)))
        return rR, np.where(rR <= rR[i], MR, bar + CR[i] + m * (CR - CR[i])), dict(inf, R3_ref=float(rR[i]), R3_node_rel=float(abs(rR[i] / R3 - 1)), **why)
    def fn(hb):
        CUR[0] = 0.0
        if F["v_vir"](hb) > vb:
            return ref_m(hb, dict(split_ref=True))
        R = XL.rsurf_com(hb, foot, z, col, mult)
        if R <= 0:
            return ref_m(hb, dict(R_set=0.0, kind="zero"))
        CUR[0] = R
        rB, MB, inf = layout(hb, foot, mode="B", **opt); rR, MR, _ = layout(hb, foot, mode="Rb", **optR); CUR[0] = 0.0
        if inf["regime"] == "L":                         # as the source: the reference built with CUR[0] = R; TB reapplies it with a node at R_3
            return (rR, MR, dict(inf, kind="L")) if tr != "B" else ref_m(hb, dict(kind="L"))
        assert np.array_equal(rB, rR)
        bar = Bar(hb, foot, rB, **optR); CB, CR = MB - bar, MR - bar
        i = int(np.argmin(np.abs(rB - R))); assert abs(rB[i] / R - 1) < 1e-12
        den = CR[-1] - CR[i]
        if den <= 0: return rB, MB, dict(inf, t=1.0, s=1.0, R_set=R, i_set=i, kind="E")
        t = (CR[-1] - CB[i]) / den
        return rB, np.where(rB <= rB[i], MB, bar + CB[i] + m * t * (CR - CR[i])), dict(inf, t=float(t), s=float(CR[i] / CB[i]), R_set=R, i_set=i, kind="E")
    return fn
def ratios(foot, z, m, tr):
    b = G["base"](foot, {})
    US, inf = L["U_set"](lay_exact_m(foot, z, G["CK3"], 1.0, 1.0, {}, m, tr)); PS, _, IS = L["spectra_ta"](US)
    Rtot = 1 + (PS - b["PLta"]) / b["Pstd"]; Rbar = 1 + (b["PR"] - b["PLta"]) / b["Pstd"]
    n3 = [i.get("R3_node_rel") for i in inf if isinstance(i, dict) and i.get("R3_node_rel") is not None]
    return dict(R_tot=Rtot, R_bar=Rbar, R_cold=Rtot / Rbar, I=np.asarray(IS, float), n_ref=sum(1 for i in inf if isinstance(i, dict) and i.get("split_ref")), n=len(inf),
                R3_node_rel_max=(max(n3) if n3 else None))
FJ = json.load(open(os.path.join(HERE, "osk1_fit.json"))); HJ = json.load(open(os.path.join(WD, "wlj2_hm.json"))); KK = np.array(HJ["k"])
RES = dict(lane="OSK1", step="3a halo-model ratios", criteria="518643e0df", k=KK.tolist(), cases={}, checks={})
G["setz"](0.0)
P(f"OSK1 step 3a. WLJ2 definitions loaded read-only; z = 0 population set  [{time.time() - T0:.0f} s]")
ok_all = True
for ft in FOOTS:
    r1 = ratios(ft, 0.0, 1.0, "A"); st = np.array(HJ["cases"][f"Ec3|{ft}|0.0"]["R_tot"]); ka4 = float(np.max(np.abs(r1["R_tot"] / st - 1)))
    r1b = ratios(ft, 0.0, 1.0, "B"); ka4b = float(np.max(np.abs(r1b["R_tot"] / st - 1)))
    ok = ka4 <= 1e-12 and ka4b <= 1e-3 and (r1b["R3_node_rel_max"] is None or r1b["R3_node_rel_max"] <= 1e-9); ok_all &= ok
    RES["checks"][f"KA4_{ft}"] = dict(max_rel_TA=ka4, max_rel_TB=ka4b, TB_R3_node_rel_max=r1b["R3_node_rel_max"], pass_=bool(ok))
    P(f"KA4 [{ft}] Ec3 at m = 1 vs wlj2_hm.json's stored Ec3 R_tot at z 0: TA path {ka4:.1e} (line 1e-12); TB path, run through its own code with a node"
      f" inserted at R_3, {ka4b:.1e} (line 1e-3, DEPARTURES D3), node offset {r1b['R3_node_rel_max']} -> {'PASS' if ok else 'FAIL'}  [{time.time() - T0:.0f} s]")
    r2 = ratios(ft, 0.0, 2.0, "A"); kb = float(np.interp(1.0, KK, r2["R_tot"]) / np.interp(1.0, KK, r1["R_tot"]) - 1)
    RES["checks"][f"bite_{ft}"] = dict(rel_Rtot_k1=kb, pass_=bool(abs(kb) > 0.01)); ok_all &= abs(kb) > 0.01
    P(f"Bite [{ft}] Ec3 x 2 (TA) moves R_tot at k = 1 h/Mpc by {100 * kb:+.2f} % -> {'PASS' if abs(kb) > 0.01 else 'FAIL'}")
    RES["cases"][f"Ec3|{ft}"] = dict(R_tot=r1["R_tot"].tolist(), R_bar=r1["R_bar"].tolist(), I=r1["I"].tolist(), n_ref=r1["n_ref"], n=r1["n"])
    for tr in ("A", "B"):
        m = float(FJ["fit"][f"{tr}|{ft}"]["m_hat"]); r = ratios(ft, 0.0, m, tr)
        dI = float(r["I"][0] / r1["I"][0] - 1)
        RES["cases"][f"Ec3m_T{tr}|{ft}"] = dict(m=m, R_tot=r["R_tot"].tolist(), R_bar=r["R_bar"].tolist(), I=r["I"].tolist(), n_ref=r["n_ref"], n=r["n"],
                                                I_kmin_rel_to_Ec3=dI, budget_exceeded=bool(dI > 0.01), R3_node_rel_max=r["R3_node_rel_max"])
        P(f"[{ft}] Ec3 x m T{tr} (m {m:.4f}): R_tot at k 0.1 / 0.3 / 1 / 3 / 10 h/Mpc: " + " / ".join(f"{np.interp(k, KK, r['R_tot']):.4f}" for k in (0.1, 0.3, 1, 3, 10))
          + f" (Ec3: " + " / ".join(f"{np.interp(k, KK, r1['R_tot']):.4f}" for k in (0.1, 0.3, 1, 3, 10)) + f"); I(k_min) {100 * dI:+.2f} % vs Ec3 -> "
          + ("MASS BUDGET EXCEEDED" if dI > 0.01 else "budget within 1 %") + f"; reference halos {r['n_ref']}/{r['n']}  [{time.time() - T0:.0f} s]")
RES["checks"]["all_pass"] = bool(ok_all)
json.dump(RES, open(os.path.join(HERE, "osk1_hm.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "osk1_hm.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(0 if ok_all else 1)
