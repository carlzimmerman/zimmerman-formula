#!/usr/bin/env python3
"""KLP2 stage 2: calibration of every grader before any survivor is graded (FROZEN_CRITERIA section 3).
Run: OMP_NUM_THREADS=1 nice -n 10 python3 -B klp2_calibrate.py [section ...]   (sections: margin aqual g6 g10a; default all)
Each section is checkpointed in klp2_calibration.json (a finished section is not recomputed unless named).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import json
import os
import sys
import time
import warnings

import numpy as np

warnings.filterwarnings("ignore")
import klp2_common as K  # noqa: E402

OUTJ = os.path.join(K.HERE, "klp2_calibration.json")
OUTT = os.path.join(K.HERE, "klp2_calibration.out")
RES = json.load(open(OUTJ)) if os.path.exists(OUTJ) else {}
LOG = []


def P(s=""):
    print(s, flush=True); LOG.append(str(s))


def save():
    json.dump(RES, open(OUTJ, "w"), indent=1, default=float)


def sec_margin():
    import klp2_margin as M
    out = {}
    for key, (col, foot, cls, t) in K.SURV.items():
        r = M.solve_C(foot, cls, t, 1.0)
        tab = K.KLP1_TABLED[key[:2]]
        okP = r["feasible"] and abs(r["maxP"] / tab["P"] - 1) <= 1e-4
        e = M.engine_read(f"tabulated {key}", K.column(col), foot)
        okg = abs(e["gamma_v"] - tab["gv"]) <= 0.0005
        out[key] = dict(maxP=r.get("maxP"), tabled_P=tab["P"], P_ok=okP, gamma_v=e["gamma_v"], tabled_gv=tab["gv"], gv_ok=okg,
                        engine=e)
        P(f"  gate 1 [{key}] programme at the original lines: max P {r.get('maxP'):.5f} (KLP1 {tab['P']}) -> {'PASS' if okP else 'FAIL'}; "
          f"tabulated survivor pipeline gamma_v {e['gamma_v']:.4f} (KLP1 {tab['gv']}) -> {'PASS' if okg else 'FAIL'}; "
          f"engine read |Q2| band {e['Q2_band']:.4f}, Saturn mono {e['G3']['Saturn']['mono']:.3g}")
    out["PASS"] = bool(all(v["P_ok"] and v["gv_ok"] for v in out.values() if isinstance(v, dict)))
    P(f"  gate 1 calibration: {'PASS' if out['PASS'] else 'FAIL'}")
    return out


def sec_aqual():
    import klp2_aqual as AQ
    A2 = AQ.A2
    tab = {"canonical": 6.13, "alt": 6.89}
    out = {}
    mu10 = lambda x: np.asarray(x, float) / (1 + np.asarray(x, float) ** 10) ** 0.1
    for foot in ("canonical", "alt"):
        rec = AQ.q2_over_park(A2.mu_of_x, foot, "record")
        mov = AQ.q2_over_park(A2.mu_of_x, foot, "moved")
        tb = AQ.q2_table_kernel(K.rar_nodes(), foot, "moved")
        m10 = AQ.q2_over_park(mu10, foot, "moved")
        ok = all(abs(r["ratio"] / tab[foot] - 1) <= 0.02 for r in (mov, tb))
        out[foot] = dict(record_grid=rec, moved_closed=mov, moved_tabulated=tb, mu10_moved=m10, ok=ok)
        P(f"  AQUAL [{foot}] nu_RAR: record grid {rec['ratio']:.3f}, moved grid closed form {mov['ratio']:.3f}, moved grid tabulated "
          f"{tb['ratio']:.3f} x Park (ARA3 {tab[foot]}; line 2 %) -> {'PASS' if ok else 'FAIL'}; mu_10 moved grid {m10['ratio']:.3f} "
          f"(ARA3 {'0.19' if foot == 'canonical' else '0.50'}); spreads {mov['spread']:.1e} / {tb['spread']:.1e}")
    out["PASS"] = bool(out["canonical"]["ok"] and out["alt"]["ok"])
    P(f"  AQUAL calibration: {'PASS' if out['PASS'] else 'FAIL'}")
    return out


def sec_g6():
    import klp2_g6 as G6
    S = G6.S
    out = {}
    for foot in ("canonical", "alt"):
        for law, Kn, tol in (("armA", S.RAR(), 0.01), ("mu10", S.MuN(10), 0.01)):
            t0 = time.time(); r = G6.grade(Kn, foot, variants=False); rec = G6.record_cells(law, foot)
            d = max(abs(r["cells"][k]["dchi2_rec"] - rec[k]) for k in rec)
            ok = d <= tol and r["word"] == "FAILS"
            out[f"{law}_{foot}"] = dict(word=r["word"], max_dev=d, ok=ok, range=r["dchi2_range"], s=time.time() - t0)
            P(f"  G6 [{foot}] {law} closed form: {r['word']}, dchi2_rec {r['dchi2_range'][0]:.2f}-{r['dchi2_range'][1]:.2f}, max |dev| vs record {d:.4f} (line {tol}) -> {'PASS' if ok else 'FAIL'} ({time.time() - t0:.0f} s)")
        Kt = G6.TabKernel(K.rar_nodes(), "nu_RAR tabulated on KLP1's grid")
        t0 = time.time(); r = G6.grade(Kt, foot, variants=False); rec = G6.record_cells("armA", foot)
        d = max(abs(r["cells"][k]["dchi2_rec"] - rec[k]) for k in rec)
        ok = d <= 0.10 and r["word"] == "FAILS"
        iso = G6.iso_check(Kt)
        out[f"armA_tab_{foot}"] = dict(word=r["word"], max_dev=d, ok=ok, range=r["dchi2_range"], iso_B3=iso, cells=r["cells"])
        P(f"  G6 [{foot}] nu_RAR tabulated (lane class): {r['word']}, dchi2_rec {r['dchi2_range'][0]:.2f}-{r['dchi2_range'][1]:.2f}, max |dev| {d:.4f} (line 0.10) -> {'PASS' if ok else 'FAIL'}; isolated check B3 {iso:.2e} ({time.time() - t0:.0f} s)")
    out["PASS"] = bool(all(v["ok"] for v in out.values() if isinstance(v, dict)))
    P(f"  G6 calibration: {'PASS' if out['PASS'] else 'FAIL'}")
    return out


def sec_g10a():
    import klp2_g10a as GA
    out = {}
    KA1 = {"canonical": (0.054087447879939264, 0.52), "alt": (0.05371798965550355, 0.44)}
    L0 = {"canonical": 0.05604648661757261, "alt": 0.055825899993940685}
    ok = True
    for foot in ("canonical", "alt"):
        s = GA.sparc_stat(GA.nu_simple, GA.A0_GRADE[foot])
        n = GA.sparc_stat(lambda y: np.ones_like(y), GA.A0_GRADE[foot])
        nmN = K.nm1_table(K.newton_nodes())
        tn = GA.sparc_stat(lambda y: 1.0 + nmN(y), GA.A0_GRADE[foot])
        e = GA.sparc_stat(GA.nu_simple, GA.A0_PD1[foot], foot, with_T=True)
        c1 = abs(s["all"]["rms"] - KA1[foot][0]) <= 0.001 and s["U_median"] == KA1[foot][1]
        c2 = abs(n["all"]["rms"] - 0.2528) <= 0.001 and n["U_median"] == 1.20
        c3 = abs(e["all"]["rms"] - L0[foot]) <= 0.001
        out[foot] = dict(simple=s, newton=n, newton_tab=tn, exact_simple=e, ok=bool(c1 and c2 and c3))
        ok &= c1 and c2 and c3
        P(f"  G10a [{foot}] algebraic simple {s['all']['rms']:.6f} @ U {s['U_median']:.2f} (QX8 KA1 {KA1[foot][0]:.6f} @ {KA1[foot][1]}) -> {'PASS' if c1 else 'FAIL'}; "
          f"Newton {n['all']['rms']:.4f} @ {n['U_median']:.2f} (EM1 0.2528 @ 1.20) -> {'PASS' if c2 else 'FAIL'} (tabulated Newton {tn['all']['rms']:.4f}); "
          f"with QX8's T {e['all']['rms']:.5f} (PD1 L0 {L0[foot]:.5f}) -> {'PASS' if c3 else 'FAIL'}")
    F = GA.F25()
    tabled = {"nu_rar": 0.2015, "mu_exp": 0.2030, "mu_10": 0.2087, "mu_5": 0.2076}
    fr = {"mu_10": 1.000, "mu_5": 0.999}
    rr = {}
    for k in tabled:
        j = F.joint(k); rr[k] = dict(rms=j["rms"], a0=j["a0"], ups=j["ups"])
    for k in fr:
        rr[k].update(F.compare(k))
    rr["mu_exp"].update(F.compare("mu_exp"))
    c4 = all(abs(rr[k]["rms"] - v) <= 0.001 for k, v in tabled.items()) and all(abs(rr[k]["frac_gt0"] - v) <= 0.002 for k, v in fr.items())
    out["f25"] = dict(rows=rr, ok=bool(c4)); ok &= c4
    P("  G10a resampling (f25 copy): " + "; ".join(f"{k} RMS {rr[k]['rms']:.4f} (f25 {tabled[k]})" + (f", frac>0 {rr[k]['frac_gt0']:.3f}" if 'frac_gt0' in rr[k] else "") for k in tabled)
      + f" -> {'PASS' if c4 else 'FAIL'}")
    out["PASS"] = bool(ok)
    P(f"  G10a calibration: {'PASS' if ok else 'FAIL'}")
    return out


def main():
    secs = sys.argv[1:] or ["margin", "aqual", "g6", "g10a"]
    P(f"KLP2 calibration (FROZEN_CRITERIA section 3). Scope: {K.SCOPE}.")
    for s in secs:
        t0 = time.time(); P(f"\n[{s}]")
        RES[s] = globals()[f"sec_{s}"](); RES[s]["seconds"] = time.time() - t0; save()
    prev = open(OUTT).read() if os.path.exists(OUTT) else ""
    open(OUTT, "w").write(prev + "\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
