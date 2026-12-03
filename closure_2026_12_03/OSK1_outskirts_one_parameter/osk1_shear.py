#!/usr/bin/env python3
"""OSK1 step 3b (FROZEN_CRITERIA.md, 518643e0df, section 4): T1 = pinned sigma8 minus raw KiDS-1000's best sigma8, in KiDS
widths, for Ec3 (rule 6's layout) and Ec3 x m (TA, TB), each case's z = 0 ratio held in z. WLJ2's wlj2_shear.py definitions
(CFG592's native machinery, CO2's response and fitp) are exec'd read-only up to its case loop; the P4 scan is WLJ2's, copied.
Reads osk1_hm.json.   nice -n 17 python3 -I -B osk1_shear.py   -> osk1_shear.json / .out
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing."""
import io, contextlib, json, math, os, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
WD = os.path.join(REPO, "closure_2026_11_14", "WLJ2_power_and_lensing_amplitude_exact_junction"); WSRC = os.path.join(WD, "wlj2_shear.py")
src = open(WSRC).read()
# DEPARTURES D5: the DESI DR2 chain behind CFG592's import-time DESI-background median is no longer on disk. That background is
# not used by T1 (the P4 scan runs on the PM background); its median is replaced by the values CFG592's committed output recorded.
_E = 'exec(compile(code[:cut], SRC, "exec"), G)'; assert src.count(_E) == 1
src = src.replace(_E, '_D = "DESI = desi_median()"; assert code.count(_D) == 1; code = code.replace(_D, "DESI = " + repr(_OSK1_DESI)); ' + _E)
cut = src.index('GRADED = ["REF", "ADOPT"')
_CF = json.load(open(os.path.join(REPO, "campaign_fresh_gravity", "CFG592_cosmic_shear_likelihood", "cfg592_native_results.json")))["background"]["DESI"]
G = {"__file__": WSRC, "__name__": "wlj2_shear_lib", "_OSK1_DESI": dict(_CF)}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src[:cut], WSRC, "exec"), G)
import numpy as np
OUT = []
def P(s=""): OUT.append(s); print(s, flush=True)
T0 = time.time()
fitp, run_held, ROWS, S8E, FOOTS = G["fitp"], G["run_held"], G["ROWS"], G["S8E"], G["FOOTS"]
P(f"OSK1 step 3b. WLJ2 shear definitions loaded read-only; CFG596 S0 rows check {'PASS' if G['ka4_ok'] else 'FAIL'}  [{time.time() - T0:.0f} s]")
def t1(Rt, ft):
    """WLJ2's P4 scan (wlj2_shear.py, copied): best sigma8 and width from a parabola near the chi^2 minimum."""
    s8 = ROWS["P2"][ft]["sigma8"]; fp = (s8 / S8E) ** 2
    grid = np.arange(0.70, 0.9001, 0.0125); c2 = np.array([fitp("KiDS", run_held(Rt, (float(s) / S8E) ** 2))["chi2"] for s in grid]); i = int(np.argmin(c2))
    lo_, hi_ = max(i - 2, 0), min(i + 3, len(grid)); co = np.polyfit(grid[lo_:hi_], c2[lo_:hi_], 2); sb = -co[1] / (2 * co[0]); wid = 1 / math.sqrt(co[0])
    m = fitp("KiDS", run_held(Rt, fp))
    return dict(best_sigma8=float(sb), width=float(wid), T1=float((s8 - sb) / wid), pinned_sigma8=s8, P4_chi2=m["chi2"], P4_p=m["p"])
HJ = json.load(open(os.path.join(HERE, "osk1_hm.json"))); WS = json.load(open(os.path.join(WD, "wlj2_shear.json")))
RES = dict(lane="OSK1", step="3b T1", criteria="518643e0df", cases={}, checks={}, words={}); ok = bool(G["ka4_ok"])
for ft in FOOTS:
    e = t1(np.array(HJ["cases"][f"Ec3|{ft}"]["R_tot"]), ft); st = WS["P4_scan"][f"Ec3|{ft}"]["pinned_minus_best_in_widths"]; d = abs(e["T1"] - st)
    RES["cases"][f"Ec3|{ft}"] = e; RES["checks"][f"KA4_T1_{ft}"] = dict(T1=e["T1"], wlj2=st, abs=d, pass_=bool(d <= 1e-3)); ok &= d <= 1e-3
    P(f"KA4 [{ft}] T1(Ec3) {e['T1']:.4f} vs WLJ2's stored {st:.4f} (|d| {d:.1e}) -> {'PASS' if d <= 1e-3 else 'FAIL'}; best sigma8 {e['best_sigma8']:.4f} +- {e['width']:.4f}  [{time.time() - T0:.0f} s]")
    for tr in ("A", "B"):
        c = HJ["cases"][f"Ec3m_T{tr}|{ft}"]; r = t1(np.array(c["R_tot"]), ft); dT = r["T1"] - e["T1"]
        w = "S8 GAP WORSENS" if dT > 0.02 else ("S8 GAP EASES" if dT < -0.02 else "LEAVES UNCHANGED")
        budget = "MASS BUDGET EXCEEDED" if c["budget_exceeded"] else "budget within 1 %"
        RES["cases"][f"Ec3m_T{tr}|{ft}"] = dict(**r, m=c["m"], dT1=dT, word=w, budget=budget, I_kmin_rel=c["I_kmin_rel_to_Ec3"])
        RES["words"][f"T{tr}|{ft}"] = f"{w}; {budget}"
        P(f"[{ft}] Ec3 x m T{tr} (m {c['m']:.4f}): T1 {r['T1']:.4f} (Delta T1 {dT:+.4f}); best sigma8 {r['best_sigma8']:.4f}; P4 chi2 {r['P4_chi2']:.2f} p {r['P4_p']:.4f}"
          f" -> {w}; I(k_min) {100 * c['I_kmin_rel_to_Ec3']:+.2f} % -> {budget}  [{time.time() - T0:.0f} s]")
RES["checks"]["all_pass"] = bool(ok)
json.dump(RES, open(os.path.join(HERE, "osk1_shear.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "osk1_shear.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(0 if ok else 1)
