#!/usr/bin/env python3
"""SPC1 S4: on CONE1's superluminal branch (eta = 0.99 gamma_L), does the z = 3 Horava completion's heavy lapse mode
reopen the gravitational Cherenkov channel?

Charter FROZEN_CRITERIA.md, addendum CHARTER_ADDENDUM_A1.md (sec. 2, 5). Executes CUT1's committed cut1_cutoff.py
(54fd348bd7) without main(); rebinds only ETAS = [0.99]; calls CUT1's combo, loss_I, survival unedited.
Analytic large-k form of the heavy mode (written in A1 before any number): omega^2 ~ 2 Lambda^4/(eta k^4), v ~ Lambda^2/k^3.
Information only; frozen v3s kappa = 1/2 FITTED; footings computed separately, never pooled.

  OMP_NUM_THREADS=1 nice -n 10 python3 -B spc1_heavy.py
"""
import io, json, os, subprocess, sys, time, contextlib
import multiprocessing as mpr

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
CUT = os.path.join(ROOT, "closure_2026_12_19", "CUT1_uv_cutoff_cherenkov", "cut1_cutoff.py")
OUTF = os.path.join(HERE, "spc1_heavy.out")
JSONF = os.path.join(HERE, "spc1_heavy_results.json")

rel = os.path.relpath(CUT, ROOT)
blob_head = subprocess.run(["git", "-C", ROOT, "rev-parse", f"HEAD:{rel}"], capture_output=True, text=True).stdout.strip()
blob_file = subprocess.run(["git", "-C", ROOT, "hash-object", CUT], capture_output=True, text=True).stdout.strip()
assert blob_head and blob_head == blob_file, "CUT1 script differs from HEAD"

_argv = sys.argv
sys.argv = [CUT]
cg = {"__name__": "cut1lib", "__file__": CUT}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(open(CUT).read(), CUT, "exec"), cg)
sys.argv = _argv
mp = cg["mp"]
ETA = mp.mpf("0.99")
cg["ETAS"] = [ETA]                                   # the only rebinding (A1 sec. 2)
combo, survival, loss_I, D_of = cg["combo"], cg["survival"], cg["loss_I"], cg["D_of"]
FOOTS, GLx, LAMS_EV, PEV, VP_BIS = cg["FOOTS"], cg["GLx"], cg["LAMS_EV"], cg["PEV"], cg["VP_BIS"]
cg["T0"] = time.time()

lines, res = [], {"blob": blob_file, "eta_over_gammaL": "0.99"}
def log(s):
    print(s, flush=True); lines.append(s)

def run_combo(task):                                 # picklable wrapper (CUT1's combo lives in an exec namespace)
    return combo(task)

def main():
    T0 = time.time()
    log(f"SPC1 S4  eta/gamma_L = 0.99 (superluminal branch)  CUT1 blob {blob_file[:10]}  dps {mp.mp.dps}")
    tasks = [(f, ETA, c, L) for L in LAMS_EV for f in FOOTS for c in GLx]
    cmbs = []
    with mpr.get_context("fork").Pool(4) as pool:
        for i, r in enumerate(pool.imap_unordered(run_combo, tasks, chunksize=1)):
            cmbs.append(r)
            if (i + 1) % 6 == 0:
                log(f"    {i + 1}/{len(tasks)} combos  {time.time() - T0:.0f} s")
    surv, any_ok = {}, False
    for L in LAMS_EV:
        ok, tab, fl = survival(cmbs, L)
        surv[mp.nstr(L, 6)] = {"all_survive": ok, **fl, "table": tab}
        any_ok |= ok
        Dmin = min(mp.mpf(v["D_m"]) for v in tab.values())
        log(f"  Lambda {mp.nstr(L, 4)} eV: survive all {ok}; min D {mp.nstr(Dmin, 4)} m; unresolved {fl['unresolved']}; "
            f"unhealthy {fl['unhealthy']}")
    # heavy mode: slowest mode at k >= Lambda (CUT1's K2 rule), every footing and angle
    heavy = {}
    for q in cmbs:
        rows = []
        for p in q["points"]:
            kr = mp.mpf(p["k_over_Lam"])
            if kr < 1 - mp.mpf("1e-9") or not p["modes"]:
                continue
            m = p["modes"][0]
            rows.append({"k_over_Lam": mp.nstr(kr, 6), "v": mp.nstr(mp.mpf(m["v"]), 8), "S": m["S"],
                         "emitted_1e19": bool(mp.mpf(m["v"]) < VP_BIS)})
        heavy[f"{q['foot']}|ct={q['ct']}|Lambda={q['lam_ev']}"] = rows
    # analytic check of the heavy mode's large-k slope: v k^3 / Lambda^2 should be flat where omega^2 ~ 2 Lambda^4/(eta k^4)
    slope = {}
    for key, rows in heavy.items():
        big = [r for r in rows if mp.mpf(r["k_over_Lam"]) >= 10]
        if len(big) >= 2:
            a, b = big[-2], big[-1]
            ka, kb = mp.mpf(a["k_over_Lam"]), mp.mpf(b["k_over_Lam"])
            s = mp.log(mp.mpf(b["v"]) / mp.mpf(a["v"])) / mp.log(kb / ka)
            pred = mp.sqrt(2 / (ETA / 2))                   # v k^3/Lambda^2 -> sqrt(2/eta), eta = (eta/gamma_L) * 1/2
            slope[key] = {"dlnv_dlnk": mp.nstr(s, 6), "v_k3_over_Lam2_top": mp.nstr(mp.mpf(b["v"]) * kb ** 3, 6),
                          "analytic_sqrt(2/eta)": mp.nstr(pred, 6)}
    res.update({"survival": surv, "heavy_mode": heavy, "heavy_slope": slope, "combos": cmbs})
    ex = sorted(heavy)[0]
    log(f"  heavy mode example {ex}: {heavy[ex][:4]} ... {heavy[ex][-2:]}")
    log(f"  heavy-mode large-k slope (expect -3) and v k^3/Lambda^2 vs sqrt(2/eta): "
        f"{dict(list(slope.items())[:3])}")
    unres_all = all(v["unresolved"] for v in surv.values())
    res["S4_pass"] = any_ok
    res["S4_unresolved_everywhere"] = unres_all
    log(f"S4 {'PASS' if any_ok else 'FAIL'}  surviving Lambda: {[k_ for k_, v in surv.items() if v['all_survive']]}; "
        f"unresolved at every Lambda: {unres_all}  ({time.time() - T0:.0f} s)")
    open(OUTF, "w").write("\n".join(lines) + "\n")
    with open(JSONF, "w") as fh:
        json.dump(res, fh, indent=1, default=str)

if __name__ == "__main__":
    main()
