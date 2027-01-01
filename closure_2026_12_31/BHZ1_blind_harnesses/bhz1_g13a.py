#!/usr/bin/env python3
"""BHZ1 harness H13 (FROZEN_CRITERIA.md section 3): gate G13a under rule 5 as written (one-sided), ZN4's G-OUT-M3.
    nice -n 17 python3 -B bhz1_g13a.py          controls K0, K0L, K-lin, mocks, sabotages   -> bhz1_g13a.out / .json
    nice -n 17 python3 -B bhz1_g13a.py DIR      the same, then the word on DIR (arrival.json, set/, gas.json, optional lcdm.json)
Form B: G13A_LEGACY_RAWGAS's frozen driver text (grade.py: ZN1's zn1_grade.py with ZN4's substitutions, KLC1's shim);
LCDM: LFX1's harness through HSB1's texts, as klc1_lcdm.py drives them. Other lanes' texts are executed read-only with
their cache and temporary paths moved into this lane's g13a_work/ (this file is also the worker of both). Runs without -I:
the LCDM worker reads the shear redirect through KLC1's sitecustomize on PYTHONPATH.
Information only; a word moves only by Carl's dated decision. kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, math, os, shutil, sys, time, types
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
WORK = os.path.join(HERE, "g13a_work"); os.makedirs(os.path.join(WORK, "tmp"), exist_ok=True)
GRADE = os.path.join(REPO, "deepseek_push", "AGENTS_2026_12_14_CLOSURE", "G13A_LEGACY_RAWGAS", "grade.py")
LFXD = os.path.join(REPO, "closure_2026_12_08", "LFX1_like_for_like_fail_ledger"); HSBD = os.path.join(REPO, "closure_2026_12_08", "HSB1_hydrostatic_bias_g13a")
KLCD = os.path.join(REPO, "closure_2026_12_09", "KLC1_kids_legacy_cluster_outer_shear_g13a"); LEG = os.path.join(KLCD, "set_LEGACY")
RB6 = os.path.join(REPO, "rebuild_2026_10_22"); X7D = os.path.join(RB6, "X7_cluster_core_significance"); X2D = os.path.join(RB6, "X2_cluster_outskirts")
def sub(T, a, b):
    assert T.count(a) == 1, a; return T.replace(a, b)
def text_B():
    T = open(GRADE).read()
    T = sub(T, 'HERE = os.path.dirname(os.path.abspath(__file__))\n', f'HERE = {WORK!r}\n')
    T = sub(T, 'SET = os.path.join(REPO, "closure_2026_12_09", "KLC1_kids_legacy_cluster_outer_shear_g13a", "set_LEGACY")', f'SET = os.environ.get("BHZ1_SET", {LEG!r})')
    return T[:T.index('\nif __name__ == "__main__":')]
def text_L():
    T = open(os.path.join(LFXD, "lfx1_g13a.py")).read()
    T = sub(T, 'HERE = os.path.dirname(os.path.abspath(__file__))\n', f'HERE = {LFXD!r}\n')
    T = sub(T, 'os.environ["TMPDIR"] = os.path.join(HERE, "tmp_g13a")', f'os.environ["TMPDIR"] = {os.path.join(WORK, "tmp")!r}')
    T = sub(T, 'CJ = os.path.join(HERE, "cache_g13a"); os.makedirs(CJ, exist_ok=True)', 'CJ = None')
    return T[:T.index('\nif __name__ == "__main__":')]
if "--worker" in sys.argv:                                             # worker of both harness texts: runs ZN1's worker branch and exits there
    exec(compile(text_B() if os.environ.get("BHZ1_WORKER_KIND") == "B" else text_L(), os.path.abspath(__file__), "exec"), {"__file__": os.path.abspath(__file__), "__name__": "bhz1_worker"})
    sys.exit(0)

import numpy as np
T0 = time.time(); OUT = []; BAD = []; RES = dict(lane="BHZ1 H13", checks={}, jobs={}, words={})
def P(s=""): OUT.append(str(s)); print(s, flush=True)
def check(n, ok): P(f"  {'PASS' if ok else 'FAIL'}  {n}"); RES["checks"][n] = bool(ok); BAD.extend([] if ok else [n])
FS = "0.034"; HH = ("h0672", "h0686"); FEET = ("canonical", "alt")
A4GAS = dict(F=[1.406047524129914, 1.2941958414499861, 1.241652307592411], s=2.825, source="RAW13b APEC (PRX1 A4)", independent=False)
RECGAS = dict(F=[1.0115794542598986] * 3, s=2.7774425603108597, source="record gas GS4", independent=False)
RECORD_L1 = [0.925, 0.85, 0.95]

# ---------------- form B: grade.py's namespace
os.environ["BHZ1_WORKER_KIND"] = "B"
GB = {"__file__": os.path.abspath(__file__), "__name__": "bhz1_gradeB"}; exec(compile(text_B(), GRADE, "exec"), GB)
def red(setd): return {os.path.join(X7D, "x7_measure_percluster.npz"): os.path.join(setd, "x7_measure_percluster.npz"), os.path.join(X7D, "x7_analysis_results.json"): os.path.join(setd, "x7_analysis_results.json"),
                       os.path.join(X2D, "x2_replay_percluster.npz"): os.path.join(setd, "x2_replay_percluster.npz")}
def jobB(label, setd, gas):
    os.environ["BHZ1_WORKER_KIND"] = "B"; os.environ["BHZ1_SET"] = setd; GB["RED"] = red(setd); t = time.time()
    O = GB["job"](dict(tag=f"B_{label}", F=list(gas["F"]), s=float(gas["s"]), fs=FS))
    c = {ft: {h: O["cells"][ft][h]["G-OUT-M3"] for h in HH} for ft in FEET}; RES["jobs"][f"B_{label}"] = c
    P(f"    job B_{label}: " + " | ".join(f"[{ft}] " + " ".join(f"{h} Z {c[ft][h]['Z']:+.4f} (meas {c[ft][h]['meas']:.4f} pred {c[ft][h]['pred']:.4f} s {c[ft][h]['s']:.4f})" for h in HH) for ft in FEET) + f"  [{time.time() - t:.0f} s]")
    return c

# ---------------- LCDM: LFX1's harness through HSB1's texts (klc1_lcdm.py's way, paths moved here)
os.environ["PYTHONPATH"] = os.path.join(KLCD, "klc1_site"); os.environ["KLC1_HITLOG"] = os.path.join(WORK, "tmp", "hits.log")
def load_L():
    M = types.ModuleType("lfx1_g13a"); M.__file__ = os.path.abspath(__file__); os.environ["BHZ1_WORKER_KIND"] = "L"
    exec(compile(text_L(), os.path.join(LFXD, "lfx1_g13a.py"), "exec"), M.__dict__); return M
def hsb(name):
    L = load_L(); T = open(os.path.join(HSBD, name)).read()
    T = sub(T, 'spec = importlib.util.spec_from_file_location("lfx1_g13a", os.path.join(LFXD, "lfx1_g13a.py")); L = importlib.util.module_from_spec(spec); spec.loader.exec_module(L)', 'L = _BHZ1_L')
    T = sub(T, 'os.environ["TMPDIR"] = os.path.join(HERE, "tmp")', f'os.environ["TMPDIR"] = {os.path.join(WORK, "tmp")!r}')
    cj = "cache_a2" if "a2" in name else "cache_jobs"
    T = sub(T, f'L.CJ = os.path.join(HERE, "{cj}")', f'L.CJ = {os.path.join(WORK, "lcdm_" + cj)!r}')
    T = T[:T.index('\nif __name__ == "__main__":')]
    g = {"__file__": os.path.join(HSBD, name), "__name__": "bhz1_" + name, "_BHZ1_L": L}; exec(compile(T, g["__file__"], "exec"), g); return g["L"], g
L1, G1 = hsb("hsb1.py"); L2, G2 = hsb("hsb1_a2.py")
P_RC = 1 - L1.FG["slope"] * 1.19 / 3
def jobL(label, setd, route, x):
    os.environ["BHZ1_WORKER_KIND"] = "L"; os.environ["KLC1_REDIRECT"] = json.dumps(red(setd)); t = time.time()
    Lx = L1 if route == "L1" else L2; Lx.CJ = os.path.join(WORK, "lcdm", label); os.makedirs(Lx.CJ, exist_ok=True)
    nm = f"{route}_{x:.6f}"; Lx.JOBS[nm] = dict(Lx.BASE, hse=x ** P_RC) if route == "L1" else dict(Lx.BASE, cat2=True, q=x)
    O = Lx.job(nm, FS); c = {ft: {h: O["cells"][ft][h]["G-OUT-M3"] for h in HH} for ft in FEET}; RES["jobs"][f"L_{label}_{nm}"] = c
    P(f"    job L_{label} {nm}: " + " | ".join(f"[{ft}] " + " ".join(f"{h} Z {c[ft][h]['Z']:+.4f} (meas {c[ft][h]['meas']:.4f} pred {c[ft][h]['pred']:.4f})" for h in HH) for ft in FEET) + f"  [{time.time() - t:.0f} s]")
    return c

# ---------------- words
def finite(c): return all(math.isfinite(c[ft][h]["Z"]) and math.isfinite(c[ft][h]["s"]) and c[ft][h]["s"] > 0 for ft in FEET for h in HH)
def wordB(c, ft): return "FAILS" if any(c[ft][h]["Z"] < -2 for h in HH) else "NOT FALSIFIED (ONE-SIDED)"
def two_sided(c, ft): return "within |Z| <= 2" if all(abs(c[ft][h]["Z"]) <= 2 for h in HH) else "outside"
def wordL(cs, ft):
    ok = [all(abs(c[ft][h]["Z"]) <= 2 for h in HH) for c in cs]; return "PASSES" if all(ok) else "FAILS" if not any(ok) else "CANNOT BE DECIDED"
def lfl(b, l, have_l):
    if not have_l: return "CANNOT BE DECIDED (no D13-L1 or D13-L2; PRX1's today word)"
    if b == "FAILS": return {"FAILS": "SHARED FAIL", "PASSES": "FORM B ONLY", "CANNOT BE DECIDED": "CANNOT BE DECIDED"}[l]
    return "SHARED NOT DECIDED" if l == "CANNOT BE DECIDED" else "ONE SIDE NOT DECIDED"
def arrival(a):
    why = []; src = (a.get("shear_source", "") + " " + a.get("survey", "")).lower()
    if "kids-1000" in src or "kids1000" in src or "kids-legacy" in src or "kids legacy" in src: why.append("shear is KiDS-1000 or KiDS-Legacy (both already graded)")
    if a.get("g_out_m3_measured", 0) < 100: why.append("fewer than 100 of the 109 G-OUT-M3 clusters measured")
    if not a.get("holds_zn4_326", False): why.append("set does not state that it holds ZN4's 326 eRASS1 clusters")
    return why
def gas_ok(g): return len(g["F"]) == 3 and all(0.5 <= f <= 2 for f in g["F"]) and 1.5 <= g["s"] <= 4.5
def grade_set(label, setd, gas, arr, lcdm=None):
    why = arrival(arr) + ([] if gas_ok(gas) else ["gas F or s outside the arrival lines"])
    cB = jobB(label, setd, gas)
    route, xs = (lcdm["route"], lcdm["omb"] if lcdm["route"] == "L1" else lcdm["q"]) if lcdm else ("L1", RECORD_L1)
    cL = [jobL(label, setd, route, x) for x in xs]
    r = dict(arrival=why, gas=gas, lcdm_route=route, lcdm_values=xs, foot={})
    for ft in FEET:
        ev = (not why) and finite(cB) and all(finite(c) for c in cL) and not BAD
        wb = wordB(cB, ft) if finite(cB) else None; wl = wordL(cL, ft) if all(finite(c) for c in cL) else None
        r["foot"][ft] = dict(Z={h: cB[ft][h]["Z"] for h in HH}, formB=wb if ev else "NOT EVALUABLE", gate=("FAILS" if wb == "FAILS" else "NOT DECIDED") if ev else "NOT EVALUABLE",
                             zn4_two_sided=two_sided(cB, ft) if finite(cB) else None, lcdm=(wl if lcdm else f"information at record-only L1 values: {wl}") if ev else "NOT EVALUABLE",
                             lcdm_Z=[{h: c[ft][h]["Z"] for h in HH} for c in cL], like_for_like=lfl(wb, wl, lcdm is not None) if ev else "NOT EVALUABLE", would_be=dict(formB=wb, lcdm=wl))
        x = r["foot"][ft]
        P(f"  [{label}] [{ft}] form B Z {x['Z']['h0672']:+.3f} / {x['Z']['h0686']:+.3f}: **{x['formB']}** -> G13a {x['gate']}; ZN4 two-sided (information): {x['zn4_two_sided']}; LCDM {x['lcdm']}; like for like {x['like_for_like']}"
          + (f"   (would-be {x['would_be']}; arrival: {why})" if x["formB"] == "NOT EVALUABLE" else ""))
    return r

# ---------------- mock sets: set_LEGACY, leakP = 0, column D scaled per h cell (index 1 h0672, 2 h0686, 0 with h0672's)
def make_set(label, k=None):
    d = os.path.join(WORK, "sets", label); os.makedirs(d, exist_ok=True)
    for f in ("x7_analysis_results.json", "x7_psf_regression_results.json", "set_info.json"): shutil.copy(os.path.join(LEG, f), os.path.join(d, f))
    s7 = dict(np.load(os.path.join(LEG, "x7_measure_percluster.npz"))); s2 = dict(np.load(os.path.join(LEG, "x2_replay_percluster.npz")))
    s7["leakP"] = np.zeros_like(s7["leakP"])
    if k is not None:
        for s in (s7, s2):
            D = np.array(s["D"], float); D[:, 0] *= k["h0672"]; D[:, 1] *= k["h0672"]; D[:, 2] *= k["h0686"]; s["D"] = D.astype(s["D"].dtype)
    np.savez_compressed(os.path.join(d, "x7_measure_percluster.npz"), **s7); np.savez_compressed(os.path.join(d, "x2_replay_percluster.npz"), **s2)
    json.dump(dict(base="set_LEGACY", leakP=0, k=k), open(os.path.join(d, "variant.json"), "w")); return d
MOCKARR = dict(shear_source="synthetic mock rescaled from KLC1 set_LEGACY", survey="MOCK", team_produced=True, holds_zn4_326=True, g_out_m3_measured=108)

if __name__ == "__main__":
    P("BHZ1 H13: G13a under rule 5 as written (one-sided), ZN4's G-OUT-M3, f* 0.034, h cells 0.672 / 0.686. Information only. kappa = 1/2, 5.41, L* FITTED; footings never pooled.")
    P("\n== controls ==")
    k0 = jobB("K0_legacy_A4", LEG, A4GAS)
    check("K0 set_LEGACY with A4 gas reproduces G13A_LEGACY_RAWGAS MAIN, canonical Z +1.256 / +1.546 (1e-3)", abs(k0["canonical"]["h0672"]["Z"] - 1.256) <= 1e-3 and abs(k0["canonical"]["h0686"]["Z"] - 1.546) <= 1e-3)
    k0l = jobL("K0L_legacy", LEG, "L1", 0.925)
    check("K0L LCDM at (1 - b) 0.925 RC on set_LEGACY reproduces KLC1, canonical Z -2.809 / -1.678 (1e-3)", abs(k0l["canonical"]["h0672"]["Z"] + 2.809) <= 1e-3 and abs(k0l["canonical"]["h0686"]["Z"] + 1.678) <= 1e-3)
    L0 = make_set("L0"); b0 = jobB("L0", L0, A4GAS); l0 = jobL("L0", L0, "L1", 0.925)
    half = make_set("HALF", dict(h0672=0.5, h0686=0.5)); bh = jobB("HALF", half, A4GAS)
    lin = max(abs(bh[ft][h]["meas"] / (0.5 * b0[ft][h]["meas"]) - 1) for ft in FEET for h in HH); RES["K_lin"] = lin
    check(f"K-lin the set scaled by 0.5 gives meas = 0.5 meas0: max rel {lin:.1e} (line 1e-6)", lin <= 1e-6)
    LINOK = lin <= 1e-6
    P("\n== mocks ==")
    kF = {h: b0["canonical"][h]["pred"] / b0["canonical"][h]["meas"] for h in HH}; kL = {h: l0["canonical"][h]["pred"] / l0["canonical"][h]["meas"] for h in HH}
    RES["k"] = dict(FLOOR=kF, LTRUE=kL); P(f"  k FLOOR {kF}; k LTRUE {kL}")
    M = {}
    M["FLOOR"] = grade_set("FLOOR", make_set("FLOOR", kF), A4GAS, MOCKARR)
    M["LTRUE"] = grade_set("LTRUE", make_set("LTRUE", kL), A4GAS, MOCKARR)
    M["BELOW"] = grade_set("BELOW", make_set("BELOW", {h: 0.75 * kF[h] for h in HH}), A4GAS, MOCKARR)
    try:
        cN = jobB("NULL", make_set("NULL", dict(h0672=0.0, h0686=0.0)), A4GAS); nullw = "NOT EVALUABLE" if not finite(cN) else "EVALUABLE"
    except (ZeroDivisionError, SystemExit, ValueError, FloatingPointError) as e:
        nullw = f"NOT EVALUABLE ({type(e).__name__}: {str(e)[:120]})"
    M["NULL"] = nullw; P(f"  [NULL] {nullw}")
    s2arr = dict(MOCKARR, shear_source="KiDS-1000"); M["S2"] = dict(arrival=arrival(s2arr)); P(f"  [S2] arrival: {M['S2']['arrival']}")
    gr = jobB("GASREC", os.path.join(WORK, "sets", "FLOOR"), RECGAS); M["GASREC"] = {ft: wordB(gr, ft) for ft in FEET}; P(f"  [GASREC] {M['GASREC']}")
    RES["mocks"] = M
    P("\n== known answers ==")
    check("FLOOR: canonical form B Z within 0.01 of 0 in both cells; NOT FALSIFIED (ONE-SIDED) on both footings", LINOK and all(abs(M["FLOOR"]["foot"]["canonical"]["Z"][h]) <= 0.01 for h in HH) and all(M["FLOOR"]["foot"][ft]["formB"] == "NOT FALSIFIED (ONE-SIDED)" for ft in FEET))
    check("LTRUE: LCDM Z within 0.01 of 0 at the central value, canonical; form B NOT FALSIFIED on both", LINOK and all(abs(M["LTRUE"]["foot"]["canonical"]["lcdm_Z"][0][h]) <= 0.01 for h in HH) and all(M["LTRUE"]["foot"][ft]["formB"] == "NOT FALSIFIED (ONE-SIDED)" for ft in FEET))
    check("BELOW (sabotage): form B FAILS on both footings, turned from FLOOR's word", LINOK and all(M["BELOW"]["foot"][ft]["formB"] == "FAILS" for ft in FEET))
    check("NULL: NOT EVALUABLE", str(M["NULL"]).startswith("NOT EVALUABLE"))
    check("S2: a set naming KiDS-1000 is refused at arrival", any("KiDS-1000" in x for x in M["S2"]["arrival"]))
    check("GAS-REC: form B Z > 0 on canonical, still NOT FALSIFIED (no gas lifts the one-sided reading to a pass)", all(gr["canonical"][h]["Z"] > 0 for h in HH) and all(v == "NOT FALSIFIED (ONE-SIDED)" for v in M["GASREC"].values()))
    if sys.argv[1:]:
        D = sys.argv[1]; P(f"\n== the dataset {D} ==")
        arr = json.load(open(os.path.join(D, "arrival.json"))); gas = json.load(open(os.path.join(D, "gas.json"))) if os.path.exists(os.path.join(D, "gas.json")) else A4GAS
        lc = json.load(open(os.path.join(D, "lcdm.json"))) if os.path.exists(os.path.join(D, "lcdm.json")) else None
        import hashlib; sd = os.path.abspath(os.path.join(D, "set")); tag = "DATA_" + hashlib.sha256(b"".join(open(os.path.join(sd, f), "rb").read() for f in ("x7_measure_percluster.npz", "x2_replay_percluster.npz", "x7_analysis_results.json")) + json.dumps(gas, sort_keys=True).encode()).hexdigest()[:12]
        RES["data"] = grade_set(tag, sd, gas, arr, lc)
    lf = os.path.join(LFXD, "tmp_g13a")
    if os.path.isdir(lf) and not os.listdir(lf): os.rmdir(lf); P("  (removed an empty tmp_g13a folder that LFX1's text makes in its own lane folder)")
    RES["failed"] = BAD; RES["seconds"] = round(time.time() - T0, 1)
    P(f"\nfailed checks: {BAD or 'none'}; {RES['seconds']} s. Information only; G13a's word unchanged (NOT DECIDED).")
    stem = "bhz1_g13a_data" if sys.argv[1:] else "bhz1_g13a"
    json.dump(RES, open(os.path.join(HERE, stem + ".json"), "w"), indent=1, default=float); open(os.path.join(HERE, stem + ".out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
