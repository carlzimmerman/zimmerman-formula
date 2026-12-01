#!/usr/bin/env python3
"""SPM1 T2 second half (criteria 8f257831ae): hand the DR3 archive file built by spm1_fetch_pm.py --release dr3 to
sb1_curve_a2.py's DR4 path, in a work copy (so nothing lands next to the SB1 files), and compare with the DR3 gate curve.
Pass = every star found, K4 medians <= 1e-9 mas/yr, curve equal to the gate's with largest |v_c difference| < 1e-6 km/s.
  python3 -B spm1_t2_curve_check.py --catalog OU.fits --report DIR/spm1_dr3_report.json --pm DIR/sb1_pm_dr3.csv --work DIR2
kappa = 1/2 FITTED; not theory closed. DR3 numbers say nothing about DR4.
"""
import hashlib, json, os, shutil, subprocess, sys
A = sys.argv[1:]
o = lambda k: os.path.abspath(A[A.index(k) + 1])
CAT, REP, PM, WORK = o("--catalog"), o("--report"), o("--pm"), o("--work")
SB1 = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "closure_2026_11_25", "SB1_self_built_dr4_curve")
sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()

print("SPM1 T2 curve check, Gaia DR3 only. kappa = 1/2 FITTED; not theory closed.")
s_a2 = sha(os.path.join(SB1, "sb1_curve_a2.py"))
print(f"sb1_curve_a2.py sha256 {s_a2} (A2.10: 4b431be2...): {s_a2.startswith('4b431be25cfdf0e8')}")
r = json.load(open(REP)); c = r["counts"]
found = c["written"] == c["stars"] == 120309
k4 = max(r["K4"]) <= 1e-9
print(f"archive file: {c['written']} of {c['stars']} stars written (all: {found}); K4 medians {r['K4']} (<= 1e-9: {k4}); "
      f"queries {r['queries']}; file sha256 {sha(PM)}")
shutil.rmtree(WORK, ignore_errors=True); os.makedirs(WORK)
for f in ("sb1_curve_a2.py", "ou24_table1.json"): shutil.copy(os.path.join(SB1, f), WORK)
p = subprocess.run([sys.executable, "-B", "sb1_curve_a2.py", "--catalog", CAT, "--run", "dr4", "--pm", PM], cwd=WORK, capture_output=True, text=True)
lines = (p.stdout + p.stderr).splitlines()
print(f"sb1_curve_a2.py --run dr4 exit {p.returncode}; " + "; ".join(l for l in lines if "finite astrometry" in l or "disc sample" in l))
g = json.load(open(os.path.join(SB1, "sb1_dr3.json"))); n = json.load(open(os.path.join(WORK, "sb1_dr4.json")))
same_shape = len(g["vc"]) == len(n["vc"]) and g["edges"] == n["edges"] and g["n_disc"] == n["n_disc"]
dmax = max(max(abs(x - y) for x, y in zip(g[k], n[k])) for k in ("R", "vc", "lo", "hi")) if same_shape else float("inf")
dsl = max(abs(g[k] - n[k]) for k in ("slope_15_27p5", "slope_err", "slope_15_22"))
curve = same_shape and dmax < 1e-6 and dsl < 1e-9
print(f"curve vs the DR3 gate: bins {len(n['vc'])} / {len(g['vc'])}, edges equal {g['edges'] == n['edges']}, disc {n['n_disc']} / {g['n_disc']}; "
      f"largest |R, v_c, percentile difference| {dmax:.3g} km/s; largest slope difference {dsl:.3g} -> {'PASS' if curve else 'FAIL'}")
ok = found and k4 and curve and p.returncode == 0
print(f"T2 {'PASS' if ok else 'FAIL'}: the archive fetch, the A2.3 file and sb1_curve_a2.py's DR4 path reproduce the DR3 gate curve; this says nothing about DR4.")
sys.exit(0 if ok else 1)
