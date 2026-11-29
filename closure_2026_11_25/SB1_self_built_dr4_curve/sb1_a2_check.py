#!/usr/bin/env python3
"""SB1 A2.10 check (Gaia DR3 only; no DR4 byte is read or exists): the DR4 path of the curve code, tested by a self-join.

A proper-motion file is built from Ou+24's own DR3 columns, in the layout of AMENDMENT_A2.md section A2.3, and handed
to the code's DR4 path. If the join works, the curve must equal the DR3 gate curve exactly.
  A  sealed sb1_curve.py, --run dr4 on that file     expected to FAIL to match (the error A2.10 records)
  B  sb1_curve_a2.py, --run dr3                      must reproduce the sealed gate outputs byte for byte
  C  sb1_curve_a2.py, --run dr4 on that file         must equal the DR3 gate curve exactly
The scripts are copied to a work folder and run there, so no output of this check lands next to the sealed files.
  python3 -B sb1_a2_check.py --catalog OU.fits --work DIR
kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing here says the data favour the framework.
"""
import hashlib, json, os, shutil, subprocess, sys
import numpy as np
from astropy.io import fits

HERE = os.path.dirname(os.path.abspath(__file__))
A = sys.argv[1:]
CAT = os.path.abspath(A[A.index("--catalog") + 1]); WORK = os.path.abspath(A[A.index("--work") + 1])


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def run(folder, script, *args):
    r = subprocess.run([sys.executable, "-B", script, "--catalog", CAT, *args], cwd=folder, capture_output=True, text=True)
    return r.returncode, (r.stdout + r.stderr)


def line(text, key):
    return next((l.strip() for l in text.splitlines() if key in l), "(no such line)")


def main():
    ok = True
    print("SB1 A2.10 check, Gaia DR3 only, non-scoring. kappa = 1/2 FITTED; not theory closed.")
    print(f"sealed sb1_curve.py sha256 {sha(os.path.join(HERE, 'sb1_curve.py'))}")
    print(f"sb1_curve_a2.py     sha256 {sha(os.path.join(HERE, 'sb1_curve_a2.py'))}")
    for sub, script in (("sealed", "sb1_curve.py"), ("a2", "sb1_curve_a2.py")):
        d = os.path.join(WORK, sub); shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
        shutil.copy(os.path.join(HERE, script), d); shutil.copy(os.path.join(HERE, "ou24_table1.json"), d)
    # the self-join file, in A2.3's layout (the DR3 identifier as source_id; extra columns after the six the code reads)
    d = fits.open(CAT, memmap=True)[1].data
    sid = np.asarray(d["GAIAEDR3_SOURCE_ID_x"]).astype(np.int64)
    cols = [np.asarray(d[k]).astype(np.float64) for k in ("GAIAEDR3_PMRA", "GAIAEDR3_PMDEC", "GAIAEDR3_PMRA_ERROR", "GAIAEDR3_PMDEC_ERROR", "pmra_pmdec_corr")]
    pmf = os.path.join(WORK, "selfjoin_dr3_pm.csv")
    with open(pmf, "w", encoding="utf-8") as fh:
        fh.write("source_id,pmra,pmdec,pmra_error,pmdec_error,pmra_pmdec_corr,dr4_source_id,n_candidates,ang_dist,mag_diff,pm_table\n")
        for i in range(len(sid)):
            fh.write(f"{int(sid[i])}," + ",".join(repr(float(c[i])) for c in cols) + f",{int(sid[i])},1,0.0,0.0,gaia_source\n")
    big = int((np.abs(sid) > 2 ** 53).sum()); lossy = int((sid.astype(np.float64).astype(np.int64) != sid).sum())
    print(f"self-join file: {len(sid)} rows, {len(np.unique(sid))} distinct identifiers; {big} identifiers above 2^53; "
          f"{lossy} change when passed through float64")

    rc, out = run(os.path.join(WORK, "sealed"), "sb1_curve.py", "--run", "dr4", "--pm", pmf)
    fa = line(out, "finite astrometry"); da = line(out, "disc sample")
    print(f"A sealed code, DR4 path: exit {rc}; {fa}; {da}; last line: {out.strip().splitlines()[-1][:160] if out.strip() else '(none)'}")
    na = int(fa.split(":")[-1]) if "finite astrometry" in fa else -1
    print(f"A the sealed code matched {na} of {len(sid)} stars -> {'the error is confirmed' if na < 0.5 * len(sid) else 'NO ERROR SEEN'}")
    ok &= na < 0.5 * len(sid)

    rc, out = run(os.path.join(WORK, "a2"), "sb1_curve_a2.py", "--run", "dr3")
    same = [sha(os.path.join(WORK, "a2", f)) == sha(os.path.join(HERE, f)) for f in ("sb1_dr3.json", "sb1_dr3.out")]
    print(f"B a2 code, DR3 gate: exit {rc}; {line(out, 'GATE:')}")
    print(f"B sb1_dr3.json sha256 {sha(os.path.join(WORK, 'a2', 'sb1_dr3.json'))} equal to the sealed file: {same[0]}; sb1_dr3.out equal: {same[1]} "
          f"-> {'PASS' if all(same) and rc == 0 else 'FAIL'}")
    ok &= all(same) and rc == 0

    rc, out = run(os.path.join(WORK, "a2"), "sb1_curve_a2.py", "--run", "dr4", "--pm", pmf)
    print(f"C a2 code, DR4 path on the self-join file: exit {rc}; {line(out, 'finite astrometry')}; {line(out, 'disc sample')}")
    try:
        g = json.load(open(os.path.join(HERE, "sb1_dr3.json"))); c = json.load(open(os.path.join(WORK, "a2", "sb1_dr4.json")))
        eq = all(g[k] == c[k] for k in ("R", "vc", "lo", "hi", "edges", "slope_15_27p5", "slope_err", "slope_15_22", "n_disc"))
        dmax = max(abs(a - b) for a, b in zip(g["vc"], c["vc"])) if len(g["vc"]) == len(c["vc"]) else float("nan")
        print(f"C curve, percentiles, bins and slopes equal to the DR3 gate run exactly: {eq} (largest |v_c difference| {dmax:.3g} km/s; "
              f"{len(c['vc'])} bins; disc sample {c['n_disc']}) -> {'PASS' if eq and rc == 0 else 'FAIL'}")
        ok &= eq and rc == 0
    except Exception as e:
        print(f"C FAIL: {type(e).__name__}: {str(e)[:120]}"); ok = False
    print(f"A2.10 CHECK {'PASS' if ok else 'FAIL'}: the corrected copy reproduces the sealed gate and its DR4 path joins; DR3 numbers say nothing about DR4.")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
