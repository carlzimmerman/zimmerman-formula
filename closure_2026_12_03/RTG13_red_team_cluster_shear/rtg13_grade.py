#!/usr/bin/env python3
"""RTG13 driver (FROZEN_CRITERIA.md): ZN4's own grader text (ZN1's zn1_grade.py with ZN4's substitutions, shapes zn4_shapes.json),
run unedited in its physics, one job at a time, nice 17, one thread. Jobs vary only the gas-scale offset that ZN4 uses
(GS4's measured +0.005 dex) by its stated +-1 sigma (0.017 dex), which is the X-ray gas-mass calibration carrier.
Both footings are read side by side from the same run (never pooled). Temporary work dirs live inside this folder.
    python3 rtg13_grade.py [BASE_0.034 GASP_0.034 GASM_0.034 BASE_0.0615 GASP_0.0615 GASM_0.0615]
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing."""
import json, os, signal, sys
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE)); RB6 = os.path.join(REPO, "rebuild_2026_10_22")
ZN1D = os.path.join(RB6, "ZN1_zooms_to_z0"); ZN4D = os.path.join(RB6, "ZN4_cluster_resolution")
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"; sys.dont_write_bytecode = True
os.environ["TMPDIR"] = os.path.join(HERE, "tmp"); os.makedirs(os.environ["TMPDIR"], exist_ok=True)
import tempfile; tempfile.tempdir = os.environ["TMPDIR"]
T3 = open(os.path.join(ZN1D, "zn1_grade.py")).read()
def _s(a, b, n=1):
    global T3
    assert T3.count(a) == n, a
    T3 = T3.replace(a, b)
# location: this lane sits outside rebuild_2026_10_22, so RB is pinned there (as OTA1 does)
_s('HERE = os.path.dirname(os.path.abspath(__file__)); RB = os.path.dirname(HERE)', f'HERE = os.path.dirname(os.path.abspath(__file__)); RB = {RB6!r}')
# ZN4's own substitutions (zn4_grade.py), the ones that touch the grading path
_s("""_d = open({os.path.join(MA1, 'ma1_def.py')!r}).read() + open({os.path.join(HERE, 'zn1_def.py')!r}).read()""", """_d = open({os.path.join(MA1, 'ma1_def.py')!r}).read() + open({os.path.join(RB, 'ZN1_zooms_to_z0', 'zn1_def.py')!r}).read() + open({os.path.join(RB, 'ZN3_native_shape_at_1e15', 'zn3_def.py')!r}).read()""")
_s('open(os.path.join(HERE, "zn1_boot_tail.py")).read()', 'open(os.path.join(RB, "ZN1_zooms_to_z0", "zn1_boot_tail.py")).read()')
# the gas file is passed as text (as M3A1 and OTA1 drive it); the tag hashes it; nice 17
_s('open(xf, "w").write(GAS if gas else "")', 'open(xf, "w").write(gas)')
_s('{int(gas)}', '{abs(hash(gas)) % 10 ** 8}')
_s('["nice", "-n", "5", sys.executable', '["nice", "-n", "17", sys.executable')
_s('PYTHONHASHSEED="0",', 'PYTHONHASHSEED="0", PYTHONDONTWRITEBYTECODE="1", TMPDIR=os.environ["TMPDIR"],')
K = T3.index('if __name__ == "__main__":\n    if "--k3" in sys.argv:')
exec(compile(T3[:K], os.path.abspath(__file__), "exec"))
SH = os.path.join(ZN4D, "zn4_shapes.json")
GASX = {"BASE": "0.005", "GASP": "0.022", "GASM": "-0.012"}
def gasfile(name):
    g = GAS.replace("0.111", GASX[name]); assert g != GAS; return g
FEET2 = ("canonical", "alt")
def cellsf(R, foot):
    c = R["grader"][foot]["clusters"]["cells"]; O = {}
    for h in HH:
        m = R["M_outer"][f"{foot}|{h}"]; O[h] = {k: dict(v) for k, v in c[h].items()}
        for k, A in [("G-OUT-Mall", m["all"])] + [(f"G-OUT-M{t + 1}", m["terc"][t]) for t in range(3)]:
            v = O[h][k]; s = v["s"] * A / v["meas"]; v.update(meas=A, s=s, Z=(A - v["pred"]) / s)
    return O
CJ = os.path.join(HERE, "cache_jobs"); os.makedirs(CJ, exist_ok=True)
signal.signal(signal.SIGTERM, lambda *a: (_ for _ in ()).throw(KeyboardInterrupt()))
def job(name, fs):
    f = os.path.join(CJ, f"{name}_{fs}.json")
    if os.path.exists(f): return json.load(open(f))
    try: R = run(fs, "fs", gasfile(name), SH)
    except KeyboardInterrupt: sys.exit(75)
    O = dict(gas=GASX[name], fs=fs, cells={ft: cellsf(R, ft) for ft in FEET2}, xcop={ft: {k: R["footings"][ft][k] for k in ("mean", "rms")} for ft in FEET2})
    json.dump(O, open(f + ".tmp", "w"), default=float); os.replace(f + ".tmp", f); return O
if __name__ == "__main__":
    import time
    ALL = ["BASE_0.034", "GASP_0.034", "GASM_0.034", "BASE_0.0615", "GASP_0.0615", "GASM_0.0615"]; want = sys.argv[1:] or ALL
    for j in ALL:
        if j not in want: continue
        n, fs = j.split("_"); t0 = time.time(); O = job(n, fs)
        for ft in FEET2:
            c = O["cells"][ft]; print(j, ft, " ".join(f"{h} M3 {c[h]['G-OUT-M3']['Z']:+.3f} (A {c[h]['G-OUT-M3']['meas']:.4f} pred {c[h]['G-OUT-M3']['pred']:.4f} s {c[h]['G-OUT-M3']['s']:.4f})" for h in HH), f"X-COP {O['xcop'][ft]['mean']:+.3f} {O['xcop'][ft]['rms']:.3f}", f"[{time.time() - t0:.0f} s]", flush=True)
