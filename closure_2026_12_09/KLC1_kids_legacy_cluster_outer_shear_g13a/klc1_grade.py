#!/usr/bin/env python3
"""KLC1 grade driver (KLC1_CRITERIA.md): ZN4's own G-OUT-M3 grader text (ZN1's zn1_grade.py with ZN4's substitutions, shapes
zn4_shapes.json), driven exactly as RTG13's rtg13_grade.py drives it (BASE job: GS4's measured gas +0.005), with ONE change:
the grader's worker runs under klc1_shim.py, which redirects the open() of the shear-profile files named in --set to a
replacement set (the per-cluster stack npz and the X7 analysis JSON that carries its calibrated sigma). Physics, model,
line and every other input are untouched. Both footings are read side by side from the same run (never pooled).
    python3 klc1_grade.py --set K1000_COMMITTED|<dir> --label LABEL [--fs 0.034 0.0615] [--trace FILE]
A set dir holds x7_measure_percluster.npz and x7_analysis_results.json (and optionally x2_replay_percluster.npz).
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing."""
import json, os, signal, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE)); RB6 = os.path.join(REPO, "rebuild_2026_10_22")
ZN1D = os.path.join(RB6, "ZN1_zooms_to_z0"); ZN4D = os.path.join(RB6, "ZN4_cluster_resolution"); X7D = os.path.join(RB6, "X7_cluster_core_significance")
X2D = os.path.join(RB6, "X2_cluster_outskirts"); SHIM = os.path.join(HERE, "klc1_shim.py")
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"; sys.dont_write_bytecode = True
TMPD = os.environ.get("KLC1_TMP") or os.path.join(HERE, "tmp"); os.environ["TMPDIR"] = TMPD; os.makedirs(TMPD, exist_ok=True)
import tempfile; tempfile.tempdir = TMPD
A = sys.argv[1:]
def arg(k, d=None): return A[A.index(k) + 1] if k in A else d
SET = arg("--set", "K1000_COMMITTED"); LABEL = arg("--label", "K0"); FSL = [x for x in ("0.034", "0.0615") if x in A[A.index("--fs") + 1:]] if "--fs" in A else ["0.034", "0.0615"]
RED = {}
if SET != "K1000_COMMITTED":
    sd = os.path.abspath(SET)
    for real, nm in ((os.path.join(X7D, "x7_measure_percluster.npz"), "x7_measure_percluster.npz"), (os.path.join(X7D, "x7_analysis_results.json"), "x7_analysis_results.json"),
                     (os.path.join(X2D, "x2_replay_percluster.npz"), "x2_replay_percluster.npz")):
        if os.path.exists(os.path.join(sd, nm)): RED[real] = os.path.join(sd, nm)
    assert os.path.join(X7D, "x7_measure_percluster.npz") in RED and os.path.join(X7D, "x7_analysis_results.json") in RED, "set lacks npz or analysis json"
os.environ["KLC1_REDIRECT"] = json.dumps(RED)
if arg("--trace"): os.environ["KLC1_TRACE"] = os.path.abspath(arg("--trace"))
T3 = open(os.path.join(ZN1D, "zn1_grade.py")).read()
def _s(a, b, n=1):
    global T3
    assert T3.count(a) == n, a
    T3 = T3.replace(a, b)
# RTG13's substitutions, verbatim (location pin, ZN4's grading-path substitutions, gas as text, nice 17)
_s('HERE = os.path.dirname(os.path.abspath(__file__)); RB = os.path.dirname(HERE)', f'HERE = os.path.dirname(os.path.abspath(__file__)); RB = {RB6!r}')
_s("""_d = open({os.path.join(MA1, 'ma1_def.py')!r}).read() + open({os.path.join(HERE, 'zn1_def.py')!r}).read()""", """_d = open({os.path.join(MA1, 'ma1_def.py')!r}).read() + open({os.path.join(RB, 'ZN1_zooms_to_z0', 'zn1_def.py')!r}).read() + open({os.path.join(RB, 'ZN3_native_shape_at_1e15', 'zn3_def.py')!r}).read()""")
_s('open(os.path.join(HERE, "zn1_boot_tail.py")).read()', 'open(os.path.join(RB, "ZN1_zooms_to_z0", "zn1_boot_tail.py")).read()')
_s('open(xf, "w").write(GAS if gas else "")', 'open(xf, "w").write(gas)')
_s('{int(gas)}', '{abs(hash(gas)) % 10 ** 8}')
_s('PYTHONHASHSEED="0",', 'PYTHONHASHSEED="0", PYTHONDONTWRITEBYTECODE="1", TMPDIR=os.environ["TMPDIR"],')
# KLC1's one change: the worker runs under the redirect shim
_s('["nice", "-n", "5", sys.executable, os.path.abspath(__file__), "--worker"]', f'["nice", "-n", "17", sys.executable, {SHIM!r}, os.path.abspath(__file__), "--worker"]')
K = T3.index('if __name__ == "__main__":\n    if "--k3" in sys.argv:')
exec(compile(T3[:K], os.path.join(ZN1D, "zn1_grade.py"), "exec"))
SH = os.path.join(ZN4D, "zn4_shapes.json"); GASB = GAS.replace("0.111", "0.005"); assert GASB != GAS
FEET2 = ("canonical", "alt")
def cellsf(R, foot):
    c = R["grader"][foot]["clusters"]["cells"]; O = {}
    for h in HH:
        m = R["M_outer"][f"{foot}|{h}"]; O[h] = {k: dict(v) for k, v in c[h].items()}
        for k, A_ in [("G-OUT-Mall", m["all"])] + [(f"G-OUT-M{t + 1}", m["terc"][t]) for t in range(3)]:
            v = O[h][k]; s = v["s"] * A_ / v["meas"]; v.update(meas=A_, s=s, Z=(A_ - v["pred"]) / s)
    return O
CJ = os.path.join(HERE, "cache_jobs"); os.makedirs(CJ, exist_ok=True)
signal.signal(signal.SIGTERM, lambda *a: (_ for _ in ()).throw(KeyboardInterrupt()))
def job(fs):
    f = os.path.join(CJ, f"{LABEL}_{fs}.json")
    if os.path.exists(f): return json.load(open(f))
    hits = os.path.join(TMPD, f"hits_{LABEL}_{fs}.json"); os.environ["KLC1_HITS"] = hits
    try: R = run(fs, "fs", GASB, SH)
    except KeyboardInterrupt: sys.exit(75)
    H = json.load(open(hits)) if os.path.exists(hits) else {}
    O = dict(label=LABEL, set=(os.path.basename(os.path.abspath(SET)) if SET != "K1000_COMMITTED" else SET), gas="0.005", fs=fs, redirect_hits={os.path.relpath(k, REPO): v for k, v in H.items()},
             cells={ft: cellsf(R, ft) for ft in FEET2}, xcop={ft: {k: R["footings"][ft][k] for k in ("mean", "rms")} for ft in FEET2})
    json.dump(O, open(f + ".tmp", "w"), default=float); os.replace(f + ".tmp", f); return O
if __name__ == "__main__":
    for fs in FSL:
        t0 = time.time(); O = job(fs)
        for ft in FEET2:
            c = O["cells"][ft]; print(LABEL, fs, ft, " ".join(f"{h} M3 {c[h]['G-OUT-M3']['Z']:+.3f} (A {c[h]['G-OUT-M3']['meas']:.4f} pred {c[h]['G-OUT-M3']['pred']:.4f} s {c[h]['G-OUT-M3']['s']:.4f})" for h in HH), f"redirect hits {O['redirect_hits']}", f"[{time.time() - t0:.0f} s]", flush=True)
