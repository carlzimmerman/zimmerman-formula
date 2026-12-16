#!/usr/bin/env python3
"""G13A_LEGACY_RAWGAS grade driver (FROZEN_CRITERIA.md): ZN1's zn1_grade.py text with ZN4's
substitutions and zn4_shapes.json, driven as KLC1 drives it (worker under klc1_shim.py
redirecting the shear-profile files to KLC1's set_LEGACY) and as RAW13b drives it (gas template
10**0.111 replaced by per-tercile F; RAW13_SLOPE env = s). No file edited; patches in memory.
    python3 grade.py JOBS.json      # [{"tag","F":[F1,F2,F3],"s":...,"fs":"0.034"}]
kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import json, os, signal, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
RB6 = os.path.join(REPO, "rebuild_2026_10_22")
ZN1D = os.path.join(RB6, "ZN1_zooms_to_z0"); ZN4D = os.path.join(RB6, "ZN4_cluster_resolution")
X7D = os.path.join(RB6, "X7_cluster_core_significance"); X2D = os.path.join(RB6, "X2_cluster_outskirts")
SHIM = os.path.join(REPO, "closure_2026_12_09", "KLC1_kids_legacy_cluster_outer_shear_g13a", "klc1_shim.py")
SET = os.path.join(REPO, "closure_2026_12_09", "KLC1_kids_legacy_cluster_outer_shear_g13a", "set_LEGACY")
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[v] = "1"
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"; sys.dont_write_bytecode = True
TMPD = os.path.join(HERE, "tmp"); os.environ["TMPDIR"] = TMPD; os.makedirs(TMPD, exist_ok=True)
import tempfile; tempfile.tempdir = TMPD

RED = {}
for real, nm in ((os.path.join(X7D, "x7_measure_percluster.npz"), "x7_measure_percluster.npz"),
                 (os.path.join(X7D, "x7_analysis_results.json"), "x7_analysis_results.json"),
                 (os.path.join(X2D, "x2_replay_percluster.npz"), "x2_replay_percluster.npz")):
    if os.path.exists(os.path.join(SET, nm)):
        RED[real] = os.path.join(SET, nm)
assert os.path.join(X7D, "x7_measure_percluster.npz") in RED and os.path.join(X7D, "x7_analysis_results.json") in RED
os.environ["KLC1_REDIRECT"] = json.dumps(RED)

T3 = open(os.path.join(ZN1D, "zn1_grade.py")).read()
def _s(a, b, n=1):
    global T3
    assert T3.count(a) == n, a
    T3 = T3.replace(a, b)
_s('HERE = os.path.dirname(os.path.abspath(__file__)); RB = os.path.dirname(HERE)', f'HERE = os.path.dirname(os.path.abspath(__file__)); RB = {RB6!r}')
_s("""_d = open({os.path.join(MA1, 'ma1_def.py')!r}).read() + open({os.path.join(HERE, 'zn1_def.py')!r}).read()""", """_d = open({os.path.join(MA1, 'ma1_def.py')!r}).read() + open({os.path.join(RB, 'ZN1_zooms_to_z0', 'zn1_def.py')!r}).read() + open({os.path.join(RB, 'ZN3_native_shape_at_1e15', 'zn3_def.py')!r}).read()""")
_s('open(os.path.join(HERE, "zn1_boot_tail.py")).read()', 'open(os.path.join(RB, "ZN1_zooms_to_z0", "zn1_boot_tail.py")).read()')
_s('open(xf, "w").write(GAS if gas else "")', 'open(xf, "w").write(gas)')
_s('{int(gas)}', '{abs(hash(gas)) % 10 ** 8}')
_s('PYTHONHASHSEED="0",', 'PYTHONHASHSEED="0", PYTHONDONTWRITEBYTECODE="1", TMPDIR=os.environ["TMPDIR"],')
_s('["nice", "-n", "5", sys.executable, os.path.abspath(__file__), "--worker"]', f'["nice", "-n", "17", sys.executable, {SHIM!r}, os.path.abspath(__file__), "--worker"]')
_s('X73_SLOPE=SLOPE,', 'X73_SLOPE=os.environ.get("RAW13_SLOPE", SLOPE),')
K = T3.index('if __name__ == "__main__":\n    if "--k3" in sys.argv:')
exec(compile(T3[:K], os.path.join(ZN1D, "zn1_grade.py"), "exec"))
SH = os.path.join(ZN4D, "zn4_shapes.json")

def gasfile(F):
    g = GAS.replace("*%r;\\' % (10 ** 0.111)", "*(%r, %r, %r)[int(T3M[i])];\\' % " + repr(tuple(float(x) for x in F)))
    assert g != GAS, "gas template did not change"
    return g

FEET2 = ("canonical", "alt")
def cellsf(R, foot):
    c = R["grader"][foot]["clusters"]["cells"]; O = {}
    for h in HH:
        m = R["M_outer"][f"{foot}|{h}"]; O[h] = {k: dict(v) for k, v in c[h].items()}
        for k, A_ in [("G-OUT-Mall", m["all"])] + [(f"G-OUT-M{t + 1}", m["terc"][t]) for t in range(3)]:
            v = O[h][k]; s = v["s"] * A_ / v["meas"]; v.update(meas=A_, s=s, Z=(A_ - v["pred"]) / s)
    return O

CJ = os.path.join(HERE, "cache_grade"); os.makedirs(CJ, exist_ok=True)
signal.signal(signal.SIGTERM, lambda *a: (_ for _ in ()).throw(KeyboardInterrupt()))
def job(J):
    f = os.path.join(CJ, f"{J['tag']}_{J['fs']}.json")
    if os.path.exists(f): return json.load(open(f))
    os.environ["RAW13_SLOPE"] = repr(float(J["s"]))
    os.environ["KLC1_REDIRECT"] = "{}" if J.get("k1000") else json.dumps(RED)
    hits = os.path.join(TMPD, f"hits_{J['tag']}_{J['fs']}.json"); os.environ["KLC1_HITS"] = hits
    try: R = run(J["fs"], "fs", gasfile(J["F"]), SH)
    except KeyboardInterrupt: sys.exit(75)
    H = json.load(open(hits)) if os.path.exists(hits) else {}
    O = dict(job=J, redirect_hits={os.path.relpath(k, REPO): v for k, v in H.items()},
             cells={ft: cellsf(R, ft) for ft in FEET2},
             xcop={ft: {k: R["footings"][ft][k] for k in ("mean", "rms")} for ft in FEET2})
    json.dump(O, open(f + ".tmp", "w"), default=float); os.replace(f + ".tmp", f); return O

if __name__ == "__main__":
    for J in json.load(open(sys.argv[1])):
        t0 = time.time(); O = job(J)
        for ft in FEET2:
            c = O["cells"][ft]
            print(J["tag"], J["fs"], ft,
                  " ".join(f"{h} M3 {c[h]['G-OUT-M3']['Z']:+.3f} (A {c[h]['G-OUT-M3']['meas']:.4f} pred {c[h]['G-OUT-M3']['pred']:.4f} s {c[h]['G-OUT-M3']['s']:.4f})" for h in HH),
                  f"[{time.time() - t0:.0f} s]", flush=True)
