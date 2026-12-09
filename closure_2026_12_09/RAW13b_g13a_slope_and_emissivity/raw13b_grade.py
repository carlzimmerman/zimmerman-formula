#!/usr/bin/env python3
"""RAW13b grade driver: RAW13's raw13_grade.py unchanged except its cache and temp folders (now this lane's).
RAW13 docstring: RAW13 grade driver (RAW13 FROZEN_CRITERIA.md section 4): ZN4's own grader text (ZN1's zn1_grade.py with ZN4's
substitutions and zn4_shapes.json), driven as RTG13 drives it, with three in-memory substitutions and no file edited:
  (1) the gas line  Mg500 = cl["Mgas500"]*qd**2.5  ->  * (F1, F2, F3)[catalogue tercile of cluster i]  (X30's own T3M);
  (2) X73_SLOPE = s (the outer gas slope);
  (3) symmetry row: X-COP's gas (its Mg500 and the baryon mass in its rows) x XF, from env RAW13_XF (default 1).
Both footings are read side by side from each run (never pooled). Temporary work dirs live in ./tmp.
    python3 raw13b_grade.py JOBS.json      # list of {"tag", "F": [F1, F2, F3], "s", "XF", "fs"}; cached per tag
kappa = 1/2 and 5.41 FITTED; adopts nothing."""
import json, os, signal, sys
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE)); RB6 = os.path.join(REPO, "rebuild_2026_10_22")
ZN1D = os.path.join(RB6, "ZN1_zooms_to_z0"); ZN4D = os.path.join(RB6, "ZN4_cluster_resolution")
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"; sys.dont_write_bytecode = True
os.environ["TMPDIR"] = os.path.join(HERE, "tmp", "grade"); os.makedirs(os.environ["TMPDIR"], exist_ok=True)
import tempfile; tempfile.tempdir = os.environ["TMPDIR"]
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
_s('["nice", "-n", "5", sys.executable', '["nice", "-n", "17", sys.executable')
_s('PYTHONHASHSEED="0",', 'PYTHONHASHSEED="0", PYTHONDONTWRITEBYTECODE="1", TMPDIR=os.environ["TMPDIR"],')
_s('X73_SLOPE=SLOPE,', 'X73_SLOPE=os.environ.get("RAW13_SLOPE", SLOPE),')
# (3) X-COP gas factor, inside the worker's _T1 patch (text in memory only)
_s("""    PATCH = r'''
""", """    PATCH = r'''
_XF = float(os.environ.get("RAW13_XF", "1"))
_a = 'Mg500=_S["li"](_g["RADIUS"] * _rg, _g["MGAS"], _r5))'; assert _T1.count(_a) == 1; _T1 = _T1.replace(_a, 'Mg500=_XF * _S["li"](_g["RADIUS"] * _rg, _g["MGAS"], _r5))')
_a = 'for x, r, mh, mb in c["rows"]:'; assert _T1.count(_a) == 1; _T1 = _T1.replace(_a, 'for x, r, mh, mb in [(_q[0], _q[1], _q[2], _q[3] * _XF) for _q in c["rows"]]:')
""")
K = T3.index('if __name__ == "__main__":\n    if "--k3" in sys.argv:')
exec(compile(T3[:K], os.path.abspath(__file__), "exec"))
SH = os.path.join(ZN4D, "zn4_shapes.json")
_G0 = 'Mg500 = cl["Mgas500"]*qd**2.5;'
def gasfile(F):
    # the X30 prep line inside codeX; T3M is X30's own catalogue-MGAS500 tercile index of cluster i (0, 1, 2)
    g = GAS.replace("*%r;\\' % (10 ** 0.111)", "*(%r, %r, %r)[int(T3M[i])];\\' % " + repr(tuple(float(x) for x in F)))
    assert g != GAS, "gas template did not change"; return g
FEET2 = ("canonical", "alt")
def cellsf(R, foot):
    c = R["grader"][foot]["clusters"]["cells"]; O = {}
    for h in HH:
        m = R["M_outer"][f"{foot}|{h}"]; O[h] = {k: dict(v) for k, v in c[h].items()}
        for k, A in [("G-OUT-Mall", m["all"])] + [(f"G-OUT-M{t + 1}", m["terc"][t]) for t in range(3)]:
            v = O[h][k]; s = v["s"] * A / v["meas"]; v.update(meas=A, s=s, Z=(A - v["pred"]) / s)
    return O
CJ = os.path.join(HERE, "cache_grade"); os.makedirs(CJ, exist_ok=True)
signal.signal(signal.SIGTERM, lambda *a: (_ for _ in ()).throw(KeyboardInterrupt()))
def job(J):
    f = os.path.join(CJ, f"{J['tag']}_{J['fs']}.json")
    if os.path.exists(f): return json.load(open(f))
    os.environ["RAW13_SLOPE"] = repr(float(J["s"])); os.environ["RAW13_XF"] = repr(float(J.get("XF", 1.0)))
    try: R = run(J["fs"], "fs", gasfile(J["F"]), SH)
    except KeyboardInterrupt: sys.exit(75)
    O = dict(job=J, cells={ft: cellsf(R, ft) for ft in FEET2}, xcop={ft: {k: R["footings"][ft][k] for k in ("mean", "rms")} for ft in FEET2})
    json.dump(O, open(f + ".tmp", "w"), default=float); os.replace(f + ".tmp", f); return O
if __name__ == "__main__":
    import time
    for J in json.load(open(sys.argv[1])):
        t0 = time.time(); O = job(J)
        for ft in FEET2:
            c = O["cells"][ft]; print(J["tag"], J["fs"], ft, " ".join(f"{h} M3 {c[h]['G-OUT-M3']['Z']:+.3f} (A {c[h]['G-OUT-M3']['meas']:.4f} pred {c[h]['G-OUT-M3']['pred']:.4f} s {c[h]['G-OUT-M3']['s']:.4f})" for h in HH), f"X-COP {O['xcop'][ft]['mean']:+.3f} {O['xcop'][ft]['rms']:.3f}", f"[{time.time() - t0:.0f} s]", flush=True)
