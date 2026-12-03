#!/usr/bin/env python3
"""OSK1 step 2 (FROZEN_CRITERIA.md, 518643e0df, section 3): the outer cluster shear (G13a) with m frozen from step 1.
A copy of RTG13's driver (closure_2026_12_03/RTG13_red_team_cluster_shear/rtg13_grade.py): ZN4's own grader text (ZN1's
zn1_grade.py with ZN4's substitutions, zn4_shapes.json), BASE gas (+0.005 dex), unedited in its physics. One substitution
more: osk1_zn_wrap.py is appended after zn3_def.py in the worker's _d string (transfer TB, R_3 = 0.0728 r_ta); m rides in
the environment (OSK1_M). One job at a time, nice 17, one thread. Reads osk1_fit.json for m-hat and its 1 sigma ends.
    nice -n 17 python3 -I -B osk1_clusters.py   -> osk1_clusters.json / .out
kappa = 1/2 and 5.41 FITTED; footings never pooled (each footing's m is read on its own cells); adopts nothing."""
import json, os, signal, sys
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE)); RB6 = os.path.join(REPO, "rebuild_2026_10_22")
ZN1D = os.path.join(RB6, "ZN1_zooms_to_z0"); ZN4D = os.path.join(RB6, "ZN4_cluster_resolution")
RTG = os.path.join(REPO, "closure_2026_12_03", "RTG13_red_team_cluster_shear")
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"; sys.dont_write_bytecode = True
os.environ["TMPDIR"] = os.path.join(HERE, "tmp"); os.makedirs(os.environ["TMPDIR"], exist_ok=True)
import tempfile; tempfile.tempdir = os.environ["TMPDIR"]
WRAP = os.path.join(HERE, "osk1_zn_wrap.py")
T3 = open(os.path.join(ZN1D, "zn1_grade.py")).read()
def _s(a, b, n=1):
    global T3
    assert T3.count(a) == n, a
    T3 = T3.replace(a, b)
# RTG13's substitutions, verbatim
_s('HERE = os.path.dirname(os.path.abspath(__file__)); RB = os.path.dirname(HERE)', f'HERE = os.path.dirname(os.path.abspath(__file__)); RB = {RB6!r}')
_s("""_d = open({os.path.join(MA1, 'ma1_def.py')!r}).read() + open({os.path.join(HERE, 'zn1_def.py')!r}).read()""", """_d = open({os.path.join(MA1, 'ma1_def.py')!r}).read() + open({os.path.join(RB, 'ZN1_zooms_to_z0', 'zn1_def.py')!r}).read() + open({os.path.join(RB, 'ZN3_native_shape_at_1e15', 'zn3_def.py')!r}).read()""")
_s('open(os.path.join(HERE, "zn1_boot_tail.py")).read()', 'open(os.path.join(RB, "ZN1_zooms_to_z0", "zn1_boot_tail.py")).read()')
_s('open(xf, "w").write(GAS if gas else "")', 'open(xf, "w").write(gas)')
_s('{int(gas)}', '{abs(hash(gas)) % 10 ** 8}')
_s('["nice", "-n", "5", sys.executable', '["nice", "-n", "17", sys.executable')
_s('PYTHONHASHSEED="0",', 'PYTHONHASHSEED="0", PYTHONDONTWRITEBYTECODE="1", TMPDIR=os.environ["TMPDIR"],')
# OSK1's one substitution: the TB wrapper appended after zn3_def.py
_s("""open({os.path.join(RB, 'ZN3_native_shape_at_1e15', 'zn3_def.py')!r}).read()\n""",
   """open({os.path.join(RB, 'ZN3_native_shape_at_1e15', 'zn3_def.py')!r}).read() + open(""" + repr(WRAP) + """).read()\n""")
K = T3.index('if __name__ == "__main__":\n    if "--k3" in sys.argv:')
exec(compile(T3[:K], os.path.abspath(__file__), "exec"))
SH = os.path.join(ZN4D, "zn4_shapes.json")
GASB = GAS.replace("0.111", "0.005"); assert GASB != GAS
FEET2 = ("canonical", "alt")
def cellsf(R, foot):
    c = R["grader"][foot]["clusters"]["cells"]; O = {}
    for h in HH:
        m = R["M_outer"][f"{foot}|{h}"]; O[h] = {k: dict(v) for k, v in c[h].items()}
        for k, A in [("G-OUT-Mall", m["all"])] + [(f"G-OUT-M{t + 1}", m["terc"][t]) for t in range(3)]:
            v = O[h][k]; s = v["s"] * A / v["meas"]; v.update(meas=A, s=s, Z=(A - v["pred"]) / s)
    return O
CJ = os.path.join(HERE, "cache_clusters"); os.makedirs(CJ, exist_ok=True)
signal.signal(signal.SIGTERM, lambda *a: (_ for _ in ()).throw(KeyboardInterrupt()))
def job(m, fs):
    f = os.path.join(CJ, f"m{m:.6f}_{fs}.json")
    if os.path.exists(f): return json.load(open(f))
    os.environ["OSK1_M"] = repr(float(m))
    try: R = run(fs, "fs", GASB, SH)
    except KeyboardInterrupt: sys.exit(75)
    O = dict(m=m, fs=fs, cells={ft: cellsf(R, ft) for ft in FEET2})
    json.dump(O, open(f + ".tmp", "w"), default=float); os.replace(f + ".tmp", f); return O

if __name__ == "__main__":
    import time
    OUT = []
    def Pp(s=""): OUT.append(s); print(s, flush=True)
    FJ = json.load(open(os.path.join(HERE, "osk1_fit.json"))); FS = ("0.034", "0.0615")
    RES = dict(lane="OSK1", step="2 clusters (G13a), TB", criteria="518643e0df", checks={}, runs={}, words={})
    # KA3: m = 1 through the wrapper reproduces ZN4's committed Z (RTG13's BASE cache equals ZN4's committed cells)
    ka3 = 0.0
    for fs in FS:
        O = job(1.0, fs); B = json.load(open(os.path.join(RTG, "cache_jobs", f"BASE_{fs}.json")))
        for ft in FEET2:
            for h in HH:
                for k, v in B["cells"][ft][h].items():
                    ka3 = max(ka3, abs(O["cells"][ft][h][k]["Z"] - v["Z"]), abs(O["cells"][ft][h][k]["pred"] - v["pred"]))
    RES["checks"]["KA3_max_abs"] = ka3; RES["checks"]["KA3_pass"] = bool(ka3 <= 1e-9)
    Pp(f"KA3 m = 1 through the wrapper vs RTG13's BASE cells (= ZN4's committed): max |d| {ka3:.1e} -> {'PASS' if ka3 <= 1e-9 else 'FAIL'}")
    # bite and the linear second route need m = 2
    bite = 0.0
    for fs in FS:
        a, b = job(1.0, fs), job(2.0, fs)
        for ft in FEET2:
            for h in HH:
                bite = max(bite, abs(b["cells"][ft][h]["G-OUT-M3"]["pred"] / a["cells"][ft][h]["G-OUT-M3"]["pred"] - 1))
    RES["checks"]["bite_rel_pred_m2"] = bite; RES["checks"]["bite_pass"] = bool(bite > 0.02)
    Pp(f"Bite: m = 2 moves G-OUT-M3's pred by up to {100 * bite:.1f} % -> {'PASS' if bite > 0.02 else 'FAIL'}")
    if not (RES["checks"]["KA3_pass"] and RES["checks"]["bite_pass"]):
        Pp("A known answer or the bite failed: NO VERDICT."); RES["words"] = {"canonical": "NO VERDICT", "alt": "NO VERDICT"}
    else:
        for ft in FEET2:
            fit = FJ["fit"][f"B|{ft}"]; ms = [("m-hat", fit["m_hat"])] + [(nm, fit[k]) for nm, k in (("1 sigma low", "m_lo"), ("1 sigma high", "m_hi")) if fit.get(k)]   # TB fit's m (DEPARTURES D2)
            rows = {}
            for nm, m in ms:
                cell = {}
                for fs in FS:
                    O = job(float(m), fs); c = O["cells"][ft]; a, b = job(1.0, fs)["cells"][ft], job(2.0, fs)["cells"][ft]
                    lin = {h: a[h]["G-OUT-M3"]["pred"] + (m - 1.0) * (b[h]["G-OUT-M3"]["pred"] - a[h]["G-OUT-M3"]["pred"]) for h in HH}
                    lin_rel = max(abs(lin[h] / c[h]["G-OUT-M3"]["pred"] - 1) for h in HH)
                    zz = {h: c[h]["G-OUT-M3"]["Z"] for h in HH}
                    ok = all(-2 <= zz[h] <= 2 for h in HH); over = all(zz[h] < -2 for h in HH)
                    cell[fs] = dict(Z=zz, pred={h: c[h]["G-OUT-M3"]["pred"] for h in HH}, meas={h: c[h]["G-OUT-M3"]["meas"] for h in HH}, within=ok, over=over,
                                    linear_second_route_rel=lin_rel, info={h: {k: round(v["Z"], 3) for k, v in c[h].items()} for h in HH})
                    Pp(f"[{ft}] {nm} m = {m:.4f}, f* {fs}: G-OUT-M3 Z h0.672 {zz['h0672']:+.3f}, h0.686 {zz['h0686']:+.3f} (pred {c['h0672']['G-OUT-M3']['pred']:.4f} / {c['h0686']['G-OUT-M3']['pred']:.4f}, "
                       f"meas {c['h0672']['G-OUT-M3']['meas']:.4f}); linear route rel {lin_rel:.1e}")
                n_ok = sum(cell[fs]["within"] for fs in FS); n_over = sum(cell[fs]["over"] for fs in FS)
                w = "REPAIRED" if n_ok == 2 else ("F*-DEPENDENT" if n_ok == 1 else ("OVERSHOOTS" if n_over == 2 else "NOT REPAIRED"))
                rows[nm] = dict(m=m, cells=cell, word=w)
            RES["runs"][ft] = rows; RES["words"][ft] = rows["m-hat"]["word"]
            Pp(f"WORD G13a with H_m (TB) [{ft}] at m-hat {rows['m-hat']['m']:.4f}: {rows['m-hat']['word']}" + "".join(f"; at {nm} ({r['m']:.4f}): {r['word']}" for nm, r in rows.items() if nm != "m-hat"))
            Pp(f"  TA [{ft}]: clusters keep the reference (rule 6's scope), Z unchanged from RTG13's base: NOT REPAIRED")
    json.dump(RES, open(os.path.join(HERE, "osk1_clusters.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "osk1_clusters.out"), "w").write("\n".join(OUT) + "\n")
