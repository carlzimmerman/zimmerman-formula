#!/usr/bin/env python3
"""CAG3 KiDS driver, SHP20's driver (shp20_grade.py) with CAG3's rules file in place of SHP20's. Original docstring: SHP20 driver: ZN4's grader text (ZN1's zn1_grade.py with M3A1's patches, gas +0.005), exactly as OTA1 drives it, with a
wrapper on zn1_fn that (a) records a per-cluster diagnosis of form B's outer profile and (b) applies a frozen candidate
change of the cold share's radial SHAPE beyond the fair-share R200c (CANDIDATES_FROZEN.md). Other lanes' files are read only;
outputs only in this folder. Serial, one thread, nice 19; SIGTERM exits 75.
    python3 shp20_grade.py JOB [JOB ...]      JOB = NAME_FS, e.g. BASE_0.034, DIAG_0.034, C1_0.0615
kappa = 1/2 and X = 5.41 FITTED; cold dark energy, never a particle; not theory closed."""
import json, os, signal, sys
HERE8 = os.path.dirname(os.path.abspath(__file__)); RB8 = os.path.join(os.path.dirname(os.path.dirname(HERE8)), "rebuild_2026_10_22")
ZN1D = os.path.join(RB8, "ZN1_zooms_to_z0"); ZN4D = os.path.join(RB8, "ZN4_cluster_resolution"); T3 = open(os.path.join(ZN1D, "zn1_grade.py")).read()
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
def _s(a, b, n=1):
    global T3
    assert T3.count(a) == n, a
    T3 = T3.replace(a, b)
# location (as OTA1)
_s('HERE = os.path.dirname(os.path.abspath(__file__)); RB = os.path.dirname(HERE)', f'HERE = os.path.dirname(os.path.abspath(__file__)); RB = {RB8!r}')
# M3A1's patches, verbatim (as OTA1)
_s("""_d = open({os.path.join(MA1, 'ma1_def.py')!r}).read() + open({os.path.join(HERE, 'zn1_def.py')!r}).read()""", """_d = open({os.path.join(MA1, 'ma1_def.py')!r}).read() + open({os.path.join(RB, 'ZN1_zooms_to_z0', 'zn1_def.py')!r}).read() + open({os.path.join(RB, 'ZN3_native_shape_at_1e15', 'zn3_def.py')!r}).read()""")
_s('open(os.path.join(HERE, "zn1_boot_tail.py")).read()', 'open(os.path.join(RB, "ZN1_zooms_to_z0", "zn1_boot_tail.py")).read()')
_s('open(xf, "w").write(GAS if gas else "")', 'open(xf, "w").write(gas)')
_s('{int(gas)}', '{abs(hash(gas)) % 10 ** 8}')
_s('["nice", "-n", "5", sys.executable', '["nice", "-n", "19", sys.executable')
# SHP20: carry the wrapper's per-cluster log out through the record's own output dict
_s('_OUT["M_outer"] = {f"{f_}|{h_}"', '_OUT["shp20"] = globals().get("CAG_STAT", [])\\n_OUT["M_outer"] = {f"{f_}|{h_}"')
K = T3.index('if __name__ == "__main__":\n    if "--k3" in sys.argv:')
exec(compile(T3[:K], os.path.abspath(__file__), "exec"))
SH = os.path.join(ZN4D, "zn4_shapes.json"); G5 = GAS.replace("0.111", "0.005"); assert G5 != GAS

SHP_CODE = open(os.path.join(HERE8, "cag3_rules.py")).read()
def xfile(cfg):
    code = f"CAG_CFG = {cfg!r}\n" + SHP_CODE
    x = "sub('def grade_clusters(foot, rule=True, tag=\"A_c2b_refit\"):', " + repr(code) + " + 'def grade_clusters(foot, rule=True, tag=\"A_c2b_refit\"):')\n"
    return G5 + x
CFG = {"BASE": {"mode": "off"}, **{k: {"mode": k} for k in ("K1", "K2", "K3", "K4", "K5")}, **{k + "MUT": {"mode": k, "mut": True} for k in ("K1", "K2", "K3", "K4", "K5")}}
FEET2 = ("canonical", "alt")
def cellsf(R, foot):
    c = R["grader"][foot]["clusters"]["cells"]; O = {}
    for h in HH:
        m = R["M_outer"][f"{foot}|{h}"]; O[h] = {k: dict(v) for k, v in c[h].items()}
        for k, A in [("G-OUT-Mall", m["all"])] + [(f"G-OUT-M{t + 1}", m["terc"][t]) for t in range(3)]:
            v = O[h][k]; s = v["s"] * A / v["meas"]; v.update(meas=A, s=s, Z=(A - v["pred"]) / s)
    return O
CJ = os.path.join(HERE8, "cache_jobs"); os.makedirs(CJ, exist_ok=True)
signal.signal(signal.SIGTERM, lambda *a: (_ for _ in ()).throw(KeyboardInterrupt()))
def job(name, fs):
    f = os.path.join(CJ, f"{name}_{fs}.json")
    if os.path.exists(f): return json.load(open(f))
    try: R = run(fs, "fs", xfile(CFG[name]), SH)
    except KeyboardInterrupt: sys.exit(75)
    O = dict(cfg=CFG[name], fs=fs, cells={ft: cellsf(R, ft) for ft in FEET2}, xcop={ft: {k: R["footings"][ft][k] for k in ("mean", "rms")} for ft in FEET2},
             groups={ft: R["grader"][ft]["groups"] for ft in FEET2}, sparc={ft: R["grader"][ft]["sparc"] for ft in FEET2}, zn1=R["zn1"], shp20=R.get("shp20", []))
    json.dump(O, open(f + ".tmp", "w"), default=float); os.replace(f + ".tmp", f); return O
if __name__ == "__main__":
    for j in sys.argv[1:]:
        n, fs = j.rsplit("_", 1); O = job(n, fs)
        for ft in FEET2:
            c = O["cells"][ft]; print(j, ft, " ".join(f"{h} M3 {c[h]['G-OUT-M3']['Z']:+.3f} M2 {c[h]['G-OUT-M2']['Z']:+.3f} Mall {c[h]['G-OUT-Mall']['Z']:+.3f} T2 {c[h]['G-MID-T2']['Z']:+.3f} T3 {c[h]['G-MID-T3']['Z']:+.3f}" for h in HH), f"X-COP {O['xcop'][ft]['mean']:+.3f} {O['xcop'][ft]['rms']:.3f}", flush=True)
