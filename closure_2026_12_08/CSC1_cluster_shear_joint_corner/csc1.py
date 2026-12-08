#!/usr/bin/env python3
"""CSC1 (CSC1_CRITERIA.md): G13a's justified corners, applied jointly through ZN4's own grader.
ZN1's zn1_grade.py text with ZN4's substitutions (as RTG13 drives it), M3A1's per-cluster dump hook (extended to both
footings) and factor-file route, LFX1's LCDM injection (extracted read-only), one job at a time, nice 15, one thread.
Data side recomputed per cluster in M3A1's estimator from X7's committed npz and M3A1's extended randoms.
    python3 csc1.py           # every job (cached in cache_jobs/), then the report
    python3 csc1.py report    # report from the cache only
kappa = 1/2 and 5.41 FITTED; footings never pooled; changes no gate word; adopts nothing."""
import hashlib, json, math, os, re, signal, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE)); RB6 = os.path.join(REPO, "rebuild_2026_10_22")
ZN1D = os.path.join(RB6, "ZN1_zooms_to_z0"); ZN4D = os.path.join(RB6, "ZN4_cluster_resolution"); M3D = os.path.join(RB6, "M3A1_outer_key_audit")
RTG = os.path.join(REPO, "closure_2026_12_03", "RTG13_red_team_cluster_shear"); LFX = os.path.join(REPO, "closure_2026_12_08", "LFX1_like_for_like_fail_ledger")
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"; sys.dont_write_bytecode = True
os.environ["TMPDIR"] = os.path.join(HERE, "tmp"); os.makedirs(os.environ["TMPDIR"], exist_ok=True)
import tempfile; tempfile.tempdir = os.environ["TMPDIR"]
import numpy as np
from scipy.stats import norm, chi2
OUT = []
def P(s=""): print(s, flush=True); OUT.append(s)
rel = lambda p: os.path.relpath(p, REPO)

# ------------------------------------------------------------------ pins (section 8)
PINS = {os.path.join(ZN1D, "zn1_grade.py"): "29bec3863a2476b3", os.path.join(ZN4D, "zn4_shapes.json"): "3f979d4fe532998e",
        os.path.join(ZN4D, "zn4_results.json"): "b2e35807019d25e2", os.path.join(M3D, "m3a1_grade.py"): "946ab4b8127652c2",
        os.path.join(M3D, "m3a1_results.json"): "bc464ba6dfb5d27c", os.path.join(M3D, "m3a1_factor_C1a_M3.json"): "26c6e3e454ec1003",
        os.path.join(M3D, "m3a1_factor_C2a_plus.json"): "0198dd2040644e06", os.path.join(M3D, "m3a1_randoms.npz"): "43925a4a91c11fd2",
        os.path.join(RB6, "X7_cluster_core_significance", "x7_measure_percluster.npz"): "016dd7ccc967767c",
        os.path.join(RTG, "rtg13_carry.json"): "625b410215382b1b", os.path.join(LFX, "lfx1_g13a.py"): "b834e98d8be4a9dd",
        os.path.join(REPO, "real_research", "data", "lovisari2015_groups.tsv"): "8ebc476f489978cc"}
PINOK = {}
for p_, h_ in PINS.items():
    d_ = hashlib.sha256(open(p_, "rb").read()).hexdigest(); PINOK[rel(p_)] = d_.startswith(h_)
    if not d_.startswith(h_): raise SystemExit(f"NOT EVALUABLE: pin mismatch {rel(p_)} {d_[:16]} != {h_}")

# ------------------------------------------------------------------ ZN4's grader text, as RTG13 builds it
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
_s('["nice", "-n", "5", sys.executable', '["nice", "-n", "15", sys.executable')
_s('PYTHONHASHSEED="0",', 'PYTHONHASHSEED="0", PYTHONDONTWRITEBYTECODE="1", TMPDIR=os.environ["TMPDIR"],')
K = T3.index('if __name__ == "__main__":\n    if "--k3" in sys.argv:')
exec(compile(T3[:K], os.path.abspath(__file__), "exec"))
SH = os.path.join(ZN4D, "zn4_shapes.json")
GAS5 = GAS.replace("0.111", "0.005"); assert GAS5 != GAS

# ------------------------------------------------------------------ LFX1's LCDM injection, extracted read-only
LT = open(os.path.join(LFX, "lfx1_g13a.py")).read()
DEF = re.search(r"DEF = r'''(.*?)\n'''\n", LT, re.S).group(1) + "\n"
OLD_CALL = 'Mh = zn1_fn(foot, tag, pp, NX["CL"][int(i)]["z"])(RM)'
NEW_CALL = 'Mh = zn1_fn(foot, tag, dict(pp, _i=int(i), _hk=hk), NX["CL"][int(i)]["z"])(RM)'
GC = 'def grade_clusters(foot, rule=True, tag="A_c2b_refit"):'
assert LT.count(repr(OLD_CALL)[1:-1]) >= 1 or OLD_CALL in LT
def fgas_fit():
    rows = [l.split("\t") for l in open(os.path.join(REPO, "real_research", "data", "lovisari2015_groups.tsv")) if l.strip() and not l.startswith("#")]
    hd = rows[0]; rows = rows[1:]; iM, iG = hd.index("M500_1e13"), hd.index("Mgas500_1e12")
    x = np.array([math.log10(float(r[iG]) * 1e12) for r in rows]); y = np.array([math.log10(float(r[iM]) * 1e13) for r in rows])
    b, a = np.polyfit(x, y, 1); return [float(a), float(b)]
LCDM_CFG = dict(mode="lcdm", conc="D", hse=1.0, rt="2R200", mult=1.0, fgas=fgas_fit(), log="")

# ------------------------------------------------------------------ factor files (gas edge x R1 / C2a), written here
C1A = json.load(open(os.path.join(M3D, "m3a1_factor_C1a_M3.json"))); C2AP = json.load(open(os.path.join(M3D, "m3a1_factor_C2a_plus.json")))
FDIR = os.path.join(HERE, "factors"); os.makedirs(FDIR, exist_ok=True)
GS4SIG = 0.017
def ffile(name, fac):
    p = os.path.join(FDIR, f"csc1_factor_{name}.json")
    if not os.path.exists(p): json.dump(fac, open(p + ".tmp", "w"), indent=0); os.replace(p + ".tmp", p)
    return p
FAC = {"GASP": {k: 10 ** GS4SIG for k in C1A}, "C1A": dict(C1A), "GC1A": {k: v * 10 ** GS4SIG for k, v in C1A.items()},
       "GMC1A": {k: v * 10 ** -GS4SIG for k, v in C1A.items()}, "C2AP": dict(C2AP)}

def xfile(cfg, dump):
    x = GAS5
    if cfg.get("fac"):
        p = ffile(cfg["fac"], FAC[cfg["fac"]])
        x += f"""_x = '_g = \\'Mg500 = cl["Mgas500"]*qd**2.5*\\' + repr(10 ** 0.005) + \\';\\'\\nassert codeX.count(_g) == 1; codeX = codeX.replace(_g, \\'Mg500 = cl["Mgas500"]*qd**2.5*\\' + repr(10 ** 0.005) + \\'*M3F[cl["name"]];\\'); codeX = codeX.replace("PREP = {{}}\\\\n", "PREP = {{}}\\\\nimport json as _jj; M3F = _jj.load(open(%r))\\\\n", 1)\\n' % {p!r}
sub('NX = {{"__file__": X30SRC,', _x + 'NX = {{"__file__": X30SRC,')
"""
    mc = cfg.get("mc", 1.0)
    if mc != 1.0:
        x += f"""_x = '_g = \\'dmpc=np.radians(cl["off_deg"])\\'; assert codeX.count(_g) == 1; codeX = codeX.replace(_g, \\'dmpc=np.radians(cl["off_deg"]*{mc})\\')\\n'
sub('NX = {{"__file__": X30SRC,', _x + 'NX = {{"__file__": X30SRC,')
"""
    if cfg.get("lcdm"):
        x += f"sub({GC!r}, {(DEF % dict(cfg=LCDM_CFG))!r} + {GC!r})\nsub({OLD_CALL!r}, {NEW_CALL!r})\n"
    hook = f"""
if SHAPE["s"] == "S" and ETA_USE["v"] == ETA:
            import numpy as _n; CSCDUMP[(foot, hk)] = V.copy()
            _n.savez_compressed({dump!r}, **{{f"V_{{a}}_{{b}}": v_ for (a, b), v_ in CSCDUMP.items()}}, **{{f"vC_{{a}}_{{b}}": DC_[(a, b)] for (a, b) in CSCDUMP}}, **{{f"n_{{a}}_{{b}}": NX["MEAS"][(a, b)]["n"] for (a, b) in CSCDUMP}}, T3M=NX["T3M"])
"""
    x += "sub('cl = f\"{foot}|{hk}\"; o = M[cl]; vB = bsum(V);', " + repr(hook.strip("\n").replace("\n", "\n        ")) + " + '\\n        cl = f\"{foot}|{hk}\"; o = M[cl]; vB = bsum(V);')\n"
    x += "sub('def grade_clusters(foot, rule=True, tag=\"A_c2b_refit\"):', 'CSCDUMP = {}\\ndef grade_clusters(foot, rule=True, tag=\"A_c2b_refit\"):')\n"
    return x

FEET = ("canonical", "alt"); FS = ("0.034", "0.0615"); HH2 = ("h0672", "h0686"); KEY = "G-OUT-M3"
def cellsf(R, foot):
    c = R["grader"][foot]["clusters"]["cells"]; O = {}
    for h in HH2:
        m = R["M_outer"][f"{foot}|{h}"]; O[h] = {k: dict(v) for k, v in c[h].items()}
        for k, A in [("G-OUT-Mall", m["all"])] + [(f"G-OUT-M{t + 1}", m["terc"][t]) for t in range(3)]:
            v = O[h][k]; s = v["s"] * A / v["meas"]; v.update(meas=A, s=s, Z=(A - v["pred"]) / s)
    return O
JOBS = {"BASE": {}, "GASP": dict(fac="GASP"), "C1A": dict(fac="C1A"), "CS": dict(fac="GC1A"), "CG": dict(fac="GC1A", mc=0.0),
        "MUT": dict(fac="GMC1A", mc=2.0), "VC2A": dict(fac="C2AP", mc=0.0),
        "LB": dict(lcdm=True), "LS": dict(lcdm=True, fac="GC1A"), "LG": dict(lcdm=True, fac="GC1A", mc=0.0)}
CJ = os.path.join(HERE, "cache_jobs"); os.makedirs(CJ, exist_ok=True)
signal.signal(signal.SIGTERM, lambda *a: (_ for _ in ()).throw(KeyboardInterrupt()))
def job(name, fs, run_ok=True):
    f = os.path.join(CJ, f"{name}_{fs}.json"); dump = f[:-5] + "_dump.npz"
    if os.path.exists(f) and os.path.exists(dump): return json.load(open(f)), dict(np.load(dump))
    if not run_ok: return None, None
    try: R = run(fs, "fs", xfile(JOBS[name], dump), SH)
    except KeyboardInterrupt: sys.exit(75)
    O = dict(job=name, fs=fs, cfg=JOBS[name], cells={ft: {h: c[h][KEY] for h in HH2} for ft, c in ((ft, cellsf(R, ft)) for ft in FEET)},
             xcop={ft: {k: R["footings"][ft][k] for k in ("mean", "rms")} for ft in FEET})
    json.dump(O, open(f + ".tmp", "w"), default=float); os.replace(f + ".tmp", f); return O, dict(np.load(dump))

if __name__ == "__main__" and sys.argv[1:] != ["report"]:
    for name in JOBS:
        for fs in FS:
            if os.path.exists(os.path.join(CJ, f"{name}_{fs}.json")): continue
            t0 = time.time(); O, _ = job(name, fs)
            print(f"[job {name} f* {fs}] " + "; ".join(f"{ft} " + " ".join(f"{h} Z {O['cells'][ft][h]['Z']:+.4f}" for h in HH2) for ft in FEET) + f" [{time.time() - t0:.0f} s]", flush=True)
J = {}; DMP = {}
for name in JOBS:
    for fs in FS:
        O, D_ = job(name, fs, run_ok=False)
        if O is None: raise SystemExit(f"job {name} {fs} missing from cache_jobs/")
        J[(name, fs)] = O; DMP[(name, fs)] = D_

# ------------------------------------------------------------------ data side, M3A1's estimator
X = np.load(os.path.join(RB6, "X7_cluster_core_significance", "x7_measure_percluster.npz")); RR = np.load(os.path.join(M3D, "m3a1_randoms.npz"))
HI = {"h0672": 1, "h0686": 2}; HX = {"h0672": 0, "h0686": 1}; OB = [6, 7]
Mg = np.asarray(X["Mgas500"], float); T3 = np.digitize(Mg, np.quantile(Mg, [1 / 3, 2 / 3])); M3 = np.where(T3 == 2)[0]; zc = np.asarray(X["z"], float)
assert np.array_equal(np.asarray(RR["name"]), np.asarray(X["name"]))
GR = np.array([0.05, 0.1, 0.2, 0.3, 0.4, 0.5])          # M3A1 m3a1.out:57 (h-independent)
FH = np.array([1.021, 1.038, 1.089, 1.114, 1.149, 1.139]); FU = np.array([1.017, 1.031, 1.077, 1.098, 1.131, 1.12]); FD = np.array([1.025, 1.044, 1.101, 1.128, 1.168, 1.16])
def B0(h): i = HI[h]; return X["den"][:, i].sum(0) / X["den_r"][:, i].sum(0)
def nred(h, rand="F1", leak="P", boost="B0", nz=None, m=1.0):
    """per-cluster per-bin numerator in M3A1's estimator, with the row choices"""
    i = HI[h]; W = np.where(X["E"][:, i] < 1e8, 1 / X["E"][:, i] ** 2, 0); b0 = B0(h)
    B = {"B0": b0, "B1": np.ones_like(b0), "Bmir": 2 * b0 - 1}[boost]
    D0 = X["D"][:, i]; Dx = X["Draw"][:, i] - RR["Rt"][:, HX[h]]
    D = {"F1": D0, "EXT": Dx, "MIR": 2 * D0 - Dx}[rand]
    lP = X["leakP"][:, HX[h], 0]; lT = X["leakT"][:, HX[h], 0]
    L = {"P": lP, "T": lT, "MIR": 2 * lP - lT}[leak]
    n = W * B[None, :] * (D - L)
    if nz is not None: n = n * np.interp(zc, GR, nz)[:, None]
    return n * m
def AP(name, fs, foot, h, n):
    d = DMP[(name, fs)]; vC = d[f"vC_{foot}_{h}"][:, OB].sum(1); V = d[f"V_{foot}_{h}"][:, OB].sum(1)
    return float(n[M3][:, OB].sum() / vC[M3].sum()), float(V[M3].sum() / vC[M3].sum())
def ZJ(name, fs, foot, h): return J[(name, fs)]["cells"][foot][h]
M3R = json.load(open(os.path.join(M3D, "m3a1_results.json"))); ZT = M3R["Ztot"]; EFF = M3R["effects"]
ZN4 = json.load(open(os.path.join(ZN4D, "zn4_results.json")))["runs"]
def zr(z): return round(z, 6)
def word_cells(zc_, line=lambda z: zr(z) <= 2):
    """zc_[fs][h]; REACHES iff at some graded f*, both h cells on the line's side"""
    under = {f: all(line(zc_[f][h]) for h in HH2) for f in FS}; return ("REACHES THE LINE" if any(under.values()) else "STANDS"), under
CHK = []
def check(n, ok, t): CHK.append((n, bool(ok))); P(f"  {n} {'PASS' if ok else 'FAIL'}: {t}")

P("CSC1: G13a (ZN4's G-OUT-M3, 109 eRASS1 clusters, KiDS-1000 shear) at its justified corners, jointly through ZN4's grader")
P("kappa = 1/2 and 5.41 FITTED; footings never pooled; changes no gate word; adopts nothing. Pins: " + ("all match" if all(PINOK.values()) else "MISMATCH"))
P("Grader: " + rel(os.path.join(ZN1D, "zn1_grade.py")) + " with ZN4's substitutions (as RTG13), M3A1's dump hook (both footings), LFX1's LCDM injection (extracted)")

# ------------------------------------------------------------------ controls
P("\nCONTROLS")
k0a = max(abs(ZJ("BASE", f, "canonical", h)["Z"] - ZN4[f"f* {f}, gas +0.005"]["cells"][h][KEY]["Z"]) for f in FS for h in HH2)
check("K0a grader", k0a <= 1e-9, f"BASE vs ZN4 committed G-OUT-M3 " + ", ".join(f"{ZJ('BASE', f, 'canonical', h)['Z']:+.6f}" for f in FS for h in HH2) + f"; max |dZ| {k0a:.1e}")
k0s = 0.0
for nm in JOBS:
    for f in FS:
        for ft in FEET:
            for h in HH2:
                A_, p_ = AP(nm, f, ft, h, nred(h)); c = ZJ(nm, f, ft, h); k0s = max(k0s, abs(A_ - c["meas"]), abs(p_ - c["pred"]))
check("K0a dump sums", k0s <= 1e-6, f"own per-cluster sums reproduce every job's A and pred, both footings: max |d| {k0s:.1e}")
RC = json.load(open(os.path.join(RTG, "rtg13_carry.json")))["cells"]
want = {("canonical", "0.034|h0672"): 2.69, ("alt", "0.034|h0672"): 2.65, ("canonical", "0.0615|h0686"): 2.18, ("alt", "0.0615|h0686"): 2.15}
k0b = max(abs((RC[f"{ft}|{c}"]["A"] - RC[f"{ft}|{c}"]["pred"] - RC[f"{ft}|{c}"]["D_gen"]) / RC[f"{ft}|{c}"]["s"] - w) for (ft, c), w in want.items())
check("K0b RTG13 quadrature", k0b <= 0.005, "SHIFT generous " + ", ".join(f"{ft} {c} {(RC[f'{ft}|{c}']['A'] - RC[f'{ft}|{c}']['pred'] - RC[f'{ft}|{c}']['D_gen']) / RC[f'{ft}|{c}']['s']:+.3f}" for (ft, c) in want) + f"; max |d| vs +2.69 / +2.65 / +2.18 / +2.15 {k0b:.4f}")
k0c = 0.0
for f in FS:
    g = json.load(open(os.path.join(RTG, "cache_jobs", f"GASP_{f}.json")))["cells"]
    for ft in FEET:
        for h in HH2: k0c = max(k0c, abs(ZJ("GASP", f, ft, h)["Z"] - g[ft][h][KEY]["Z"]))
check("K0c factor route", k0c <= 1e-6, f"10^0.017 on every cluster vs RTG13's GASP job, both f*, both footings: max |dZ| {k0c:.1e}")
k0d = max(abs(ZJ("C1A", "0.034", "canonical", h)["Z"] - EFF["C1a"]["Z"][f"0.034|{h}"]) for h in HH2)
check("K0d R1 alone", k0d <= 1e-3, f"C1a_M3 factors: " + ", ".join(f"{ZJ('C1A', '0.034', 'canonical', h)['Z']:+.4f}" for h in HH2) + f" vs M3A1 +4.641 / +4.295; max |d| {k0d:.1e}")
def zdata(f, h, foot, n, scale_s, name="BASE"):
    A_, p_ = AP(name, f, foot, h, n); c = ZJ(name, f, foot, h); s = c["s"] * (A_ / c["meas"] if scale_s else 1.0); return (A_ - p_) / s
k0e = {}
for eid, kw, ss in (("C4d", dict(rand="EXT"), False), ("C4e", dict(leak="T"), False), ("C4a1", dict(boost="B1"), True), ("C4c", dict(nz=FH), True)):
    k0e[eid] = max(abs(zdata(f, h, "canonical", nred(h, **kw), ss) - EFF[eid]["Z"][f"{f}|{h}"]) for f in FS for h in HH2)
check("K0e data singles", all(k0e[e] <= 1e-6 for e in ("C4d", "C4e", "C4a1")) and k0e["C4c"] <= 0.02, "max |dZ| vs M3A1: " + ", ".join(f"{e} {v:.1e}" for e, v in k0e.items()) + " (C4c from the printed 3-decimal F table, line 0.02)")
LF = json.load(open(os.path.join(LFX, "lfx1_g13a.json"))) if os.path.exists(os.path.join(LFX, "lfx1_g13a.json")) else None
lref = {("0.034", "h0672"): -1.092, ("0.034", "h0686"): -1.302, ("0.0615", "h0672"): -1.092, ("0.0615", "h0686"): -1.301}
k0f = max(abs(ZJ("LB", f, "canonical", h)["Z"] - v) for (f, h), v in lref.items())
check("K0f LCDM base", k0f <= 1e-3, "LB canonical " + ", ".join(f"{ZJ('LB', f, 'canonical', h)['Z']:+.4f}" for f in FS for h in HH2) + f" vs LFX1 -1.092 / -1.302 / -1.092 / -1.301; max |d| {k0f:.1e}")

# ------------------------------------------------------------------ the corners
SL = {f"{f}|{h}": ZT[f"{f}|{h}"]["slope"] for f in FS for h in HH2}; SD = {f"{f}|{h}": ZT[f"{f}|{h}"]["seed"] for f in FS for h in HH2}
def corner(f, h, foot, kind, lcdm=False, var=None):
    """returns dict(A, pred, s, Z) for the corner; kind in STRICT, GEN, MUT, R (raisers only)"""
    kc = f"{f}|{h}"
    if kind == "STRICT":
        dk = dict(rand="F1", leak="T", boost="B0", nz=FU, m=0.98); mk = dict(boost="B0", nz=FU, m=0.98); name = "LS" if lcdm else "CS"; two = 1.0
    elif kind == "GEN":
        dk = dict(rand="EXT", leak="T", boost="Bmir", nz=FU, m=0.98); mk = dict(boost="Bmir", nz=FU, m=0.98); name = "LG" if lcdm else "CG"; two = 1.11
    elif kind == "MUT":
        dk = dict(rand="MIR", leak="MIR", boost="B1", nz=FD, m=1.02); mk = dict(boost="B1", nz=FD, m=1.02); name = "MUT"; two = 0.89
    elif kind == "R":
        dk = dict(nz=FH); mk = dict(nz=FH); name = "LB" if lcdm else "C1A"; two = 1.0
    if var == "noR2": dk = dict(dk, nz=FU / FH); mk = dict(mk, nz=FU / FH)
    if var == "C2A": name = "VC2A"
    if var == "onlyEXT": dk = dict(dk, leak="P")
    if var == "onlyLEAK": dk = dict(dk, rand="F1")
    if lcdm and kind == "R": name = "LB"
    A_, p_ = AP(name, f, foot, h, nred(h, **dk)); Am, _ = AP(name, f, foot, h, nred(h, **mk)); c = ZJ(name, f, foot, h); s = c["s"] * Am / c["meas"]
    p2 = p_ * two * (1.0605 if var == "TRIAX" else 1.0)
    if not lcdm and kind in ("STRICT", "GEN"): p2 += SL[kc] + SD[kc]
    if kind == "MUT": p2 -= SL[kc] + SD[kc]
    return dict(A=A_, pred=p2, s=s, Z=(A_ - p2) / s, job=name)
RES = dict(cells={}, words={}, lcdm={}, size={}, checks={}, variants={})
P("\nCORNERS (cell order f* 0.034 h 0.672 | 0.034 h 0.686 | 0.0615 h 0.672 | 0.0615 h 0.686)")
for foot in FEET:
    P(f"\n=== footing {foot} ===")
    for kind, lab in (("R", "raisers only (BASE + R1 Eddington + R2 SOM n(z))"), ("STRICT", "STRICT corner"), ("GEN", "GENEROUS corner"), ("MUT", "MUTATE (every carrier reversed)")):
        zc_ = {f: {} for f in FS}
        for f in FS:
            for h in HH2:
                r = corner(f, h, foot, kind); zc_[f][h] = r["Z"]; RES["cells"][f"{foot}|{kind}|{f}|{h}"] = r
        w, u = word_cells(zc_); RES["words"][f"{foot}|{kind}"] = dict(word=w, under=u, Z={f"{f}|{h}": zc_[f][h] for f in FS for h in HH2})
        P(f"  {lab}: Z " + ", ".join(f"{zc_[f][h]:+.3f}" for f in FS for h in HH2) + f" -> reading {w} (under at f* 0.034 {u['0.034']}, 0.0615 {u['0.0615']})")
        if kind in ("STRICT", "GEN"):
            for f in FS:
                for h in HH2:
                    r = RES["cells"][f"{foot}|{kind}|{f}|{h}"]; P(f"      f* {f} {h}: A {r['A']:.4f} pred {r['pred']:.4f} s {r['s']:.4f} Z {r['Z']:+.3f} (pred job {r['job']})")
    # variants of the generous corner (information, no word)
    for var, lab in (("noR2", "without R2 (SOM n(z) as a bound, not applied)"), ("TRIAX", "with row 11 too (double counts, O2 upper bound)"), ("C2A", "O3: C2a +1 sigma in place of row 1 and R1"), ("onlyEXT", "O1: randoms only, per-patch leakage"), ("onlyLEAK", "O1: per-tile leakage only, F1's randoms")):
        zc_ = {f: {h: corner(f, h, foot, "GEN", var=var)["Z"] for h in HH2} for f in FS}; w, u = word_cells(zc_); RES["variants"][f"{foot}|{var}"] = dict(reading=w, Z={f"{f}|{h}": zc_[f][h] for f in FS for h in HH2})
        P(f"  variant {lab}: Z " + ", ".join(f"{zc_[f][h]:+.3f}" for f in FS for h in HH2) + f" -> reading {w}")
    # LCDM, same corner
    for kind, lab in (("R", "raisers only"), ("STRICT", "STRICT corner"), ("GEN", "GENEROUS corner")):
        zc_ = {f: {h: corner(f, h, foot, kind, lcdm=True)["Z"] for h in HH2} for f in FS}
        under = {f: all(abs(zc_[f][h]) <= 2 for h in HH2) for f in FS}; lw = "PASSES" if any(under.values()) else "FAILS"
        RES["lcdm"][f"{foot}|{kind}"] = dict(word=lw, Z={f"{f}|{h}": zc_[f][h] for f in FS for h in HH2})
        P(f"  LCDM (LFX1 chain) {lab}: Z " + ", ".join(f"{zc_[f][h]:+.3f}" for f in FS for h in HH2) + f" -> LFX1's line |Z| <= 2: {lw}")
    P("  LCDM LFX1 base for reference: " + ", ".join(f"{ZJ('LB', f, foot, h)['Z']:+.3f}" for f in FS for h in HH2))

# ------------------------------------------------------------------ one-at-a-time moves and joint size
P("\nJOINT SIZE (each carrier's stated size = 1 sigma, RTG13's convention; independent carriers)")
GEN_ROWS = ["1 gas", "2 slope", "3 seed", "4 m", "5 n(z)", "6 leakage", "8 miscentring", "9 boost", "10 two-halo", "12 randoms"]; STR_ROWS = GEN_ROWS[:6]
for foot in FEET:
    for f in FS:
        for h in HH2:
            kc = f"{f}|{h}"; b = ZJ("BASE", f, foot, h); z0 = b["Z"]
            def zd(**kw): return zdata(f, h, foot, nred(h, **kw), "boost" in kw or "nz" in kw or "m" in kw)
            mvs = {"1 gas": ZJ("GASP", f, foot, h)["Z"] - z0, "2 slope": -SL[kc] / b["s"], "3 seed": -SD[kc] / b["s"], "4 m": zd(m=0.98) - z0, "5 n(z)": zd(nz=FU / FH) - z0,
                   "6 leakage": zd(leak="T") - z0, "8 miscentring": ZJ("CG", f, foot, h)["Z"] - ZJ("CS", f, foot, h)["Z"],
                   "9 boost": zd(boost="Bmir") - z0, "10 two-halo": -0.11 * b["pred"] / b["s"], "12 randoms": zd(rand="EXT") - z0}
            zR = RES["words"][f"{foot}|R"]["Z"][kc]
            out = {}
            for setn, rows in (("STRICT", STR_ROWS), ("GEN", GEN_ROWS)):
                dz = np.array([mvs[r_] for r_ in rows]); q = float(np.sqrt((dz ** 2).sum())); lin = float(dz.sum())
                DM = math.sqrt(len(rows)); DM_meas = math.sqrt(len([r_ for r_ in rows if r_ not in ("6 leakage", "12 randoms")]))
                nproj = float(np.abs(dz).sum() / q); Dmin = (zR - 2) / q
                out[setn] = dict(D_M=DM, p_M=float(norm.sf(DM)), chi2_tail=float(chi2.sf(DM ** 2, len(rows))), D_M_C4dC4e_central=DM_meas, p_M_C4dC4e_central=float(norm.sf(DM_meas)),
                                 n_proj=nproj, p_proj=float(norm.sf(nproj)), D_min=Dmin, p_min=float(norm.sf(Dmin)), lin_sum=lin, quad=q, Z_lin=zR + lin, Z_joint=RES["words"][f"{foot}|{setn}"]["Z"][kc])
            RES["size"][f"{foot}|{kc}"] = dict(moves=mvs, Z_R=zR, **out)
            P(f"  {foot} f* {f} {h}: one-at-a-time dZ " + ", ".join(f"{k_} {v:+.3f}" for k_, v in mvs.items()) + f"; Z with R1+R2 {zR:+.3f}")
            for setn in ("STRICT", "GEN"):
                o = out[setn]; P(f"      {setn}: D_M {o['D_M']:.3f}, p_M {o['p_M']:.2e} (chi2 tail {o['chi2_tail']:.2f}; C4d/C4e central D_M {o['D_M_C4dC4e_central']:.3f}, p {o['p_M_C4dC4e_central']:.2e}); n_proj {o['n_proj']:.3f}, p_proj {o['p_proj']:.2e}; D_min {o['D_min']:.3f}, p_min {o['p_min']:.2e}; linear Z {o['Z_lin']:+.3f} vs joint {o['Z_joint']:+.3f}")

# ------------------------------------------------------------------ planted line and MUTATE
P("\nPLANTED and MUTATE")
pl_ok = True; pl2_ok = True
for foot in FEET:
    zc2 = {f: {} for f in FS}; zc3 = {f: {} for f in FS}
    for f in FS:
        for h in HH2:
            r = RES["cells"][f"{foot}|GEN|{f}|{h}"]; pp = r["A"] - 2 * r["s"]; zc2[f][h] = (r["A"] - pp) / r["s"]; pq = r["A"] - 2.01 * r["s"]; zc3[f][h] = (r["A"] - pq) / r["s"]
    pl_ok &= word_cells(zc2)[0] == "REACHES THE LINE"; pl2_ok &= word_cells(zc3)[0] == "STANDS"
check("PLANTED at Z = 2", pl_ok, "planted pred = A - 2 s in every cell reads REACHES THE LINE on both footings")
check("PLANTED at Z = 2.01", pl2_ok, "planted pred = A - 2.01 s reads STANDS on both footings")
mut_raise = all(RES["words"][f"{ft}|MUT"]["Z"][f"{f}|{h}"] > ZJ("BASE", f, ft, h)["Z"] for ft in FEET for f in FS for h in HH2)
mut_word = all(RES["words"][f"{ft}|MUT"]["word"] == "STANDS" for ft in FEET)
check("MUTATE raises Z", mut_raise, "every carrier reversed: " + "; ".join(f"{ft} " + ", ".join(f"{RES['words'][f'{ft}|MUT']['Z'][f'{f}|{h}']:+.2f}" for f in FS for h in HH2) for ft in FEET) + " vs BASE +4.41 .. +3.81")
check("MUTATE check fails", mut_word, "the REACHES check on the reversed corner fails (reads STANDS) on both footings")
ok = all(a for _, a in CHK); RES["checks"] = {n: a for n, a in CHK}
P(f"\nchecks {sum(a for _, a in CHK)} of {len(CHK)}")
for foot in FEET:
    w = RES["words"][f"{foot}|GEN"]["word"] if ok else "NOT EVALUABLE"; RES[f"WORD_{foot}"] = w
    P(f"WORD {foot}: {w}  (generous corner Z " + ", ".join(f"{v:+.3f}" for v in RES['words'][f'{foot}|GEN']['Z'].values()) + f"; strict reading {RES['words'][f'{foot}|STRICT']['word']})")
json.dump(RES, open(os.path.join(HERE, "csc1.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "csc1.out"), "w").write("\n".join(OUT) + "\n")

# ------------------------------------------------------------------ Lean
def lean_text(mut):
    L = ["-- CSC1: each footing's word re-derived by decide from Z x 1000 (rounded) per cell; REACHES iff at some graded f*",
         "-- both h cells have Z <= 2 (2000).", "inductive W | reaches | stands deriving DecidableEq, Repr",
         "def word (a b c d : Int) : W := if (a <= 2000 && b <= 2000) || (c <= 2000 && d <= 2000) then W.reaches else W.stands"]
    first = True
    for foot in FEET:
        for kind in ("GEN", "STRICT", "MUT", "R"):
            z = [int(round(1000 * RES["words"][f"{foot}|{kind}"]["Z"][f"{f}|{h}"])) for f in FS for h in HH2]
            w = "reaches" if RES["words"][f"{foot}|{kind}"]["word"] == "REACHES THE LINE" else "stands"
            if mut and first: w = "stands" if w == "reaches" else "reaches"; first = False
            L.append(f"theorem {foot}_{kind.lower()} : word ({z[0]}) ({z[1]}) ({z[2]}) ({z[3]}) = W.{w} := by decide")
    return "\n".join(L) + "\n"
open(os.path.join(HERE, "CSC1.lean"), "w").write(lean_text(False)); open(os.path.join(HERE, "CSC1_MUTATE.lean"), "w").write(lean_text(True))
