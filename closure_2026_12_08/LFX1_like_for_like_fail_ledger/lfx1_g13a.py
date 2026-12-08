#!/usr/bin/env python3
"""LFX1 row G13a (LFX1_CRITERIA.md, sections "G13a", "Fixed LCDM ingredients" FGAS / HSE / c-D / c-DM, "Controls").
ZN4's grader (rebuild_2026_10_22/ZN4_cluster_resolution/zn4_grade.py -> ZN1's zn1_grade.py), driven job by job as
RTG13 (closure_2026_12_03/RTG13_red_team_cluster_shear/rtg13_grade.py) drives it, read-only, GS4's measured gas (+0.005),
both f* (0.034, 0.0615), both h cells. Only the cold-mass function zn1_fn is replaced, by injection through ZN1's
ZN1_XFILE (two text substitutions, each asserted to match exactly once):
  1. LCDM's zn1_fn is defined after ZN1's / ZN3's definitions (before grade_clusters);
  2. the cluster-path call passes the cluster index and h cell in a copy of pp (dict(pp, _i=i, _hk=hk)).
The X-COP path (MA1 tail) has no index in pp and keeps ZN1's own function (it does not enter G-OUT-M3).
LCDM's halo per cluster: gas mass profile = the harness's baryons / (1 + f*); M500 from FGAS, self-consistent with
R500 at 500 x rho_crit(z) (ZN1's own rho_crit convention: the background h and NAT_OM, as zn1_m200_fs); M200c by NFW
with c-D (primary) or c-DM, iterated; concentration h = the harness's h cell (0.672 / 0.686). M_tot = NFW for
r <= r_t, constant beyond; cold = running max of max(M_tot - M_b, 0).
    python3 lfx1_g13a.py            # every job one at a time (cached in cache_jobs/), then the report
    python3 lfx1_g13a.py report     # report from the cache only
LCDM's halo is LCDM's component; cold dark energy is the record's. kappa = 1/2 FITTED; footings never pooled; adopts nothing."""
import json, math, os, signal, sys, shutil
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE)); RB6 = os.path.join(REPO, "rebuild_2026_10_22")
ZN1D = os.path.join(RB6, "ZN1_zooms_to_z0"); ZN4D = os.path.join(RB6, "ZN4_cluster_resolution")
RTG = os.path.join(REPO, "closure_2026_12_03", "RTG13_red_team_cluster_shear")
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"; sys.dont_write_bytecode = True
os.environ["TMPDIR"] = os.path.join(HERE, "tmp_g13a"); os.makedirs(os.environ["TMPDIR"], exist_ok=True)
import tempfile; tempfile.tempdir = os.environ["TMPDIR"]
import numpy as np
OUT = []
def say(s=""): print(s, flush=True); OUT.append(s)
rel = lambda p: os.path.relpath(p, REPO)

# ------------------------------------------------------------------ step 1: FGAS (fitted once, before any cluster number is read)
def fgas_fit():
    rows = [l.split("\t") for l in open(os.path.join(REPO, "real_research", "data", "lovisari2015_groups.tsv")) if l.strip() and not l.startswith("#")]
    hd = rows[0]; rows = rows[1:]; iM, iG = hd.index("M500_1e13"), hd.index("Mgas500_1e12")
    x = np.array([math.log10(float(r[iG]) * 1e12) for r in rows]); y = np.array([math.log10(float(r[iM]) * 1e13) for r in rows])
    b, a = np.polyfit(x, y, 1); rms = float(np.sqrt(np.mean((y - (a + b * x)) ** 2)))
    return dict(n=len(rows), slope=float(b), intercept=float(a), rms=rms, pivot_note="log10 M500 = a + b log10 Mgas500 (Msun, h70, hydrostatic)")
FG = fgas_fit()

# ------------------------------------------------------------------ ZN4's grader text, as RTG13 builds it (read-only of theirs)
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

# ------------------------------------------------------------------ the injection (LCDM's zn1_fn)
DEF = r'''
# LFX1 G13a: LCDM's halo as the cold-mass function (cluster path only; X-COP keeps ZN1's)
_LFX1 = %(cfg)r
_zn1_fn_orig = zn1_fn
LFX1_LOG = {}
def _lfx1_m(x): return np.log1p(x) - x / (1 + x)
def _lfx1_c(M200_msun, z, h):
    if _LFX1["conc"] == "D": return 5.71 * (M200_msun / (2e12 / h)) ** -0.084 * (1 + z) ** -0.47
    a_ = 0.520 + 0.385 * math.exp(-0.617 * z ** 1.21); b_ = -0.101 + 0.026 * z; return 10 ** (a_ + b_ * math.log10(M200_msun * h / 1e12))
def zn1_fn(foot, tag, pp, z):
    md = _LFX1["mode"]
    if md == "off" or "_i" not in pp: return _zn1_fn_orig(foot, tag, pp, z)
    if md == "zero": return lambda r: np.zeros_like(np.asarray(r, float))
    bg = BGS["A_c2b_refit"]; rcz = 3 * (100 * bg["h"] * 1e3 / MPCE) ** 2 / (8 * math.pi * GE) * (NAT_OM * (1 + z) ** 3 + 1 - NAT_OM)
    h = float(NX["HV"][pp["_hk"]]); Mg = pp["Mb"] / (1 + FSTAR); a_, b_ = _LFX1["fgas"]; hse = _LFX1["hse"]
    lM5 = lambda R: a_ + b_ * math.log10(float(np.interp(R, RM, Mg)) / MSUNE) - math.log10(hse)
    f_ = lambda lR: math.log10(500 * rcz * 4 / 3 * math.pi * math.exp(3 * lR) / MSUNE) - lM5(math.exp(lR))
    R5c = pp["R500"] * MPCE
    lo = 0.25
    while f_(math.log(lo * R5c)) > 0 and lo > 2e-3: lo /= 2
    if f_(math.log(lo * R5c)) * f_(math.log(4.0 * R5c)) > 0: raise ValueError("LFX1 bracket: i %%d z %%.3f R500 %%.4f Mpc Mgas(R500) %%.3e" %% (pp["_i"], z, pp["R500"], float(np.interp(R5c, RM, Mg)) / MSUNE))
    lR = brentq(f_, math.log(lo * R5c), math.log(4.0 * R5c), xtol=1e-13, maxiter=500)
    R500 = math.exp(lR); M500 = 500 * rcz * 4 / 3 * math.pi * R500 ** 3; M200 = 1.4 * M500; conv = False
    for it in range(500):
        c = _lfx1_c(M200 / MSUNE, z, h); R200 = (3 * M200 / (4 * math.pi * 200 * rcz)) ** (1 / 3); Mn = M500 * _lfx1_m(c) / _lfx1_m(R500 * c / R200)
        if abs(Mn / M200 - 1) < 1e-14: M200 = Mn; conv = True; break
        M200 = Mn
    c = _lfx1_c(M200 / MSUNE, z, h); R200 = (3 * M200 / (4 * math.pi * 200 * rcz)) ** (1 / 3); rs = R200 / c
    rt = {"2R200": 2 * R200, "R200": R200, "rta": pp["rta"]}[_LFX1["rt"]]
    Mt = _LFX1["mult"] * M200 * _lfx1_m(np.minimum(RM, rt) / rs) / _lfx1_m(c)
    cold = np.maximum.accumulate(np.maximum(Mt - pp["Mb"], 0.0))
    Mfs = zn1_m200_fs(pp["Mb"], z)[0]
    LFX1_LOG["%%s|%%s|%%d" %% (foot, pp["_hk"], pp["_i"])] = dict(z=float(z), terc=int(T3M[pp["_i"]]), Mgas500_cat=float(np.interp(R5c, RM, Mg)) / MSUNE, R500cat_mpc=float(pp["R500"]),
        M500=M500 / MSUNE, R500_mpc=R500 / MPCE, M200c=M200 / MSUNE, R200_mpc=R200 / MPCE, c=float(c), conv=conv, rt_mpc=rt / MPCE, rta_mpc=pp["rta"] / MPCE,
        Mb_R200=float(np.interp(R200, RM, pp["Mb"])) / MSUNE, Mcold_R200=float(np.interp(R200, RM, cold)) / MSUNE, M200_formB_fs=(Mfs / MSUNE if Mfs is not None else None))
    return lambda r: np.interp(np.asarray(r, float), RM, cold)
import atexit as _lfx1_ae
_lfx1_ae.register(lambda: json.dump(LFX1_LOG, open(_LFX1["log"], "w")) if _LFX1["log"] else None)
'''
OLD_CALL = 'Mh = zn1_fn(foot, tag, pp, NX["CL"][int(i)]["z"])(RM)'
NEW_CALL = 'Mh = zn1_fn(foot, tag, dict(pp, _i=int(i), _hk=hk), NX["CL"][int(i)]["z"])(RM)'
GC = 'def grade_clusters(foot, rule=True, tag="A_c2b_refit"):'
def xfile(cfg):
    d = DEF % dict(cfg=cfg)
    return GAS5 + f"sub({GC!r}, {d!r} + {GC!r})\nsub({OLD_CALL!r}, {NEW_CALL!r})\n"

CJ = os.path.join(HERE, "cache_g13a"); os.makedirs(CJ, exist_ok=True)
FEET2 = ("canonical", "alt"); FSS = ("0.034", "0.0615")
BASE = dict(mode="lcdm", conc="D", hse=1.0, rt="2R200", mult=1.0, fgas=[FG["intercept"], FG["slope"]])
JOBS = {
    "OFF": dict(BASE, mode="off"),            # K0: injection switched off (ZN1's own function through the patched call)
    "PRI": dict(BASE),                        # primary: c-D, r_t = 2 R200c, (1 - b) = 1
    "CDM": dict(BASE, conc="DM"),             # variant c-DM
    "HSE": dict(BASE, hse=0.8),               # variant (1 - b) = 0.8
    "RT1": dict(BASE, rt="R200"),             # variant r_t = R200c
    "RTA": dict(BASE, rt="rta"),              # variant r_t = the harness's rta
    "MUT": dict(BASE, mult=0.0),              # MUTATE: halo mass x 0
    "ZERO": dict(BASE, mode="zero"),          # separate code path: zn1_fn returns zero mass
}
def cellsf(R, foot):
    c = R["grader"][foot]["clusters"]["cells"]; O = {}
    for h in HH:
        m = R["M_outer"][f"{foot}|{h}"]; O[h] = {k: dict(v) for k, v in c[h].items()}
        for k, A in [("G-OUT-Mall", m["all"])] + [(f"G-OUT-M{t + 1}", m["terc"][t]) for t in range(3)]:
            v = O[h][k]; s = v["s"] * A / v["meas"]; v.update(meas=A, s=s, Z=(A - v["pred"]) / s)
    return O
signal.signal(signal.SIGTERM, lambda *a: (_ for _ in ()).throw(KeyboardInterrupt()))
def job(name, fs, run_ok=True):
    f = os.path.join(CJ, f"{name}_{fs}.json")
    if os.path.exists(f): return json.load(open(f))
    if not run_ok: return None
    lg = os.path.join(CJ, f"log_{name}_{fs}.json"); cfg = dict(JOBS[name], log=(lg if name in ("PRI", "CDM", "HSE") else ""))
    try: R = run(fs, "fs", xfile(cfg), SH)
    except KeyboardInterrupt: sys.exit(75)
    O = dict(job=name, fs=fs, cfg={k: v for k, v in cfg.items() if k != "log"}, cells={ft: cellsf(R, ft) for ft in FEET2}, xcop={ft: {k: R["footings"][ft][k] for k in ("mean", "rms")} for ft in FEET2})
    if cfg["log"] and os.path.exists(lg): O["clusters"] = json.load(open(lg)); os.remove(lg)
    json.dump(O, open(f + ".tmp", "w"), default=float); os.replace(f + ".tmp", f); return O

if __name__ == "__main__":
    import time
    rep_only = sys.argv[1:] == ["report"]
    if not rep_only:
        for name in JOBS:
            for fs in FSS:
                t0 = time.time(); O = job(name, fs); c = O["cells"]["canonical"]
                print(f"[job {name} f* {fs}] canonical M3 Z " + " ".join(f"{h} {c[h]['G-OUT-M3']['Z']:+.4f}" for h in HH) + f" [{time.time() - t0:.0f} s]", flush=True)
    J = {(n, fs): job(n, fs, run_ok=False) for n in JOBS for fs in FSS}
    if any(v is None for v in J.values()): raise SystemExit("jobs missing from cache_g13a/")
    say("LFX1 G13a: ZN4's G-OUT-M3 (109 eRASS1 clusters, KiDS-1000 shear), LCDM's halo in place of the cold-mass function; GS4 gas +0.005; ZN4's s")
    say("kappa = 1/2 FITTED; footings never pooled; adopts nothing. Chain read-only: " + rel(os.path.join(ZN4D, "zn4_grade.py")) + " -> " + rel(os.path.join(ZN1D, "zn1_grade.py")) + ", driven as " + rel(os.path.join(RTG, "rtg13_grade.py")))
    say(""); say(f"STEP 1 FGAS (Lovisari+2015, {FG['n']} groups, hydrostatic M500, h70): log10 M500 = {FG['intercept']:.5f} + {FG['slope']:.5f} log10 Mgas500; rms {FG['rms']:.4f} dex")
    RJ = {}; ok_all = True
    # ---- K0(c)
    Z4 = json.load(open(os.path.join(ZN4D, "zn4_results.json")))["runs"]; k0 = []
    for fs in FSS:
        C4 = Z4[f"f* {fs}, gas +0.005"]["cells"]; C = J[("OFF", fs)]["cells"]["canonical"]
        dz = max(abs(C[h]["G-OUT-M3"]["Z"] - C4[h]["G-OUT-M3"]["Z"]) for h in HH); dp = max(abs(C[h][k]["pred"] - C4[h][k]["pred"]) for h in HH for k in C4[h]); k0.append(max(dz, dp))
        say(f"K0(c) f* {fs}: injection off vs ZN4's committed +0.005 job: G-OUT-M3 Z " + ", ".join(f"{h} {C[h]['G-OUT-M3']['Z']:+.6f} (ZN4 {C4[h]['G-OUT-M3']['Z']:+.6f})" for h in HH) + f"; max |dZ| {dz:.1e}, max |dpred| all keys {dp:.1e}")
    rt = {fs: json.load(open(os.path.join(RTG, "cache_jobs", f"BASE_{fs}.json"))) for fs in FSS}
    da = max(abs(J[("OFF", fs)]["cells"]["alt"][h]["G-OUT-M3"]["Z"] - rt[fs]["cells"]["alt"][h]["G-OUT-M3"]["Z"]) for fs in FSS for h in HH)
    K0 = max(k0) <= 1e-9; say(f"K0(c): {'PASS' if K0 else 'FAIL'} (canonical, line 1e-9); alt against RTG13's BASE cache, information: max |dZ| {da:.1e}"); RJ["K0"] = dict(max_dev=max(k0), alt_vs_rtg13=da, ok=K0)
    if not K0:
        say("G13a: NOT COMPUTED (K0 fails)"); open(os.path.join(HERE, "lfx1_g13a.out"), "w").write("\n".join(OUT) + "\n"); json.dump(RJ, open(os.path.join(HERE, "lfx1_g13a.json"), "w"), indent=1, default=float); sys.exit(1)
    # ---- grading
    def word(n, ft):
        pas = {fs: all(abs(J[(n, fs)]["cells"][ft][h]["G-OUT-M3"]["Z"]) <= 2 for h in HH) for fs in FSS}
        return ("PASSES" if any(pas.values()) else "FAILS"), pas
    FB = {ft: {fs: {h: J[("OFF", fs)]["cells"][ft][h]["G-OUT-M3"]["Z"] for h in HH} for fs in FSS} for ft in FEET2}
    say(""); say("STEP 4 G-OUT-M3 Z = (A - pred) / s, ZN4's s; line: at a graded f*, |Z| <= 2 in both h cells; PASSES at either f*")
    say("  form B (the injection off), for reference: " + "; ".join(f"{ft} " + ", ".join(f"f* {fs} {h} {FB[ft][fs][h]:+.3f}" for fs in FSS for h in HH) for ft in FEET2))
    names = {"PRI": "primary (c-D, r_t 2 R200c, (1-b) 1)", "CDM": "variant c-DM", "HSE": "variant (1-b) 0.8", "RT1": "variant r_t = R200c", "RTA": "variant r_t = rta"}
    W = {}
    for n in ("PRI", "CDM", "HSE", "RT1", "RTA"):
        W[n] = {}
        for ft in FEET2:
            w, pas = word(n, ft); W[n][ft] = w
            say(f"  {names[n]:38s} {ft:9s}: " + "; ".join(f"f* {fs}: " + ", ".join(f"{h} {J[(n, fs)]['cells'][ft][h]['G-OUT-M3']['Z']:+.3f} (A {J[(n, fs)]['cells'][ft][h]['G-OUT-M3']['meas']:.4f} pred {J[(n, fs)]['cells'][ft][h]['G-OUT-M3']['pred']:.4f} s {J[(n, fs)]['cells'][ft][h]['G-OUT-M3']['s']:.4f})" for h in HH) for fs in FSS) + f" -> {w}")
    LFL = {ft: ("SHARED FAIL" if W["PRI"][ft] == "FAILS" else "FORM B ONLY") for ft in FEET2}
    FRAG = {ft: sorted(n for n in ("CDM", "HSE", "RT1", "RTA") if W[n][ft] != W["PRI"][ft]) for ft in FEET2}
    for ft in FEET2:
        say(f"  LCDM word ({ft}): {W['PRI'][ft]}" + (f" [FRAGILE: {', '.join(FRAG[ft])} read differently]" if FRAG[ft] else " (every frozen variant reads the same word)") + f"; form B FAILS -> like-for-like {LFL[ft]}")
    say("  other keys, primary, information (Z, both h cells): ")
    for fs in FSS:
        for ft in FEET2:
            C = J[("PRI", fs)]["cells"][ft]; say(f"    f* {fs} {ft}: " + "; ".join(f"{k} {C['h0672'][k]['Z']:+.2f}/{C['h0686'][k]['Z']:+.2f}" for k in C["h0672"]))
    # ---- tercile medians (primary and variants, canonical foot, h 0.672 / 0.686, f* 0.034 and 0.0615)
    say(""); say("  M3 tercile (highest catalogue Mgas500) medians, canonical foot, Msun:")
    MED = {}
    for n in ("PRI", "CDM", "HSE"):
        for fs in FSS:
            for h in HH:
                L = [v for k, v in J[(n, fs)]["clusters"].items() if k.startswith(f"canonical|{h}|") and v["terc"] == 2]
                fb = [v["M200_formB_fs"] for v in L if v["M200_formB_fs"] is not None]
                m = dict(n=len(L), Mgas500_cat=float(np.median([v["Mgas500_cat"] for v in L])), M500=float(np.median([v["M500"] for v in L])), M200c=float(np.median([v["M200c"] for v in L])), c=float(np.median([v["c"] for v in L])),
                         Mcold_R200_over_M200=float(np.median([v["Mcold_R200"] / v["M200c"] for v in L])), formB_M200_fs=float(np.median(fb)) if fb else None, formB_n=len(fb), allconv=all(v["conv"] for v in L))
                MED[f"{n}|{fs}|{h}"] = m
                if n == "PRI" or h == "h0672":
                    say(f"    {n} f* {fs} {h}: n {m['n']}, Mgas500 {m['Mgas500_cat']:.3e}, LCDM M500 {m['M500']:.3e}, M200c {m['M200c']:.3e}, c {m['c']:.2f}, halo-not-baryon share at R200c {m['Mcold_R200_over_M200']:.3f}; form B fair-share M200 {m['formB_M200_fs']:.3e} (n {m['formB_n']}); ratio LCDM/form B {m['M200c'] / m['formB_M200_fs']:.3f}; NFW iteration converged {m['allconv']}")
    RJ["medians_M3"] = MED
    # ---- step 5: RTG13's generous systematics (information)
    CR = json.load(open(os.path.join(RTG, "rtg13_carry.json")))["cells"]
    say(""); say("STEP 5 information: RTG13's generous Delta per cell (rtg13_carry.json D_gen, A units) applied to LCDM's primary toward the line:")
    say("  SHIFT Z = sign(A - pred) (|A - pred| - Delta) / s;  WIDEN Z = (A - pred) / sqrt(s^2 + Delta^2)")
    SYS = {}
    for ft in FEET2:
        sh, wi = {}, {}
        for fs in FSS:
            for h in HH:
                v = J[("PRI", fs)]["cells"][ft][h]["G-OUT-M3"]; D = CR[f"{ft}|{fs}|{h}"]["D_gen"]; d = v["meas"] - v["pred"]
                sh[f"{fs}|{h}"] = math.copysign(abs(d) - D, d) / v["s"]; wi[f"{fs}|{h}"] = d / math.sqrt(v["s"] ** 2 + D ** 2)
        wsh = "PASSES" if any(all(abs(sh[f"{fs}|{h}"]) <= 2 or abs(J[("PRI", fs)]["cells"][ft][h]["G-OUT-M3"]["meas"] - J[("PRI", fs)]["cells"][ft][h]["G-OUT-M3"]["pred"]) <= CR[f"{ft}|{fs}|{h}"]["D_gen"] for h in HH) for fs in FSS) else "FAILS"
        wwi = "PASSES" if any(all(abs(wi[f"{fs}|{h}"]) <= 2 for h in HH) for fs in FSS) else "FAILS"
        SYS[ft] = dict(shift=sh, widen=wi, shift_word=wsh, widen_word=wwi)
        say(f"  {ft}: SHIFT " + ", ".join(f"{k} {x:+.2f}" for k, x in sh.items()) + f" -> {wsh}; WIDEN " + ", ".join(f"{k} {x:+.2f}" for k, x in wi.items()) + f" -> {wwi}")
    RJ["systematics_info"] = SYS
    # ---- step 6: planted mock
    mk = {}
    for ft in FEET2:
        zz = [(J[("PRI", fs)]["cells"][ft][h]["G-OUT-M3"]["pred"] - J[("PRI", fs)]["cells"][ft][h]["G-OUT-M3"]["pred"]) / J[("PRI", fs)]["cells"][ft][h]["G-OUT-M3"]["s"] for fs in FSS for h in HH]
        mk[ft] = "PASS" if any(all(abs(z) <= 2 for z in zz[2 * j:2 * j + 2]) for j in range(2)) and max(abs(z) for z in zz) == 0 else "FAIL"
    MOCK = all(v == "PASS" for v in mk.values()); say(""); say(f"STEP 6 planted mock (A := LCDM primary pred): Z = 0 in every cell; word {mk}: {'PASS' if MOCK else 'FAIL'}")
    # ---- step 7: MUTATE
    dm = max(abs(J[("MUT", fs)]["cells"][ft][h][k]["pred"] - J[("ZERO", fs)]["cells"][ft][h][k]["pred"]) / abs(J[("ZERO", fs)]["cells"][ft][h][k]["pred"]) for fs in FSS for ft in FEET2 for h in HH for k in J[("ZERO", fs)]["cells"][ft][h] if J[("ZERO", fs)]["cells"][ft][h][k]["pred"] != 0)
    bite = min(abs(J[("MUT", fs)]["cells"][ft][h]["G-OUT-M3"]["pred"] - J[("PRI", fs)]["cells"][ft][h]["G-OUT-M3"]["pred"]) for fs in FSS for ft in FEET2 for h in HH)
    MUTOK = dm <= 1e-9 and bite > 1e-3
    say(f"STEP 7 MUTATE (halo mass x 0) vs the zero-mass code path: max relative |dpred| over all keys/cells {dm:.1e} (line 1e-9); smallest |pred change| vs primary on M3 {bite:.4f}: {'PASS (equals Newton on the baryons, bites)' if MUTOK else 'FAIL'}")
    say("  MUTATE G-OUT-M3 Z (canonical): " + "; ".join(f"f* {fs} " + ", ".join(f"{h} {J[('MUT', fs)]['cells']['canonical'][h]['G-OUT-M3']['Z']:+.2f}" for h in HH) for fs in FSS))
    say(""); say("ROW G13a: " + "; ".join(f"{ft}: LCDM {W['PRI'][ft]}{' [FRAGILE]' if FRAG[ft] else ''}, form B FAILS -> {LFL[ft]}" for ft in FEET2) + ("" if (MOCK and MUTOK) else " [CONTROL FAIL: NOT COMPUTED]"))
    say("Limits stated: FGAS is a 1e13-1e14 Msun group relation applied to clusters up to ~1e15 (extrapolated, as frozen); FGAS masses are h70, the harness gas is in each h cell's scale (not rescaled);")
    say("rho_crit(z) is ZN1's convention (background h and NAT_OM, as zn1_m200_fs); c-D / c-DM use the h cell's h; the X-COP path keeps ZN1's function (does not enter G-OUT-M3).")
    RJ.update(fgas=FG, words=W, like_for_like=LFL, fragile=FRAG, mock=dict(words=mk, ok=MOCK), mutate=dict(max_rel=dm, bite=bite, ok=MUTOK), formB_ref=FB,
              cells={f"{n}|{fs}": J[(n, fs)]["cells"] for n in JOBS for fs in FSS}, cfg={n: JOBS[n] for n in JOBS},
              sources=dict(chain=[rel(os.path.join(ZN4D, "zn4_grade.py")), rel(os.path.join(ZN1D, "zn1_grade.py")), rel(SH)], driver_after=rel(os.path.join(RTG, "rtg13_grade.py")), zn4_results=rel(os.path.join(ZN4D, "zn4_results.json")), delta=rel(os.path.join(RTG, "rtg13_carry.json"))))
    open(os.path.join(HERE, "lfx1_g13a.out"), "w").write("\n".join(OUT) + "\n"); json.dump(RJ, open(os.path.join(HERE, "lfx1_g13a.json"), "w"), indent=1, default=float)
    shutil.rmtree(os.environ["TMPDIR"], ignore_errors=True)
    sys.exit(0 if (MOCK and MUTOK) else 1)
