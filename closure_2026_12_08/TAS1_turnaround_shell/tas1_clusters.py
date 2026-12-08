#!/usr/bin/env python3
"""TAS1 clusters (TAS1_CRITERIA.md sections 2, 3, 6): a gravitating shell at r_s = f_s r_ta with M_s = eta M_ta, injected
into ZN4's grader (ZN1's zn1_grade.py with ZN4's substitutions, driven as RTG13 / LFX1 drive it), GS4's gas +0.005,
both f*, both h cells, both footings read side by side.
  Run S (shear grid): dvecN evaluates base and base + each grid shell; a copy of grade_clusters' pred block -> 15 keys.
  Run X (one shell, full): the shell enters zn1_fn on the cluster path AND the X-COP path; the grader's own numbers.
    nice -n 15 python3 -I -B tas1_clusters.py          # every job one at a time (cached in cache/), then the report
    nice -n 15 python3 -I -B tas1_clusters.py report   # report from the cache only
Carl's idea (2026-12-08), the coordinating session's reading. kappa = 1/2 and 5.41 FITTED; footings never pooled;
cold dark energy is a gravitating field component, never a particle; adopts nothing; changes no gate word."""
import hashlib, json, math, os, signal, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE)); RB6 = os.path.join(REPO, "rebuild_2026_10_22")
ZN1D = os.path.join(RB6, "ZN1_zooms_to_z0"); ZN4D = os.path.join(RB6, "ZN4_cluster_resolution")
RTG = os.path.join(REPO, "closure_2026_12_03", "RTG13_red_team_cluster_shear")
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"; sys.dont_write_bytecode = True
os.environ["TMPDIR"] = os.path.join(HERE, "tmp"); os.makedirs(os.environ["TMPDIR"], exist_ok=True)
import tempfile; tempfile.tempdir = os.environ["TMPDIR"]
import numpy as np
OUT = []
def say(s=""): print(s, flush=True); OUT.append(s)

# ------------------------------------------------------------------ pins (criteria section 8)
PINS = {"rebuild_2026_10_22/ZN1_zooms_to_z0/zn1_grade.py": "29bec3863a2476b3", "rebuild_2026_10_22/ZN1_zooms_to_z0/zn1_def.py": "1343611501879f94",
        "rebuild_2026_10_22/ZN3_native_shape_at_1e15/zn3_def.py": "493edf0309d1b49c", "rebuild_2026_10_22/ZN4_cluster_resolution/zn4_shapes.json": "3f979d4fe532998e",
        "rebuild_2026_10_22/ZN4_cluster_resolution/zn4_results.json": "b2e35807019d25e2", "rebuild_2026_10_22/X73_smooth_core_all_measured/x73_all_measured.py": "7b11d546fbcde42e",
        "rebuild_2026_10_22/X74_all_measured_native_cf/x74_native_cf.py": "424b59a6ada48d5d", "closure_2026_12_03/RTG13_red_team_cluster_shear/rtg13_grade.py": "4e48b0e6b4278c40"}
for p, h in PINS.items():
    got = hashlib.sha256(open(os.path.join(REPO, p), "rb").read()).hexdigest()[:16]
    if got != h: raise SystemExit(f"PIN MISMATCH {p}: {got} != {h}; lane stops")

# ------------------------------------------------------------------ the frozen grid
FSG = [0.05, 0.075, 0.10, 0.125, 0.15, 0.175, 0.20, 0.25, 0.30, 0.40, 0.50, 0.75, 1.00, 1.25]
ETG = [0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0]
SHELLS = [(0.0, 0.0)] + [(a, b) for a in FSG for b in ETG]          # index 0 = eta 0 (K0 of the copied pred block)
SMOKE = sys.argv[1:] == ["smoke"]
FB = "fallback" in sys.argv[1:]                                          # D1: the pre-registered analytic route                                        # harness test only: 3 shells, separate cache, no grade read
if SMOKE: SHELLS = [(0.0, 0.0), (0.15, 0.2), (0.5, 0.2)]
W = 0.2
PLANT = (0.15, 0.2); MUTATE_SHELL = (0.10, 0.5)
FEET2 = ("canonical", "alt"); FSS = ("0.034", "0.0615")

# ------------------------------------------------------------------ ZN4's grader text, as RTG13 / LFX1 build it (read-only of theirs)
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

# ------------------------------------------------------------------ the injection
DEF = r'''
# TAS1: a top-hat gravitating shell at r_s = f_s r_ta, M_s = eta M_ta (Carl's turnaround "bubble", the coordinating reading)
_TAS = __CFG__
_TAS_EDG = np.logspace(np.log10(0.15), np.log10(3.0), 9); _TAS_RC = np.sqrt(_TAS_EDG[1:] * _TAS_EDG[:-1])
def _tas_M(r, rs, Ms, w):
    r = np.asarray(r, float); r1 = rs * (1 - w / 2); r2 = rs * (1 + w / 2)
    return Ms * np.clip((r ** 3 - r1 ** 3) / (r2 ** 3 - r1 ** 3), 0.0, 1.0)
def _tas_Mta(pp): return float(pp["Mfair"]) + float(np.asarray(pp["Mb"])[-1])
_zn1_fn_tas = zn1_fn
def zn1_fn(foot, tag, pp, z):
    f = _zn1_fn_tas(foot, tag, pp, z); sh = _TAS["xshell"]
    if sh is None or sh[1] == 0: return f
    rs = sh[0] * pp["rta"]; Ms = sh[1] * _tas_Mta(pp)
    return lambda r: f(r) + _tas_M(r, rs, Ms, _TAS["w"])
_dvecN_tas = dvecN
TAS_V = {}; TAS_LOG = {}
def dvecN(i, foot, hk, Msrc):
    v = _dvecN_tas(i, foot, hk, Msrc)
    if _TAS["mode"] == "A" and SHAPE["s"] == "S" and ETA_USE["v"] == ETA:
        import sys as _sy; _sy.path.insert(0, _TAS["here"]); import tas1_shell as _TSH
        pp = prep(i, foot, hk); Mta = _tas_Mta(pp); A = TAS_V.setdefault((foot, hk), np.zeros((len(_TAS["shells"]), N, 8)))
        rho = np.gradient(Msrc, RM) / (4 * np.pi * RM ** 2); So = O_(P_(rho), pp["dmpc"]); Pp = A_(DS_(So)) / KG; fr, _ = RF(hk, i, SB(So)); v2 = DAT[hk]["W"][i] * (Pp * fr)
        _TAS["kA"] = max(_TAS.get("kA", 0.0), float(np.max(np.abs(v2 - v))))
        for k, (fs_, eta_) in enumerate(_TAS["shells"]):
            A[k, i] = v if eta_ == 0 else v + DAT[hk]["W"][i] * fr * _TSH.dsig_thick(_TAS_RC, fs_ * pp["rta"] / MPCE, eta_ * Mta / MSUNE, _TAS["w"]) / 1e12
        if foot == "canonical": TAS_LOG["%s|%d" % (hk, i)] = dict(rta_mpc=pp["rta"] / MPCE, Mta_msun=Mta / MSUNE, terc=int(T3M[i]), z=float(NX["CL"][int(i)]["z"]), dmpc=float(pp["dmpc"]))
    if _TAS["mode"] == "S" and SHAPE["s"] == "S" and ETA_USE["v"] == ETA:
        pp = prep(i, foot, hk); Mta = _tas_Mta(pp); A = TAS_V.setdefault((foot, hk), np.zeros((len(_TAS["shells"]), N, 8)))
        for k, (fs_, eta_) in enumerate(_TAS["shells"]):
            A[k, i] = v if eta_ == 0 else _dvecN_tas(i, foot, hk, Msrc + _tas_M(RM, fs_ * pp["rta"], eta_ * Mta, _TAS["w"]))
        if foot == "canonical": TAS_LOG["%s|%d" % (hk, i)] = dict(rta_mpc=pp["rta"] / MPCE, Mta_msun=Mta / MSUNE, terc=int(T3M[i]), z=float(NX["CL"][int(i)]["z"]), dmpc=float(pp["dmpc"]))
    return v
def _tas_preds(foot, hk, V):
    vB = bsum(V); vC = bsum(DC_[(foot, hk)]); kt, ktC = vB[I], vC[I]; g = {}
    for bi, b in enumerate(BN):
        At = [float(kt[TID == t, bi].sum() / ktC[TID == t, bi].sum()) for t in range(3)]; Aa = float(kt[:, bi].sum() / ktC[:, bi].sum())
        bp = float(wls1(kt[:, bi], ktC[:, bi], X1m)[1])
        if b == "MID":
            for t in range(3): g[f"G-MID-T{t+1}"] = At[t]
            g["G-MID-b"] = bp
        if b == "OUTER":
            g["G-OUT-all"] = Aa
            for t in range(3): g[f"G-OUT-T{t+1}"] = At[t]
            g["G-OUT-b"] = bp
        if b == "INNER": g["G-IN-all"] = Aa
    Am = [[float(vB[T3M == t, bi].sum() / vC[T3M == t, bi].sum()) for t in range(3)] for bi in range(3)]
    Aall = [float(vB[:, bi].sum() / vC[:, bi].sum()) for bi in range(3)]
    g["G-OUT-Mall"] = Aall[2]
    for t in range(3): g[f"G-OUT-M{t+1}"] = Am[2][t]
    g["G-IN-Mall"] = Aall[0]
    return g
def _tas_k1pipe():
    # the grader's projection of the shell alone (centred: no offset, f_red = 1), as base + shell minus base on real M3 clusters
    out = []
    for i in [int(j) for j in np.where(T3M == 2)[0][:3]]:
        pp = prep(i, "canonical", "h0672"); Mta = _tas_Mta(pp); base = pp["Mb"]
        for fs_ in (0.15, 0.3, 0.6):
            rs = fs_ * pp["rta"]; Ms = 0.2 * Mta; Mt = base + _tas_M(RM, rs, Ms, _TAS["w"])
            ds = []
            for M_ in (base, Mt):
                rho = np.gradient(M_, RM) / (4 * np.pi * RM ** 2); ds.append(A_(DS_(P_(rho))) / KG)
            out.append(dict(i=i, rs_mpc=rs / MPCE, Ms_msun=Ms / MSUNE, RC_mpc=[float(x) for x in _TAS_RC], dsig_pipe=(ds[1] - ds[0]).tolist()))
    return out
import atexit as _tas_ae
def _tas_dump():
    if not _TAS["out"]: return
    O = dict(mode=_TAS["mode"], log=TAS_LOG, preds={}, kA=_TAS.get("kA"))
    for (foot, hk), A in TAS_V.items():
        O["preds"]["%s|%s" % (foot, hk)] = [_tas_preds(foot, hk, A[k]) for k in range(A.shape[0])]
    if _TAS["mode"] in ("S", "A"): O["k1pipe"] = _tas_k1pipe()
    json.dump(O, open(_TAS["out"], "w"))
_tas_ae.register(_tas_dump)
'''
GC = 'def grade_clusters(foot, rule=True, tag="A_c2b_refit"):'
def xfile(cfg):
    d = DEF.replace("__CFG__", repr(cfg))
    return GAS5 + f"sub({GC!r}, {d!r} + {GC!r})\n"

def cellsf(R, foot):
    c = R["grader"][foot]["clusters"]["cells"]; O = {}
    for h in HH:
        m = R["M_outer"][f"{foot}|{h}"]; O[h] = {k: dict(v) for k, v in c[h].items()}
        for k, A in [("G-OUT-Mall", m["all"])] + [(f"G-OUT-M{t + 1}", m["terc"][t]) for t in range(3)]:
            v = O[h][k]; s = v["s"] * A / v["meas"]; v.update(meas=A, s=s, Z=(A - v["pred"]) / s)
    return O
CJ = os.path.join(HERE, "cache_smoke" if SMOKE else "cache"); os.makedirs(CJ, exist_ok=True)
signal.signal(signal.SIGTERM, lambda *a: (_ for _ in ()).throw(KeyboardInterrupt()))
def job(name, fs, cfg, run_ok=True):
    f = os.path.join(CJ, f"{name}_{fs}.json")
    if os.path.exists(f): return json.load(open(f))
    if not run_ok: return None
    to = os.path.join(CJ, f"tas_{name}_{fs}.json"); cfg = dict(cfg, out=to, w=W, here=HERE)
    t0 = time.time()
    try: R = run(fs, "fs", xfile(cfg), SH)
    except KeyboardInterrupt: sys.exit(75)
    O = dict(job=name, fs=fs, cfg={k: v for k, v in cfg.items() if k != "out"}, cells={ft: cellsf(R, ft) for ft in FEET2},
             xcop={ft: {k: R["footings"][ft][k] for k in ("mean", "rms")} for ft in FEET2}, seconds=time.time() - t0)
    if os.path.exists(to): O["tas"] = json.load(open(to)); os.remove(to)
    json.dump(O, open(f + ".tmp", "w"), default=float); os.replace(f + ".tmp", f); return O
xok = lambda x: abs(x["mean"]) <= 0.05 and x["rms"] <= 0.10

def zgrid(S, ft):
    """Z for every shell, key, h from Run S: meas and s from the base cells (data side), pred from the copied block."""
    base = S["cells"][ft]; Z = []
    for k in range(len(SHELLS)):
        zk = {}
        for h in HH:
            pr = S["tas"]["preds"][f"{ft}|{h}"][k]
            zk[h] = {key: (base[h][key]["meas"] - pr[key]) / base[h][key]["s"] for key in base[h]}
        Z.append(zk)
    return Z
def chi2_15(zk): return sum(v ** 2 for h in HH for v in zk[h].values())
def m3ok(zk): return all(zk[h]["G-OUT-M3"] <= 2 for h in HH)
def newfail(zk, z0): return sorted({key for h in HH for key in zk[h] if key != "G-OUT-M3" and abs(zk[h][key]) > 2 and abs(z0[h][key]) <= 2})

if __name__ == "__main__" and SMOKE:
    O = job("S", "0.034", dict(mode="S", shells=SHELLS, xshell=None)); C = O["cells"]["canonical"]
    print("smoke seconds", round(O["seconds"]), "M3 Z", [C[h]["G-OUT-M3"]["Z"] for h in HH], "copied block eta0 vs grader", max(abs(O["tas"]["preds"][f"canonical|{h}"][0][k] - C[h][k]["pred"]) for h in HH for k in C[h]))
    print("M3 pred by shell", [[O["tas"]["preds"][f"canonical|{h}"][k]["G-OUT-M3"] for k in range(3)] for h in HH], "n log", len(O["tas"]["log"]), "k1pipe rows", len(O["tas"]["k1pipe"]))
    sys.exit(0)
if __name__ == "__main__":
    rep_only = "report" in sys.argv[1:]
    if FB: say("ROUTE: D1's pre-registered analytic fallback (shell DeltaSigma from the thick closed form at the bin centres, centred, times the base's f_red); X-COP from Run X")
    say("TAS1 clusters: a gravitating shell at r_s = f_s r_ta, M_s = eta M_ta, in ZN4's grader (G-OUT-M3, 109 eRASS1 clusters, KiDS-1000); GS4 gas +0.005")
    say("Carl's idea (2026-12-08); the coordinating session's reading. kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing; changes no gate word.")
    say("Pins: all 8 sha256 match.")
    # ---------------- Run S per f*
    S = {}
    for fs in FSS:
        S[fs] = job("SA" if FB else "S", fs, dict(mode="A" if FB else "S", shells=SHELLS, xshell=None), run_ok=not rep_only)
        if S[fs] is None: raise SystemExit("Run S missing")
        say(f"[Run S f* {fs}] {len(SHELLS)} shells, {S[fs]['seconds']:.0f} s")
    # ---------------- K0
    Z4 = json.load(open(os.path.join(ZN4D, "zn4_results.json")))["runs"]; RT = {fs: json.load(open(os.path.join(RTG, "cache_jobs", f"BASE_{fs}.json"))) for fs in FSS}
    k0 = 0.0
    for fs in FSS:
        C4 = Z4[f"f* {fs}, gas +0.005"]["cells"]; C = S[fs]["cells"]["canonical"]
        d1 = max(abs(C[h][k]["pred"] - C4[h][k]["pred"]) for h in HH for k in C4[h]); d2 = max(abs(C[h]["G-OUT-M3"]["Z"] - C4[h]["G-OUT-M3"]["Z"]) for h in HH)
        d3 = max(abs(S[fs]["cells"]["alt"][h]["G-OUT-M3"]["Z"] - RT[fs]["cells"]["alt"][h]["G-OUT-M3"]["Z"]) for h in HH)
        d4 = max(abs(S[fs]["tas"]["preds"][f"{ft}|{h}"][0][k] - S[fs]["cells"][ft][h][k]["pred"]) for ft in FEET2 for h in HH for k in C[h])
        k0 = max(k0, d1, d2, d3, d4)
        say(f"K0 f* {fs}: grader preds vs ZN4 committed {d1:.1e}; G-OUT-M3 Z " + ", ".join(f"{h} {C[h]['G-OUT-M3']['Z']:+.6f}" for h in HH) + f" (ZN4 dZ {d2:.1e}); alt vs RTG13 BASE {d3:.1e}; copied pred block at eta 0 vs grader {d4:.1e}")
    if FB:
        ka = max(S[fs]["tas"]["kA"] for fs in FSS); say(f"K0 analytic route: dvecN rebuilt in the injection vs the grader's dvecN, max |d| {ka:.1e}"); k0 = max(k0, ka)
    K0 = k0 <= 1e-9; say(f"K0: {'PASS' if K0 else 'FAIL'} (line 1e-9; max {k0:.1e})")
    # ---------------- K1-pipe (cluster projection)
    sys.path.insert(0, HERE); import tas1_shell as TS
    MPCE_ = 3.0856775814913673e22
    worst = 0.0; rows = []
    for r in S["0.034"]["tas"]["k1pipe"]:
        RC = np.array(r["RC_mpc"]); cf = TS.dsig_thick(RC, r["rs_mpc"], r["Ms_msun"], W) / 1e12      # Msun/pc^2
        ref = r["Ms_msun"] / (math.pi * (RC * 1e6) ** 2); m = np.abs(RC / r["rs_mpc"] - 1) > 0.2
        e = np.abs(np.array(r["dsig_pipe"]) - cf)[m] / ref[m]; worst = max(worst, float(e.max()) if e.size else 0.0); rows.append((r["i"], r["rs_mpc"], float(e.max()) if e.size else float("nan"), int(m.sum())))
    K1P = worst <= 0.02
    say(f"K1-pipe cluster (X30 project_floor / dsig_from_sig / at_bins, shell alone as base+shell minus base, centred): worst |d| / (M_s / pi R^2) {worst:.4f} over {sum(x[3] for x in rows)} bin-radii clear of the shell -> {'PASS' if K1P else 'FAIL (pre-registered fallback applies)'}")
    for x in rows: say(f"    cluster {x[0]}, r_s {x[1]:.3f} Mpc: worst {x[2]:.4f} ({x[3]} bins)")
    # ---------------- grids, K2, fit
    Zg = {fs: {ft: zgrid(S[fs], ft) for ft in FEET2} for fs in FSS}
    kp = SHELLS.index(PLANT); k2ok = True
    for fs in FSS:
        for ft in FEET2:
            pr = S[fs]["tas"]["preds"]; base = S[fs]["cells"][ft]
            c2 = []
            for k in range(len(SHELLS)):
                c = 0.0
                for h in HH:
                    for key in base[h]: c += ((pr[f"{ft}|{h}"][kp][key] - pr[f"{ft}|{h}"][k][key]) / base[h][key]["s"]) ** 2
                c2.append(c)
            o = np.argsort(c2); rec = SHELLS[int(o[0])] == PLANT and c2[int(o[0])] == 0.0; k2ok &= rec
            say(f"K2 f* {fs} {ft}: planted (f_s {PLANT[0]}, eta {PLANT[1]}) -> recovered {SHELLS[int(o[0])]} chi2 {c2[int(o[0])]:.2e}; next best {SHELLS[int(o[1])]} chi2 {c2[int(o[1])]:.3f} -> {'PASS' if rec else 'FAIL'}")
    # ---------------- report the grid on G-OUT-M3
    for fs in FSS:
        for ft in FEET2:
            z0 = Zg[fs][ft][0]
            say(f"\nGrid f* {fs} [{ft}] G-OUT-M3 Z (h 0.672 / 0.686) by f_s (rows) and eta (columns {ETG}); eta 0: {z0['h0672']['G-OUT-M3']:+.2f} / {z0['h0686']['G-OUT-M3']:+.2f}")
            for a in FSG:
                say(f"  f_s {a:5.3f}: " + "  ".join(f"{Zg[fs][ft][SHELLS.index((a, b))]['h0672']['G-OUT-M3']:+6.2f}/{Zg[fs][ft][SHELLS.index((a, b))]['h0686']['G-OUT-M3']:+6.2f}" for b in ETG))
    # ---------------- candidates and Run X
    res = dict(K0=dict(max=k0, ok=K0), K1pipe=dict(worst=worst, ok=K1P, rows=rows), K2=k2ok, fits={}, runX={})
    def runX(sh, fs):
        nm = f"X_{sh[0]}_{sh[1]}"; return job(nm, fs, dict(mode="X", shells=[], xshell=list(sh)), run_ok=not rep_only)
    for fs in FSS:
        for ft in FEET2:
            Zl = Zg[fs][ft]; z0 = Zl[0]
            cand_a = [k for k in range(1, len(SHELLS)) if not newfail(Zl[k], z0)]
            pas = sorted([k for k in cand_a if m3ok(Zl[k])], key=lambda k: chi2_15(Zl[k])); rest = sorted(cand_a, key=lambda k: chi2_15(Zl[k]))
            order = (pas if pas else rest)[:8]; tried = []; fit = None
            for k in order:
                X = runX(SHELLS[k], fs)
                if X is None: tried.append((SHELLS[k], "not run")); continue
                xm = X["cells"][ft]; dz = max(abs(xm[h]["G-OUT-M3"]["Z"] - Zl[k][h]["G-OUT-M3"]) for h in HH); xo = xok(X["xcop"][ft])
                tried.append(dict(shell=SHELLS[k], chi2_15=chi2_15(Zl[k]), M3=[Zl[k][h]["G-OUT-M3"] for h in HH], xcop=X["xcop"][ft], xcop_pass=xo, dZ_runX_runS=dz))
                if xo and (FB or dz <= 1e-6): fit = k; break      # D3: (c) on the X30 route only
            best_any = min(range(1, len(SHELLS)), key=lambda k: max(Zl[k][h]["G-OUT-M3"] for h in HH))
            res["fits"][f"{fs}|{ft}"] = dict(n_admissible_a=len(cand_a), n_m3_pass_a=len(pas), tried=tried,
                fitted=(dict(shell=SHELLS[fit], chi2_15=chi2_15(Zl[fit]), chi2_15_eta0=chi2_15(z0), M3=[Zl[fit][h]["G-OUT-M3"] for h in HH], m3_pass=m3ok(Zl[fit]),
                             Z=Zl[fit]) if fit is not None else None),
                lowest_M3_any=dict(shell=SHELLS[best_any], M3=[Zl[best_any][h]["G-OUT-M3"] for h in HH], newfail=newfail(Zl[best_any], z0)))
            F = res["fits"][f"{fs}|{ft}"]
            say(f"\nFit f* {fs} [{ft}]: grid points with no new key failure: {len(cand_a)} of {len(SHELLS) - 1}; of those with G-OUT-M3 Z <= 2 in both h: {len(pas)}")
            for t in tried:
                if isinstance(t, tuple): say(f"    tried {t[0]}: {t[1]}"); continue
                say(f"    tried {t['shell']}: chi2_15 {t['chi2_15']:.2f}, M3 Z {t['M3'][0]:+.3f} / {t['M3'][1]:+.3f}, X-COP {t['xcop']['mean']:+.4f} / {t['xcop']['rms']:.4f} {'PASS' if t['xcop_pass'] else 'FAIL'}, Run X vs Run S dZ {t['dZ_runX_runS']:.1e}")
            if F["fitted"]: say(f"  FITTED (f_s, eta) = {F['fitted']['shell']}: chi2_15 {F['fitted']['chi2_15']:.2f} (eta 0: {F['fitted']['chi2_15_eta0']:.2f}); G-OUT-M3 Z {F['fitted']['M3'][0]:+.3f} / {F['fitted']['M3'][1]:+.3f} -> {'M3 line MET' if F['fitted']['m3_pass'] else 'M3 line NOT met'}")
            else: say("  no admissible fitted point among the candidates tried")
            la = F["lowest_M3_any"]; say(f"  lowest G-OUT-M3 anywhere on the grid (ignoring admissibility): {la['shell']} Z {la['M3'][0]:+.3f} / {la['M3'][1]:+.3f}; keys newly over 2 there: {la['newfail'] or 'none'}")
    # ---------------- MUTATE
    if FB:
        PH = runX((0.05, 0.5), "0.034")
        if PH is not None:
            dp = {ft: (PH["xcop"][ft]["mean"] - S["0.034"]["xcop"][ft]["mean"], PH["xcop"][ft]["rms"] - S["0.034"]["xcop"][ft]["rms"]) for ft in FEET2}
            cp = all(max(abs(dp[ft][0]), abs(dp[ft][1])) > 0.01 for ft in FEET2)
            say(f"POST HOC (D2) mutation (f_s 0.05, eta 0.5): X-COP change " + "; ".join(f"{ft} {dp[ft][0]:+.4f} / {dp[ft][1]:+.4f} (now {PH['xcop'][ft]['mean']:+.4f} / {PH['xcop'][ft]['rms']:.4f}, {'PASS' if xok(PH['xcop'][ft]) else 'FAIL'})" for ft in FEET2) + f" -> {'would be CAUGHT' if cp else 'NOT CAUGHT either'} (information only)")
            res["posthoc_mutate"] = dict(shell=(0.05, 0.5), d=dp, caught=cp, xcop=PH["xcop"])
    MX = runX(MUTATE_SHELL, "0.034")
    if MX is not None:
        dm = {ft: (MX["xcop"][ft]["mean"] - S["0.034"]["xcop"][ft]["mean"], MX["xcop"][ft]["rms"] - S["0.034"]["xcop"][ft]["rms"]) for ft in FEET2}
        caught = all(max(abs(dm[ft][0]), abs(dm[ft][1])) > 0.01 for ft in FEET2)
        say(f"\nMUTATE shell (f_s {MUTATE_SHELL[0]}, eta {MUTATE_SHELL[1]}) inside X-COP's radii: X-COP mean / rms change " + "; ".join(f"{ft} {dm[ft][0]:+.4f} / {dm[ft][1]:+.4f} (now {MX['xcop'][ft]['mean']:+.4f} / {MX['xcop'][ft]['rms']:.4f})" for ft in FEET2) + f" -> {'CAUGHT' if caught else 'NOT CAUGHT'}")
        res["MUTATE"] = dict(shell=MUTATE_SHELL, d=dm, caught=caught, xcop=MX["xcop"])
        # the shell-theorem side: at the fitted shells X-COP must equal eta 0 when r_s lies beyond X-COP's radii (reported)
    # ---------------- cluster leg
    legs = {}
    for ft in FEET2:
        ok = {fs: bool(res["fits"][f"{fs}|{ft}"]["fitted"] and res["fits"][f"{fs}|{ft}"]["fitted"]["m3_pass"]) for fs in FSS}
        legs[ft] = dict(per_fs=ok, passes=any(ok.values())); say(f"CLUSTER LEG [{ft}]: " + ", ".join(f"f* {fs} {'PASSES' if v else 'fails'}" for fs, v in ok.items()) + f" -> {'PASSES' if any(ok.values()) else 'FAILS'}")
    res["legs"] = legs; res["xcop_eta0"] = {fs: S[fs]["xcop"] for fs in FSS}; res["shells"] = SHELLS; res["grid_fs"] = FSG; res["grid_eta"] = ETG
    res["log_M3"] = {k: v for k, v in S["0.034"]["tas"]["log"].items() if v["terc"] == 2}
    tg = "tas1_clusters_fallback" if FB else "tas1_clusters"; res["route"] = "analytic (D1)" if FB else "X30"
    json.dump(res, open(os.path.join(HERE, tg + ".json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, tg + ".out"), "w").write("\n".join(OUT) + "\n")
