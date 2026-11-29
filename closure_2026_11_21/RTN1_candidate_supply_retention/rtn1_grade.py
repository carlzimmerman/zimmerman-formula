#!/usr/bin/env python3
"""RTN1 grader (FROZEN_CRITERIA.md, sha256 in FROZEN_SHA256.txt): known answers KA1-KA3, the D_k table against the
retained fraction F_b, the words, the MUTATE twin (M1 supply x 4, M2 x 1/4, M3 RRG1's reference supply).
  nice -n 19 python3 -I -B rtn1_grade.py -> rtn1_grade.json / .out, rtn1_grade_MUTATE.out
SRH1's srh1_lens.py prefix is executed read-only from its own path (RRG1's pattern) for KA3 only.
Cold dark energy is a gravitating field component, never a particle. Footings never pooled.
Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math, io, contextlib, glob, time, warnings
warnings.filterwarnings("ignore")
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
RUNS = os.path.join(HERE, "runs")
RRG = json.load(open(os.path.join(REPO, "closure_2026_11_21", "RRG1_rearrangement_budget", "rrg1_budget.json")))["rows"]
CSD = os.path.join(REPO, "closure_2026_11_14", "CSD1_charge_delivery_at_the_caustic", "runs", "csd1_canonical_M10.45_N2400_A11.3_lawoff.json")
XJ1 = os.path.join(REPO, "closure_2026_11_14", "XJ1_exact_junction_zero_velocity_surface")
FOOTS = ("canonical", "alt"); KIDS = (9.4, 10.45, 10.7, 10.9); ZS = (0.0, 0.3); KS = (2, 3)
XNAT = 5.41; FB_LO, FB_HI = 0.0909, 1.0; LO, HI = 0.794, 1.26
FBG = np.geomspace(FB_LO, FB_HI, 400)
T0 = time.time(); OUT, MOUT = [], []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
def PM(*a):
    s = " ".join(str(x) for x in a); print("[MUTATE] " + s, flush=True); MOUT.append(s)
def Xlaw(x): return (math.sqrt(1 + 4 * x * x) - 1) / 2
def rkey(ft, z, k, lM): return f"{ft}|z{z}|k{k}|{lM}"
RES = dict(lane="RTN1", criteria_sha256=open(os.path.join(HERE, "FROZEN_SHA256.txt")).read().split()[0], known_answers={},
           note="Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
P(f"RTN1 grader; criteria sha256 {RES['criteria_sha256']}")

# ---------------- KA1: MBS1's primary D range from its own inputs
ka1 = {}
for ft in FOOTS:
    D = [RRG[rkey(ft, z, k, lM)]["C_R_k"] / Xlaw(RRG[rkey(ft, z, k, lM)]["x_k"]) for z in ZS for k in KS for lM in KIDS]
    ka1[ft] = [min(D), max(D)]
ok1 = (abs(ka1["canonical"][0] - 0.780) <= 1e-3 and abs(ka1["canonical"][1] - 1.423) <= 1e-3 and
       abs(ka1["alt"][0] - 0.708) <= 1e-3 and abs(ka1["alt"][1] - 1.287) <= 1e-3)
RES["known_answers"]["KA1"] = dict(range=ka1, pass_=bool(ok1))
P(f"KA1 MBS1 D range from rrg1_budget.json: canonical {ka1['canonical'][0]:.4f}-{ka1['canonical'][1]:.4f} (0.780-1.423), "
  f"alt {ka1['alt'][0]:.4f}-{ka1['alt'][1]:.4f} (0.708-1.287) -> {'PASS' if ok1 else 'FAIL'}")

# ---------------- KA2: CSD1's 59.32 and its caustic series
k2 = json.load(open(os.path.join(RUNS, "rtn1_canonical_M10.45_A11.3_N2400.json"))); c2 = json.load(open(CSD))
S1, S2 = np.array(k2["series"], float), np.array(c2["series"], float)[:, :8]
same_rows = S1.shape == S2.shape
dser = float(np.max(np.abs(S1[:, 5:8] - S2[:, 5:8]) / np.maximum(np.abs(S2[:, 5:8]), 1e-30))) if same_rows else float("inf")
qta = k2["charge_turned_around_over_Mb"]
ok2 = abs(qta / 59.3215 - 1) <= 1e-4 and dser <= 1e-9
RES["known_answers"]["KA2"] = dict(Q_ta=qta, csd1_Q_ta=c2["charge_turned_around_over_Mb"], series_R123_max_rel=dser, pass_=bool(ok2))
P(f"KA2 law-off turned-around charge {qta:.6f} M_b (CSD1 {c2['charge_turned_around_over_Mb']:.6f}; record 59.32); "
  f"R_1..R_3 series vs CSD1's stored run max rel {dser:.1e} -> {'PASS' if ok2 else 'FAIL'}")

# ---------------- KA3: two RRG1 rows recomputed (SRH1 prefix, read-only)
SRC = os.path.join(REPO, "closure_2026_11_10", "SRH1_settled_radius_history", "srh1_lens.py"); code = open(SRC).read()
S = {"__file__": SRC, "__name__": "srh1_lens_lib"}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(code[:code.index("# ---------------- runs, checkpointed\n")], SRC, "exec"), S)
halo, Mph, m_nfw = S["halo"], S["Mph"], S["m_nfw"]; KPC = 3.0857e19
def xj_at(ft, lM, z, col):
    Sr = np.array(json.load(open(os.path.join(XJ1, "shells", f"xj1_shells_{ft}_M{lM:g}.json")))["series"]); o = np.argsort(Sr[:, 1])
    return float(np.interp(z, Sr[o, 1], Sr[o, col]))
ok3 = True; rows3 = []
for ft, z, k, lM, pr in (("canonical", 0.0, 2, 10.45, ("14.664", "15.315", "1.081")), ("alt", 0.3, 3, 10.9, ("8.640", "10.495", "1.287"))):
    Xs, xs, xta, xf, rM = halo(ft, lM, z); Rk = xj_at(ft, lM, z, {2: 6, 3: 7}[k]); xk = Rk * KPC / rM
    crk = Xs * float(m_nfw(min(xk, xta) / xs)) / float(m_nfw(xta / xs)); sk = crk / min(float(Mph(xk)), Xs)
    r = RRG[rkey(ft, z, k, lM)]
    good = (f"{xk:.3f}", f"{crk:.3f}", f"{sk:.3f}") == pr and abs(xk / r["x_k"] - 1) <= 1e-9 and abs(crk / r["C_R_k"] - 1) <= 1e-9
    ok3 &= good; rows3.append(dict(footing=ft, z=z, k=k, logMb=lM, x_k=xk, C_R=crk, s_k=sk, printed=pr, pass_=bool(good)))
    P(f"KA3 RRG1 row [{ft}] z {z} k {k} log M_b {lM}: x_k {xk:.3f} C_R {crk:.3f} s_k {sk:.3f} (printed {' / '.join(pr)}) -> {'PASS' if good else 'FAIL'}")
RES["known_answers"]["KA3"] = dict(rows=rows3, pass_=bool(ok3))
KA_OK = all(v["pass_"] for v in RES["known_answers"].values())
P(f"known answers: {'ALL PASS' if KA_OK else 'FAILURE -> lane NO VERDICT'}  [{time.time() - T0:.0f} s]")

# ---------------- supply per run and cell
def runs_of(ft, lM):
    rs = []
    for f in sorted(glob.glob(os.path.join(RUNS, f"rtn1_{ft}_M{lM:g}_A*_N1200.json"))):
        j = json.load(open(f)); z = np.load(f[:-5] + ".npz"); rs.append((j, z))
    return sorted(rs, key=lambda p: p[0]["A"])
def snapkey(z): return "z0.3" if z == 0.3 else "end"
TAB = {}
for ft in FOOTS:
    for lM in KIDS:
        for j, npz in runs_of(ft, lM):
            Fb = XNAT / j["charge_turned_around_over_Mb"]; ser = np.array(j["series"], float); Mb = 10 ** lM
            for z in ZS:
                sk = snapkey(z); r, dM, nh = npz[f"{sk}_r"], npz[f"{sk}_dM"], npz[f"{sk}_nhit"]; meta = j["snap_meta"][sk]
                io_ = np.argmin(np.abs(ser[:, 1] - meta["z"]))
                for k in KS:
                    row = RRG[rkey(ft, z, k, lM)]; Rk = row["R_k_kpc"]; dem = Xlaw(row["x_k"])
                    inside = r < Rk
                    Qin = float(dM[inside].sum()) / Mb; Qin_k = float(dM[inside & (nh >= k)].sum()) / Mb
                    Qconv = float(dM[nh >= k].sum()) / Mb; bg = (4 * math.pi / 3) * meta["nbar"] * Rk ** 3 / Mb
                    TAB.setdefault((ft, z, k, lM), []).append(dict(A=j["A"], Q_ta=j["charge_turned_around_over_Mb"], F_b=Fb, z_snap=meta["z"],
                        R_k_kpc=Rk, x_k=row["x_k"], C_law=dem, D=Qin / dem, D_kcrossed_inside=Qin_k / dem, D_conv=Qconv / dem,
                        D_exc=(Qin - bg) / dem, R_k_own_kpc=float(ser[io_, 4 + k]), R_fold_own_kpc=float(ser[io_, 2]),
                        R_ta_own_kpc=float(ser[io_, 3]), s_ref=row["s_k"]))

def interp_logD(pts, key, fb, mult=1.0):
    """log D vs log F_b, linear between runs, linear extrapolation from the end pairs."""
    x = np.log([p["F_b"] for p in pts]); y = np.log([max(p[key] * mult, 1e-30) for p in pts]); o = np.argsort(x); x, y = x[o], y[o]
    lf = np.log(np.atleast_1d(fb)); out = np.interp(lf, x, y)
    lo = lf < x[0]; hi = lf > x[-1]
    out[lo] = y[0] + (y[1] - y[0]) / (x[1] - x[0]) * (lf[lo] - x[0]); out[hi] = y[-1] + (y[-1] - y[-2]) / (x[-1] - x[-2]) * (lf[hi] - x[-1])
    return np.exp(out)

def grade(ft, key="D", mult=1.0, ref=False):
    cells = [(z, k, lM) for z in ZS for k in KS for lM in KIDS]
    Dg = np.array([[TAB[(ft, z, k, lM)][0]["s_ref"]] * len(FBG) if ref else interp_logD(TAB[(ft, z, k, lM)], key, FBG, mult) for z, k, lM in cells])
    D1 = Dg[:, -1]
    inband = np.all((Dg >= LO) & (Dg <= HI), axis=0); noshort = np.all(Dg >= LO, axis=0)
    if np.all((D1 >= LO) & (D1 <= HI)): w = "SUPPLY SUFFICES WITHOUT LCDM RETENTION"
    elif not noshort.any(): w = "SUPPLY SHORT"
    else: w = "DEPENDS ON RETENTION"
    win = [float(FBG[inband].min()), float(FBG[inband].max())] if inband.any() else None
    nsw = [float(FBG[noshort].min()), float(FBG[noshort].max())] if noshort.any() else None
    return dict(word=w, window_all_in_band=win, window_none_short=nsw, D_at_Fb1=[float(D1.min()), float(D1.max())],
                D_at_Fb_lo=[float(Dg[:, 0].min()), float(Dg[:, 0].max())], n_short_at_Fb_lo=int(np.sum(Dg[:, 0] < LO)),
                n_short_at_Fb1=int(np.sum(D1 < LO)), D_grid_min_max=[float(Dg.min()), float(Dg.max())])

def fbstar(pts, key="D"):
    """F_b at which D = 1 (log-log, extrapolated if outside the runs)."""
    x = np.log([p["F_b"] for p in pts]); y = np.log([p[key] for p in pts]); o = np.argsort(x); x, y = x[o], y[o]
    if y[0] >= 0 >= y[-1] or y[0] <= 0 <= y[-1]:
        i = np.where(np.diff(np.sign(y)) != 0)[0][0]; return float(np.exp(x[i] - y[i] * (x[i + 1] - x[i]) / (y[i + 1] - y[i]))), "bracketed"
    if y[0] < 0: return float(np.exp(x[0] - y[0] * (x[1] - x[0]) / (y[1] - y[0]))), "extrapolated below the lowest F_b run"
    return float(np.exp(x[-1] - y[-1] * (x[-1] - x[-2]) / (y[-1] - y[-2]))), "extrapolated above F_b = 1"

RES["cells"] = {f"{ft}|z{z}|k{k}|{lM}": v for (ft, z, k, lM), v in TAB.items()}
RES["words"] = {}; RES["words_secondary_conv"] = {}; RES["Fb_star"] = {}
for ft in FOOTS:
    P(f"\n=== [{ft}] D_k = Q_in(< R_k) / X(x_k) per run (F_b = 5.41 M_b / Q_ta of the run); R_k = RRG1's (XJ1 law-on) ===")
    P("  z  k  logMb | R_k kpc | C_law | " + " | ".join(f"F_b {p['F_b']:.3f}" for p in TAB[(ft, 0.0, 2, 10.45)]) + " | D_conv at F_b 0.091 | in & k-crossed | own R_k kpc | F_b* (D=1)")
    for z in ZS:
        for k in KS:
            for lM in KIDS:
                pts = TAB[(ft, z, k, lM)]; lo = min(pts, key=lambda p: abs(p["F_b"] - 0.0909))
                fs, how = fbstar(pts); RES["Fb_star"][f"{ft}|z{z}|k{k}|{lM}"] = [fs, how]
                P(f"  {z:.1f} {k} {lM:5.2f} | {pts[0]['R_k_kpc']:6.1f} | {pts[0]['C_law']:6.2f} | " + " | ".join(f"{p['D']:.3f}" for p in pts)
                  + f" | {lo['D_conv']:.3f} | {lo['D_kcrossed_inside']:.3f} | {lo['R_k_own_kpc']:6.1f} | {fs:.4f} ({how})")
    g = grade(ft); RES["words"][ft] = g; gc = grade(ft, "D_conv"); RES["words_secondary_conv"][ft] = gc
    P(f"[{ft}] PRIMARY WORD: {g['word']} | D at F_b 1: {g['D_at_Fb1'][0]:.3f}-{g['D_at_Fb1'][1]:.3f} ({g['n_short_at_Fb1']}/16 short) | "
      f"D at F_b 0.0909: {g['D_at_Fb_lo'][0]:.3f}-{g['D_at_Fb_lo'][1]:.3f} ({g['n_short_at_Fb_lo']}/16 short) | window all in band {g['window_all_in_band']} | none short {g['window_none_short']}")
    P(f"[{ft}] secondary (D_conv, charge crossed k times anywhere; reported): {gc['word']} | D_conv at F_b 1: {gc['D_at_Fb1'][0]:.3f}-{gc['D_at_Fb1'][1]:.3f} | "
      f"at 0.0909: {gc['D_at_Fb_lo'][0]:.3f}-{gc['D_at_Fb_lo'][1]:.3f} ({gc['n_short_at_Fb_lo']}/16 short) | window {gc['window_all_in_band']} | none short {gc['window_none_short']}")
    fsv = [RES["Fb_star"][f"{ft}|z{z}|k{k}|{lM}"][0] for z in ZS for k in KS for lM in KIDS]
    P(f"[{ft}] F_b* (D_k = 1) over the 16 cells: {min(fsv):.4f}-{max(fsv):.4f}; Q_ta = 5.41/F_b* = {XNAT / max(fsv):.1f}-{XNAT / min(fsv):.1f} M_b")

# resolution: N 1200 vs N 2400 at canonical 10.45, A 11.3
npz2 = np.load(os.path.join(RUNS, "rtn1_canonical_M10.45_A11.3_N2400.npz")); res_rows = []
for z in ZS:
    for k in KS:
        row = RRG[rkey("canonical", z, k, 10.45)]; sk = snapkey(z)
        d2 = float(npz2[f"{sk}_dM"][npz2[f"{sk}_r"] < row["R_k_kpc"]].sum()) / 10 ** 10.45 / Xlaw(row["x_k"])
        d1 = [p for p in TAB[("canonical", z, k, 10.45)] if p["A"] == 11.3][0]["D"]; res_rows.append((z, k, d1, d2))
P("\nresolution (canonical 10.45, A 11.3): " + "; ".join(f"z {z} k {k}: N1200 {a:.4f} / N2400 {b:.4f} ({100 * (a / b - 1):+.1f} %)" for z, k, a, b in res_rows))
RES["resolution"] = res_rows

# ---------------- MUTATE
RES["mutate"] = {}
for ft in FOOTS:
    m1, m2, m3 = grade(ft, mult=4.0), grade(ft, mult=0.25), grade(ft, ref=True)
    main = RES["words"][ft]["word"]
    appl = "M1" if main == "SUPPLY SHORT" else "M2"; mw = (m1 if appl == "M1" else m2)["word"]
    bites = mw != main
    RES["mutate"][ft] = dict(M1=m1, M2=m2, M3=m3, applicable=appl, bites=bool(bites))
    PM(f"[{ft}] main {main}; M1 (supply x4) {m1['word']} (window {m1['window_all_in_band']}); M2 (x1/4) {m2['word']}; "
       f"applicable {appl} -> {'BITES' if bites else 'DOES NOT BITE'}; M3 (RRG1 reference supply) {m3['word']}, D {m3['D_grid_min_max'][0]:.3f}-{m3['D_grid_min_max'][1]:.3f}")
BITE = all(v["bites"] for v in RES["mutate"].values())
RES["lane_word"] = ({ft: RES["words"][ft]["word"] for ft in FOOTS} if (KA_OK and BITE) else "NO VERDICT")
P(f"\nLANE WORD: {RES['lane_word']}  (known answers {'pass' if KA_OK else 'FAIL'}; MUTATE {'bites' if BITE else 'does not bite'})")
P("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
json.dump(RES, open(os.path.join(HERE, "rtn1_grade.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "rtn1_grade.out"), "w").write("\n".join(OUT) + "\n")
open(os.path.join(HERE, "rtn1_grade_MUTATE.out"), "w").write("\n".join(MOUT) + "\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.\n")
