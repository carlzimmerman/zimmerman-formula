#!/usr/bin/env python3
"""HSX5 Q3(c): model A graded with ONE Galactic field for G1, G2 and G3, against the G2 band recomputed at that field with the
band's own solver (hsx5_band.py -> hsx5_band_<field>.out).  python3 hsx5_field.py canonical|alt [MUTATE]
Machinery copied from SHO31's sho31_g2.py: the committed estimator (SFA1 preamble: ARA6 bins, TWR1 pipeline) exec'd
read-only from its text; the boost table from SHO31's own solver (copied as hsx5_own.py). Record's settings only: S4 (4
populations) and EXT (16). MUTATE: the band of 2.32 is used at every field (the wrong field for the band): the word at 1.778
must change -> exit 1."""
import os, sys, json, math, time, io, contextlib, re
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", "..")); sys.path.insert(0, HERE)
import numpy as np, hsx5_own as own
from scipy.interpolate import RegularGridInterpolator
FT = sys.argv[1]; MUT = "MUTATE" in sys.argv; K = {"canonical": "can", "alt": "alt"}[FT]; TAG = f"{FT}{'_MUTATE' if MUT else ''}"
SRCP = os.path.join(REPO, "closure_2026_12_08/SFA1_symmetric_filter_action/sfa1.py"); src = open(SRCP).read()
pre = src[:src.index("# ================================================================================================ STAGE 1 (controls only)")]
argv = sys.argv; sys.argv = [SRCP, "stage1"]; ns = {"__file__": SRCP, "__name__": "sfa1_pre"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(pre, "sfa1.py:preamble", "exec"), ns)
sys.argv = argv
OUT = []; FAILS = list(ns["FAILS"]); T0 = time.time()
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(n, ok, m):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
    if not ok: FAILS.append(n)
A0 = ns["A0"][FT]; KAU = ns["KAU"]; popF = ns["popF"]; PL = ns["PL"]; GP, MSP = ns["GP"], ns["MSP"]; fit = ns["fit"]; vt = ns["vt_custom"]; BAND_REC = ns["BAND"][FT]
check("record_controls", not ns["FAILS"], "the record's own pins and replay controls pass inside this run")
SETS = {"S4": ns["SAVED"][FT], "EXT": ns["EXT"]}

# ------------------------------------------------------------------ bands from the band solver's own runs
def band_of(g):
    t = open(os.path.join(HERE, f"hsx5_band_{g}.out")).read()
    m = re.findall(r"REGISTERED BAND \(debiased\): total-mass FLOOR ([0-9.]+) \+- ([0-9.]+) \(6-seed centre ([0-9.]+)\)  to  benchmark-corrected TOP ([0-9.]+) \+- ([0-9.]+) \(6-seed centre ([0-9.]+)\)", t)
    assert len(m) == 2, g; r = m[0] if FT == "canonical" else m[1]
    return (float(r[0]), float(r[3])), (float(r[2]), float(r[5]))
FIELDS = ("1.778", "1.90", "2.32"); BANDS = {g: band_of(g) for g in FIELDS}
check("band_control", abs(BANDS["1.778"][0][0] - BAND_REC[0]) < 1e-4 and abs(BANDS["1.778"][0][1] - BAND_REC[1]) < 1e-4,
      f"the band solver's copy at 1.778 returns the registered band {BANDS['1.778'][0]} = {BAND_REC}")
for g in FIELDS: P(f"  band at {g}e-10 (base seeds, the registered construction): {BANDS[g][0][0]:.4f} to {BANDS[g][0][1]:.4f}; 6-seed centres {BANDS[g][1][0]:.4f} to {BANDS[g][1][1]:.4f}")
if MUT: BANDS = {g: BANDS["2.32"] for g in FIELDS}; P("  MUTATE: the band of 2.32 is used at every field")

# ------------------------------------------------------------------ SHO31's boost table and estimator call (copied)
XO = np.geomspace(1e-2, 3e2, 150); XI = np.geomspace(0.25, 4.0, 25); TC = {}
def table(gext, a0):
    ye = own.newt_of_total(gext / a0); T = np.array([own.boost(XO, xi, ye, npd=40, nmu=64) for xi in XI])
    return RegularGridInterpolator((np.log(XI), np.log(XO)), T, method="cubic")
def dense(R):
    a = np.linspace(math.log(XI[0]), math.log(XI[-1]), 200); b = np.linspace(math.log(XO[0]), math.log(XO[-1]), 900); M = np.meshgrid(a, b, indexing="ij")
    return RegularGridInterpolator((a, b), R(np.column_stack([M[0].ravel(), M[1].ravel()])).reshape(200, 900))
def gam(pop, ell, gext, a0, G_, MS_):
    k = (gext, a0)
    if k not in TC: TC[k] = dense(table(*k))
    xi = ell * KAU / np.sqrt(G_ * pop["Mt"] * MS_ / a0); x = (pop["g_true"] / a0) ** -0.5
    return 1 + TC[k](np.column_stack([np.log(np.clip(xi, XI[0], XI[-1])), np.log(np.clip(x, XO[0], XO[-1]))]))
def run(ell, gext):
    g = gam(popF, ell, gext, A0, PL["G"], PL["MSUN"]); t = ns["template"](g, FT); c = float(ns["chi2"](t)); r = dict(ell=ell, gext=gext, chi2=c)
    for s in ("S4", "EXT"):
        st = 0 if s == "S4" else 1
        r[s] = float(np.mean([fit(FT, vt(p, np.sqrt(np.maximum(gam(p, ell, gext, A0, GP, MSP), 0))), p, np.random.default_rng([20261208, 0 if FT == "canonical" else 1, k, st])) for k, p in enumerate(SETS[s])]))
    so = own.solar(K, ell, gext, "actual"); r.update(Q2=so["Q2"], Saturn=so["Saturn"], Mars=so["Mars"]); return r
REC = {"canonical": (6.978, 12.404, 1.1631, 1.1670), "alt": (7.234, 13.279, 1.2194, 1.1972)}[FT]
r0 = run(REC[0], 1.9e-10); check("reproduces_record", abs(r0["chi2"] - REC[1]) < 0.02 and abs(r0["S4"] - REC[2]) < 0.0013 and abs(r0["EXT"] - REC[3]) < 0.0013, f"SHO25's length at 1.90: chi2 {r0['chi2']:.3f}, S4 {r0['S4']:.4f}, EXT {r0['EXT']:.4f}; record {REC[1:]}")

if "VERIFY" in sys.argv:   # direct runs at the interpolated strip edges: python3 hsx5_field.py <footing> VERIFY <field> <l1,l2,...>
    g = sys.argv[sys.argv.index("VERIFY") + 1]; lo, hi = BANDS[g][0]
    for l in (float(x) for x in sys.argv[sys.argv.index("VERIFY") + 2].split(",")):
        r = run(l, float(g) * 1e-10); ok = lo <= r["S4"] <= hi and lo <= r["EXT"] <= hi and r["chi2"] <= 14.067 and r["Q2"] <= own.PARK and max(r["Saturn"], r["Mars"]) <= 1
        P(f"  VERIFY [{FT}] field {g} l {l:.3f} kAU: S4 {r['S4']:.4f} EXT {r['EXT']:.4f} (band {lo:.4f}-{hi:.4f}) chi2 {r['chi2']:.2f} Q2 {r['Q2']:.2e} Saturn {r['Saturn']:.3f} -> {'ALL PASS' if ok else 'fails'}")
    open(os.path.join(HERE, f"hsx5_field_{FT}_verify_{g}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(0)
ELLS = np.round(np.arange(5.5, 9.501, 0.25), 3); RES = {}; WORD = {}
for g in FIELDS:
    ge = float(g) * 1e-10; lo, hi = BANDS[g][0]; rows = [run(float(l), ge) for l in ELLS]; RES[g] = rows
    P(f"\n== [{FT}] one field {g}e-10 for G1, G2 and G3; band {lo:.4f} to {hi:.4f}; bins line 14.067; Q2 line {own.PARK:.1e}; Saturn, Mars <= 1")
    for r in rows:
        ok = dict(S4=lo <= r["S4"] <= hi, EXT=lo <= r["EXT"] <= hi, bins=r["chi2"] <= 14.067, G1=r["Q2"] <= own.PARK, G3=max(r["Saturn"], r["Mars"]) <= 1)
        r["ok"] = ok; r["all"] = all(ok.values())
        P(f"  l {r['ell']:5.2f} kAU | S4 {r['S4']:.4f}{'*' if ok['S4'] else ' '} EXT {r['EXT']:.4f}{'*' if ok['EXT'] else ' '} chi2 {r['chi2']:6.2f}{'*' if ok['bins'] else ' '} | Q2 {r['Q2']:.2e}{'*' if ok['G1'] else ' '} | Saturn {r['Saturn']:.3f}{'*' if ok['G3'] else ' '} | {'ALL' if r['all'] else ''}")
    # strip edges by linear interpolation of each margin between grid points
    L = np.array([r["ell"] for r in rows]); fine = np.arange(L[0], L[-1] + 1e-9, 0.005)
    ip = lambda key: np.interp(fine, L, [r[key] for r in rows])
    S4, EX, C2, Q2, SA, MA = ip("S4"), ip("EXT"), ip("chi2"), ip("Q2"), ip("Saturn"), ip("Mars")
    okf = (S4 >= lo) & (S4 <= hi) & (EX >= lo) & (EX <= hi) & (C2 <= 14.067) & (Q2 <= own.PARK) & (SA <= 1) & (MA <= 1)
    strip = (float(fine[okf].min()), float(fine[okf].max())) if okf.any() else None
    contiguous = bool(okf.any()) and int(np.sum(np.diff(okf.astype(int)) == 1) + (1 if okf[0] else 0)) == 1
    w = "CONSISTENT PASS" if strip else "NO LENGTH"; WORD[g] = dict(word=w, strip=strip, contiguous=contiguous, band=(lo, hi))
    sat_floor = float(fine[SA <= 1].min()) if (SA <= 1).any() else None
    P(f"  WORD [{FT}] field {g}: {w}" + (f"; strip {strip[0]:.2f} to {strip[1]:.2f} kAU (width {strip[1]-strip[0]:.2f}, {100*(strip[1]-strip[0])/np.mean(strip):.1f} per cent){'' if contiguous else ' (not contiguous)'}" if strip else "")
      + (f"; Saturn floor {sat_floor:.2f} kAU" if sat_floor else "; Saturn fails at every length"))
json.dump(dict(bands={g: BANDS[g] for g in FIELDS}, words=WORD, rows=RES), open(os.path.join(HERE, f"hsx5_field_{TAG}.json"), "w"), indent=1, default=float)
if MUT:
    base = json.load(open(os.path.join(HERE, f"hsx5_field_{FT}.json")))["words"]
    for g in FIELDS: P(f"  MUTATE {g}: {base[g]['word']} {base[g]['strip']} -> {WORD[g]['word']} {WORD[g]['strip']}")
    check("mutate_word_1.778_unchanged", base["1.778"]["word"] == WORD["1.778"]["word"], "the band of the wrong field leaves the word at 1.778 unchanged (must FAIL: the test bites)")
import resource
P(f"peak memory {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024**3:.2f} GB; {len(FAILS)} FAIL {FAILS}; {time.time()-T0:.0f} s")
open(os.path.join(HERE, f"hsx5_field_{TAG}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if FAILS else 0)
