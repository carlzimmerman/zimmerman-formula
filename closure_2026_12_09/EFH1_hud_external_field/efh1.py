"""EFH1 step 0: the external-field bound on the HUD deficit (G10c).  Spec: FROZEN_CRITERIA.md (origin 8d0075caf6).

Graded object: form B's law plus the EFE its action's static limit forces (exact AQUAL, mu = x/(1+x), uniform external
field; EFR1's R1).  Solver: EFR1's D10 Solver2D (read only, Lam = 0).  No network.  Adopts nothing; changes no gate word;
kappa = 1/2 and 5.41 FITTED; footings never pooled.

Usage: OMP_NUM_THREADS=1 nice -n 15 python3 -I -B efh1.py [MUTATE]  ->  efh1[_MUTATE].out / .json
"""
import os, sys, csv, json, math, io, contextlib, resource
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(REPO, "doors_push_2026_10_22", "D10_native_Lstar"))
import d10_solver as S  # noqa: E402  (read only)

MUT = len(sys.argv) > 1 and sys.argv[1] == "MUTATE"
TAG = "efh1_MUTATE" if MUT else "efh1"
OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(s)
CHK = {}
def check(k, ok, msg):
    CHK[k] = dict(ok=bool(ok), msg=msg); P(f"{k} {'PASS' if ok else 'FAIL'}  {msg}")

A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
FOOTS = ("canonical", "alt")
G, MSUN, KPC = 6.674e-11, 1.989e30, 3.0857e19
RSTAR = 4.0
GP4 = float(S.plummer_gN(RSTAR, 1.0))          # Plummer Newtonian field at r* per unit y_P
LINES = (-0.10, 0.0)

def nu(y):
    y = np.maximum(np.asarray(y, float), 1e-300); return 0.5 + np.sqrt(0.25 + 1.0 / y)
def y_from_nu(n):
    n = np.asarray(n, float); d = (n - 0.5) ** 2 - 0.25
    return np.where(d > 0, 1.0 / np.maximum(d, 1e-300), np.inf)

# ------------------------------------------------------------------ exact solve and table
GRID = S.Grid2D(nper=24, Nt=16)
def g_mono(yR, xe):
    sv = S.Solver2D(GRID, yR / GP4, 0.0 if xe <= 0 else xe, 0.0, isolated=(xe <= 0))
    U, res, it = sv.solve(tol=1e-10); rf, gr = sv.field_monopole()
    return float(np.exp(np.interp(math.log(RSTAR), np.log(rf), np.log(np.abs(gr))))), float(res)

YG = np.geomspace(1e-3, 3.0, 13)
XG = np.geomspace(1e-3, 30.0, 25)
P("# EFH1 step 0: AQUAL + EFE bound on the HUD deficit" + ("  [MUTATE: reference fields x 1000]" if MUT else ""))
LS = np.zeros((len(YG), len(XG)))           # log10 S(y, x_e)
ISO = np.zeros(len(YG)); RESMAX = 0.0
for i, yR in enumerate(YG):
    g0, r0 = g_mono(yR, 0.0); ISO[i] = g0; RESMAX = max(RESMAX, r0)
    for j, xe in enumerate(XG):
        g1, r1 = g_mono(yR, xe); LS[i, j] = math.log10(g1 / g0); RESMAX = max(RESMAX, r1)
P(f"table: {len(YG)} y x {len(XG)} x_e exact AQUAL + EFE solves; max scaled residual {RESMAX:.1e}")
LYG, LXG = np.log10(YG), np.log10(XG)

def logS(yR, xe):
    """bilinear in (log y, log x_e); x_e below the grid -> linear in x_e toward 0; y clamped to the grid (flagged)."""
    ly = min(max(math.log10(yR), LYG[0]), LYG[-1])
    i = min(max(np.searchsorted(LYG, ly) - 1, 0), len(LYG) - 2); t = (ly - LYG[i]) / (LYG[i + 1] - LYG[i])
    col = (1 - t) * LS[i] + t * LS[i + 1]
    if xe <= 0: return 0.0
    if xe < XG[0]: return float(col[0] * xe / XG[0])
    lx = min(math.log10(xe), LXG[-1])
    return float(np.interp(lx, LXG, col))

def x_need(yR, dlaw, L):
    """smallest total external field (a0) with dlaw - logS >= L; inf if beyond the grid."""
    if dlaw >= L: return 0.0
    if dlaw - logS(yR, XG[-1]) < L: return math.inf
    lo, hi = -6.0, LXG[-1]
    for _ in range(80):
        m = 0.5 * (lo + hi)
        if dlaw - logS(yR, 10 ** m) >= L: hi = m
        else: lo = m
    return 10 ** hi

def qumond_alg_logS(yR, xe, nth=181):
    """algebraic QUMOND cross-check: monopole of the radial component, e_N nu(e_N) = x_e."""
    if xe <= 0: return 0.0
    lo, hi = 1e-12, xe
    for _ in range(200):
        m = math.sqrt(lo * hi)
        if m * float(nu(m)) > xe: hi = m
        else: lo = m
    eN = math.sqrt(lo * hi)
    c = np.linspace(-1, 1, nth)                                  # cos(angle between r-hat and e-hat)
    gx = yR * np.sqrt(1 - c * c); gz = yR * c + eN
    m = np.sqrt(gx * gx + gz * gz); nn = nu(m)
    tx = nn * gx; tz = nn * gz - float(nu(eN)) * eN
    rad = tx * np.sqrt(1 - c * c) + tz * c
    giso = yR * float(nu(yR))
    return math.log10(np.trapezoid(rad, c) / 2.0 / giso)

# ------------------------------------------------------------------ K0 (ii), (iii)
k0ii = max(abs(math.log10(ISO[i] / float(S.law_v(yR)))) for i, yR in enumerate(YG))
check("K0(ii)", k0ii <= 0.005, f"isolated solve vs algebraic law at r*: max {k0ii:.5f} dex over {len(YG)} y")
k0iii = max(abs(LS[i, 0]) for i, yR in enumerate(YG) if yR >= 1e-2)
check("K0(iii)", k0iii <= 0.005, f"|log S(y >= 0.01, x_e = 1e-3)| max {k0iii:.5f} dex")

# ------------------------------------------------------------------ samples
def raw10_rows():
    out = []
    for x in csv.DictReader(open(os.path.join(REPO, "closure_2026_12_09", "RAW10_g10c_raw_hi", "raw10_table.csv"))):
        out.append(x)
    return out
R10 = raw10_rows()
def incl(q, q0=0.30):
    c2 = (q * q - q0 * q0) / (1 - q0 * q0); return max(math.degrees(math.acos(math.sqrt(min(max(c2, 0.0), 1.0)))), 10.0)
KCEN = 0.926
def raw10_delta(x, a0):
    V = KCEN * float(x["W50"]) / (2 * math.sin(math.radians(incl(float(x["q"]))))) * 1e3
    R = float(x["R_kpc"]) * KPC; gN = G * float(x["Mb"]) * MSUN / R ** 2
    return math.log10(V * V / R / (gN * float(nu(gN / a0)))), gN

SAMP = {f: {} for f in FOOTS}
k0i = {}
for f in FOOTS:
    a0 = A0[f]; col = "Delta_can" if f == "canonical" else "Delta_alt"
    rows, dif = [], []
    for x in R10:
        if x["kind"] != "hud": continue
        d, gN = raw10_delta(x, a0); dif.append(abs(d - float(x[col])))
        y = gN / a0; rows.append(dict(name=x["name"], y=y, dl=float(x[col]), dN=float(x[col]) + math.log10(float(nu(y)))))
    SAMP[f]["S_HUD"] = rows
    k0i[f] = (float(np.median([r["dl"] for r in rows])), max(dif), len(rows))
check("K0(i)", abs(k0i["canonical"][0] + 0.507) <= 0.001 and abs(k0i["alt"][0] + 0.545) <= 0.001
      and max(v[1] for v in k0i.values()) <= 0.001,
      f"RAW10 HUD medians {k0i['canonical'][0]:+.4f} / {k0i['alt'][0]:+.4f} (record -0.507 / -0.545), n {k0i['canonical'][2]}, "
      f"max per-row recompute diff {max(v[1] for v in k0i.values()):.1e}")

# LAW2 build: FRIDA, AGC 114905, SPARC R5 (read only)
sys.path.insert(0, os.path.join(REPO, "closure_2026_12_09", "LAW2_first_principles_search"))
with contextlib.redirect_stdout(io.StringIO()):
    import law2_core as C  # noqa: E402
    OBJ = C.build()
for f in FOOTS:
    a0 = A0[f]
    for grp, key in (("FRIDA", "S_FRIDA"), ("AGC114905", "S_114905"), ("SPARC", "S_SPARC")):
        rows = []
        for o in OBJ:
            if o["group"] != grp or o.get("gobs") is None: continue
            y = o["gbar"] / a0; dN = math.log10(o["gobs"] / o["gbar"])
            dl = o["D"][f] if f in o.get("D", {}) else dN - math.log10(float(nu(y)))
            rows.append(dict(name=o["name"] + (" (LAW2 row)" if grp == "AGC114905" else ""), y=y, dl=dl, dN=dN))
        SAMP[f].setdefault(key, []).extend(rows)

# RHC1 resolved rows (quality ok, v1)
for x in csv.DictReader(open(os.path.join(REPO, "closure_2026_12_09", "RHC1_resolved_hud_kinematics", "rhc1_table.csv"))):
    if x["quality_v1"] != "ok": continue
    for f in FOOTS:
        dl = float(x["Delta_can_v1" if f == "canonical" else "Delta_alt_v1"]); dN = float(x["DeltaN_v1"])
        y = float(y_from_nu(10 ** (dN - dl)))
        r = dict(name=x["name"] + " (RHC1)", y=y, dl=dl, dN=dN)
        SAMP[f].setdefault("S_RHC1", []).append(r)
        if x["name"] == "AGC 114905": SAMP[f]["S_114905"].append(dict(r, name="AGC 114905 (RHC1 Gault cube)"))

# ------------------------------------------------------------------ reference fields (record's 2M++ Chae-estimator file)
WAL = [r for r in csv.DictReader(l for l in open(os.path.join(REPO, "prep_2026", "wallaby_firing", "gext_wallaby_237.csv"))
                                 if not l.startswith("#"))]
REF = {}
for f in FOOTS:
    e = np.array([float(r["eN_maxclu_can936" if f == "canonical" else "eN_maxclu_alt113"]) for r in WAL])
    if MUT: e = e * 1000.0
    A = e; B = e * nu(e)
    REF[f] = dict(n=len(e), A_med=float(np.median(A)), A_p95=float(np.percentile(A, 95)), A_max=float(A.max()),
                  B_med=float(np.median(B)), B_p95=float(np.percentile(B, 95)), B_max=float(B.max()))
    P(f"[{f}] reference (n {len(e)}): reading A actual-field median {REF[f]['A_med']:.4f}, p95 {REF[f]['A_p95']:.4f}, "
      f"max {REF[f]['A_max']:.4f} a0; reading B baryons-only source median {REF[f]['B_med']:.4f}, p95 {REF[f]['B_p95']:.4f}, "
      f"max {REF[f]['B_max']:.4f} a0; EFR1 LG field dwarfs ~0.013 a0 (quoted)")

# ------------------------------------------------------------------ step 0 per row
RES = {f: {} for f in FOOTS}
def fmt(x): return "inf" if not math.isfinite(x) else f"{x:.3g}"
for f in FOOTS:
    for key, rows in SAMP[f].items():
        for r in rows:
            r["reach10"] = r["dN"] >= -0.10; r["reach0"] = r["dN"] >= 0.0
            r["frac"] = min(1.0, (r["dN"] - r["dl"]) / (-r["dl"])) if r["dl"] < 0 else 1.0
            r["xn10"] = x_need(r["y"], r["dl"], -0.10); r["xn0"] = x_need(r["y"], r["dl"], 0.0)
            r["yclamp"] = not (YG[0] <= r["y"] <= YG[-1])
            r["xn10_alg"] = math.nan
            if key != "S_SPARC" and math.isfinite(r["xn10"]) and r["xn10"] > 0:
                r["alg_at_xn10"] = qumond_alg_logS(r["y"], r["xn10"]); r["aq_at_xn10"] = logS(r["y"], r["xn10"])
        xs = np.array([r["xn10"] for r in rows])
        RES[f][key] = dict(n=len(rows), med_dl=float(np.median([r["dl"] for r in rows])),
                           med_dN=float(np.median([r["dN"] for r in rows])),
                           med_y=float(np.median([r["y"] for r in rows])),
                           reach10=float(np.mean([r["reach10"] for r in rows])),
                           med_frac=float(np.median([r["frac"] for r in rows])),
                           med_xn10=float(np.median(xs)), med_xn0=float(np.median([r["xn0"] for r in rows])),
                           frac_le_Bmax=float(np.mean(xs <= REF[f]["B_max"])),
                           frac_le_Bp95=float(np.mean(xs <= REF[f]["B_p95"])),
                           yclamped=int(sum(r["yclamp"] for r in rows)))
    P(f"\n[{f}] step 0 per sample (Delta in g dex; x_need = total actual external field in a0 for the row to reach the line)")
    P("| sample | n | median Delta_law | median Delta_N | median y | reachable at -0.10 | median removable frac | median x_need(-0.10) | median x_need(0) | frac x_need <= Ref_max(B) |")
    P("|---|---|---|---|---|---|---|---|---|---|")
    for key in ("S_HUD", "S_FRIDA", "S_114905", "S_RHC1", "S_SPARC"):
        v = RES[f][key]
        P(f"| {key} | {v['n']} | {v['med_dl']:+.3f} | {v['med_dN']:+.3f} | {v['med_y']:.4f} | {v['reach10']:.2f} | {v['med_frac']:.2f} | "
          f"{fmt(v['med_xn10'])} | {fmt(v['med_xn0'])} | {v['frac_le_Bmax']:.2f} |")
    P(f"\n[{f}] AGC 114905 and RHC1 rows")
    for key in ("S_114905", "S_RHC1"):
        for r in SAMP[f][key]:
            P(f"  {r['name']:<34} Delta_law {r['dl']:+.3f}  Delta_N {r['dN']:+.3f}  y {r['y']:.4f}  x_need(-0.10) {fmt(r['xn10'])}  "
              f"x_need(0) {fmt(r['xn0'])}  removable {r['frac']:.2f}")
    alg = [(r["aq_at_xn10"], r["alg_at_xn10"]) for r in SAMP[f]["S_HUD"] if "alg_at_xn10" in r]
    if alg:
        d = np.array([b - a for a, b in alg])
        P(f"[{f}] cross-check at x_need(-0.10) on S_HUD (n {len(d)}): algebraic QUMOND log S minus exact AQUAL log S, median {np.median(d):+.3f}, range [{d.min():+.3f}, {d.max():+.3f}] dex")

# ------------------------------------------------------------------ kill rule
WORD = {}
for f in FOOTS:
    v = RES[f]["S_HUD"]
    Ka = v["med_xn10"] > 3 * REF[f]["B_p95"]; Kb = v["frac_le_Bmax"] < 0.5
    WORD[f] = "NO (bound)" if (Ka and Kb) else "ROOM"
    v.update(Ka=bool(Ka), Kb=bool(Kb), ratio_med_to_Bp95=v["med_xn10"] / REF[f]["B_p95"],
             ratio_med_to_Ap95=v["med_xn10"] / REF[f]["A_p95"])
    P(f"\n[{f}] K-a median x_need(-0.10) {fmt(v['med_xn10'])} vs 3 x Ref_p95(B) {3 * REF[f]['B_p95']:.4f}: {'holds' if Ka else 'fails'} "
      f"(ratio to p95: {v['ratio_med_to_Bp95']:.3g} reading B, {v['ratio_med_to_Ap95']:.3g} reading A)")
    P(f"[{f}] K-b fraction of S_HUD with x_need(-0.10) <= Ref_max(B) {REF[f]['B_max']:.4f}: {v['frac_le_Bmax']:.3f}: {'holds' if Kb else 'fails'}")
    P(f"[{f}] WORD: {WORD[f]}")

# SPARC like for like: every SPARC row given the median S_HUD x_need(-0.10)
for f in FOOTS:
    xe = RES[f]["S_HUD"]["med_xn10"]
    sp = SAMP[f]["S_SPARC"]
    base = float(np.median([r["dl"] for r in sp]))
    if math.isfinite(xe):
        sh = float(np.median([r["dl"] - logS(r["y"], xe) for r in sp]))
        hudat = float(np.median([r["dl"] - logS(r["y"], xe) for r in SAMP[f]["S_HUD"]]))
    else:
        sh = float(np.median([r["dN"] for r in sp])); hudat = float(np.median([r["dN"] for r in SAMP[f]["S_HUD"]]))
    RES[f]["SPARC_like_for_like"] = dict(x_e=xe, sparc_no_field=base, sparc_with_field=sh, hud_with_field=hudat)
    P(f"[{f}] like for like at x_e = {fmt(xe)} a0 on every row: SPARC R5 median {base:+.3f} -> {sh:+.3f}; S_HUD median -> {hudat:+.3f}")

# ------------------------------------------------------------------ K1 planted EFE rows (direct solves)
k1 = []
for yR in (0.01, 0.03, 0.1):
    g0, _ = g_mono(yR, 0.0)
    for xe in (0.1, 1.0):
        g1, _ = g_mono(yR, xe); dl = math.log10(g1 / g0)       # a row sitting exactly at 0 under the planted field
        rec = x_need(yR, dl, 0.0); k1.append(abs(math.log10(rec / xe)))
check("K1", max(k1) <= 0.05, f"planted x_e recovered: max |dlog x| {max(k1):.4f} over {len(k1)} rows")

rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9   # bytes on macOS
P(f"\npeak RSS {rss:.2f} GB")
json.dump(dict(word=WORD, results=RES, reference=REF, checks=CHK, table=dict(y=YG.tolist(), x=XG.tolist(), logS=LS.tolist()),
               rows={f: {k: [{kk: (vv if not isinstance(vv, float) or math.isfinite(vv) else str(vv)) for kk, vv in r.items()}
                             for r in rows] for k, rows in SAMP[f].items()} for f in FOOTS}, peak_rss_gb=rss),
          open(os.path.join(HERE, TAG + ".json"), "w"), indent=1, default=lambda o: bool(o) if isinstance(o, np.bool_) else float(o))
open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n")
