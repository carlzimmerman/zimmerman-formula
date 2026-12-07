#!/usr/bin/env python3
"""HRC1: resolved HI rotation speeds of gas-rich ultra-diffuse galaxies vs the galaxy law (FROZEN_CRITERIA.md + DEPARTURES.md D-pre).
Law, external-field average, FRIDA median Sigma_HI shape and ring-code disc force: MIR1's mir1.py, executed read-only up to its
evaluation section (the pattern of FRD1's frd1_grade.py). Inputs: hrc1_inputs.csv (transcribed from the papers' arXiv sources).
  python3 -I -B hrc1.py --power    controls / power only (no measured Delta computed) -> hrc1_power.out
  python3 -I -B hrc1.py            full run -> hrc1.json, hrc1.out, hrc1_table.csv
  python3 -I -B hrc1.py --mutate   nu = 1 (Newton) -> hrc1_MUTATE.json, hrc1_MUTATE.out
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."""
import os, sys, math, csv, json, io, contextlib
import numpy as np
MODE = "power" if "--power" in sys.argv else ("mutate" if "--mutate" in sys.argv else "main")
if MODE == "mutate": os.environ["MUTATE"] = "1"
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE))
MIR = os.path.join(ROOT, "closure_2026_11_19", "MIR1_mirashi_udgs_and_agc242019_distance", "mir1.py")
src = open(MIR).read(); src = src[:src.index("# ---------------- one evaluation")]
L = {"__file__": MIR, "__name__": "mir1_lib"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src, "mir1.py", "exec"), L)
G, MSUN, KPC, HZ, RG, XG, SHAPE = L["G"], L["MSUN"], L["KPC"], L["HZ"], L["RG"], L["XG"], L["SHAPE"]
disc_g, g_law, A0 = L["disc_g"], L["g_law"], L["A0"]
FOOTS = ("canonical", "alt")
HE = 1.33
OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)

ROWS = list(csv.DictReader(l for l in open(os.path.join(HERE, "hrc1_inputs.csv")) if not l.startswith("#")))
for r in ROWS:
    for k in ("i_deg", "ei_lo", "ei_hi", "D_Mpc", "eD_Mpc", "R_out_kpc", "V_kms", "eV_lo", "eV_hi", "logMHI", "logMstar"):
        r[k] = float(r[k])
    r["R_d_kpc"] = float(r["R_d_kpc"]) if r["R_d_kpc"] else None
# Shi+2021 tilted-ring table (HI rows, R >= 0.5 R_out): R kpc, V_circ, eV, i
SHI_CURVE = [(4.71, 30.7, 1.7, 73.2), (6.06, 35.0, 1.5, 72.4), (7.40, 37.5, 1.6, 71.2), (8.75, 40.9, 2.0, 70.2)]

def rhi_masssize(logmhi):            # frozen fallback: log10 D_HI = 0.506 log10 M_HI - 3.293 (kpc)
    return 0.5 * 10 ** (0.506 * logmhi - 3.293)

def gN_at(r, R, s=1.0, ml=1.0, geom="disc", he=HE):
    """Newtonian g [m/s^2] at radius R (kpc, already at the scaled distance); s = distance scale factor."""
    Mg = he * 10 ** r["logMHI"] * s * s; Ms = ml * 10 ** r["logMstar"] * s * s
    if geom == "point": return G * (Mg + Ms) * MSUN / (R * KPC) ** 2
    Rhi = rhi_masssize(r["logMHI"] + 2 * math.log10(s))
    Rd = (r["R_d_kpc"] * s) if r["R_d_kpc"] else 0.2 * Rhi
    sg = Mg * np.interp(RG / Rhi, XG, SHAPE, left=SHAPE[0], right=0.0) / (Rhi * KPC) ** 2 * MSUN
    ss = Ms * MSUN / (2 * math.pi * (Rd * KPC) ** 2) * np.exp(-RG / Rd)
    return float(disc_g(np.array([R]), RG, sg + ss, HZ)[0])

CORNERS = {"central": {}, "ml0.5": dict(ml=0.5), "ml2": dict(ml=2.0), "point": dict(geom="point"),
           "e0": dict(e=0.0), "e0.05": dict(e=0.05), "he1.36": dict(he=1.36)}
def dlaw(r, ft, V, R, s=1.0, ml=1.0, geom="disc", he=HE, e=0.01):
    """Delta = log10(g_obs / g_law) and Delta_N = log10(g_obs / g_N)."""
    Rs = R * s; gN = gN_at(r, Rs, s, ml, geom, he)
    gl = float(g_law(np.array([gN]), A0[ft], e)[0]); gobs = (V * 1e3) ** 2 / (Rs * KPC)
    return math.log10(gobs / gl), math.log10(gobs / gN)

def tilt_term(i, lo, hi):
    up = min(i + hi, 90.0); dn = max(i - lo, 3.0); si = math.sin(math.radians(i))
    return 0.5 * (abs(2 * math.log10(math.sin(math.radians(up)) / si)) + abs(2 * math.log10(math.sin(math.radians(dn)) / si)))

def s_row(r, ft):
    V = r["V_kms"]; eV = 0.5 * (r["eV_lo"] + r["eV_hi"])
    sv = 2 * eV / (V * math.log(10)); st = tilt_term(r["i_deg"], r["ei_lo"], r["ei_hi"])
    D, eD = r["D_Mpc"], r["eD_Mpc"]
    dp, _ = dlaw(r, ft, V, r["R_out_kpc"], s=(D + eD) / D); dm, _ = dlaw(r, ft, V, r["R_out_kpc"], s=(D - eD) / D)
    sd = abs(dp - dm) / 2
    return math.sqrt(sv ** 2 + st ** 2 + sd ** 2), dict(speed=sv, tilt=st, dist=sd)

def wmean(d, s):
    d, s = np.asarray(d, float), np.asarray(s, float); w = 1 / s ** 2; n = len(d)
    M = float(np.sum(w * d) / np.sum(w)); Er = math.sqrt(1 / np.sum(w))
    if n > 1: Er = max(Er, float(np.std(d, ddof=1)) / math.sqrt(n))
    return M, Er

def word(n, M, E):
    if n < 5: return "NOT EVALUABLE (n < 5)"
    if M <= -0.15 and M + 2 * E <= -0.05: return "LOW STANDS WHERE TILT CANNOT RESCUE"
    if M - 2 * E >= -0.15 and M + 2 * E <= 0.15: return "TILT-SAFE SUBSET ON THE LAW"
    if M >= 0.15 and M - 2 * E >= 0.05: return "TILT-SAFE SUBSET HIGH"
    return "MIXED"

def slope(x, d, s):
    x, d, s = (np.asarray(v, float) for v in (x, d, s)); n = len(x)
    if n < 5: return None
    w = 1 / s ** 2; X = np.vstack([np.ones(n), x]).T; C = np.linalg.inv(X.T @ (X * w[:, None]))
    beta = C @ (X.T @ (w * d)); chi2 = float(np.sum(w * (d - X @ beta) ** 2))
    sb = math.sqrt(C[1, 1]) * max(1.0, math.sqrt(chi2 / (n - 2)))
    return float(beta[1]), sb

def slope_word(res):
    if res is None: return "NOT EVALUABLE (n < 5)"
    b, sb = res
    if b - 2 * sb > 0: return "TILT SLOPE PRESENT"
    if b + 2 * sb < 0: return "NEGATIVE SLOPE"
    return "NO TILT SLOPE DETECTED"

# ---------------- per-row errors and systematic corner shifts (no measured speed enters the corner shifts) ----------------
SAFE = lambda r, cut=55.0: r["i_deg"] >= cut and r["i_how"] != "optical"
EROW, ES = {}, {}
for ft in FOOTS:
    EROW[ft] = [s_row(r, ft) for r in ROWS]
    # corner shift of each row's Delta: depends only on g_law (V cancels), so it is input-only
    sh = {}
    for c, kw in CORNERS.items():
        if c == "central": continue
        kk = dict(kw); e = kk.pop("e", 0.01)
        sh[c] = [dlaw(r, ft, 1.0, r["R_out_kpc"], e=e, **kk)[0] - dlaw(r, ft, 1.0, r["R_out_kpc"])[0] for r in ROWS]
    ES[ft] = sh

def subset_E_s(ft, idx):
    s = np.array([EROW[ft][k][0] for k in idx]); w = 1 / s ** 2
    return max(abs(float(np.sum(w * np.array([ES[ft][c][k] for k in idx])) / np.sum(w))) for c in ES[ft]) if idx else 0.0

P("HRC1", MODE, "| rows", len(ROWS), "| tilt-safe (>= 55, HI/kinematic) n =", sum(SAFE(r) for r in ROWS),
  "| at 50:", sum(SAFE(r, 50) for r in ROWS), "| at 60:", sum(SAFE(r, 60) for r in ROWS))
for ft in FOOTS:
    P(f"[{ft}] per-row s_row (dex in g): " + ", ".join(f"{r['galaxy']} {EROW[ft][k][0]:.3f}" for k, r in enumerate(ROWS)))

# ---------------- planted controls = power statement (input columns only) ----------------
def controls(ft, nrep=1000, seed=20261207):
    rng = np.random.default_rng(seed)
    idx_safe = [k for k, r in enumerate(ROWS) if SAFE(r)]; s_all = np.array([EROW[ft][k][0] for k in range(len(ROWS))])
    Es = subset_E_s(ft, idx_safe); x = np.array([math.log10(math.sin(math.radians(r["i_deg"]))) for r in ROWS])
    ti = np.array([max(r["i_deg"] - 20 * (90 - r["i_deg"]) / 60, 3.0) for r in ROWS])
    truth_c = 2 * np.log10(np.sin(np.radians(ti)) / np.sin(np.radians([r["i_deg"] for r in ROWS])))
    ok = {"a": 0, "b": 0, "c": 0}
    for _ in range(nrep):
        noise = rng.normal(0, s_all)
        for key, truth, want in (("a", 0.0, "TILT-SAFE SUBSET ON THE LAW"), ("b", -0.6, "LOW STANDS WHERE TILT CANNOT RESCUE")):
            d = truth + noise
            if idx_safe:
                M, Er = wmean(d[idx_safe], s_all[idx_safe]); w_ = word(len(idx_safe), M, math.sqrt(Er ** 2 + Es ** 2))
            else: w_ = "NOT EVALUABLE (n < 5)"
            ok[key] += (w_ == want)
        ok["c"] += (slope_word(slope(x, truth_c + rng.normal(0, s_all), s_all)) == "TILT SLOPE PRESENT")
    return {k: v / nrep for k, v in ok.items()}, Es

CTRL = {}
for ft in FOOTS:
    fr, Es = controls(ft); CTRL[ft] = dict(fractions=fr, E_s_tiltsafe=Es,
        a="PASS" if fr["a"] >= 0.8 else "FAIL", b="PASS" if fr["b"] >= 0.8 else "FAIL", c="PASS" if fr["c"] >= 0.8 else "FAIL")
    P(f"[{ft}] controls (fraction of 1000): (a) on-law -> ON THE LAW {fr['a']:.3f} {CTRL[ft]['a']}; "
      f"(b) planted -0.6 -> LOW STANDS {fr['b']:.3f} {CTRL[ft]['b']}; (c) face-on tilt bias -> TILT SLOPE PRESENT {fr['c']:.3f} {CTRL[ft]['c']}; "
      f"E_s(tilt-safe) {Es:.3f}")
P("D-pre.1 control sample (LITTLE THINGS 3D Barolo): no machine-readable curve table reachable (paper source: figures only; programme page 404; CDS page unavailable); n_ctrl = 0 -> control words NOT EVALUABLE; control (d) not run. SHIELD (1609.05376) speeds are PV-slice half-widths with optical tilts, not a 3D fit: not used.")
if MODE == "power":
    open(os.path.join(HERE, "hrc1_power.out"), "w").write("\n".join(OUT) + "\nkappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.\n")
    sys.exit(0)

# ---------------- the measured read ----------------
RES = dict(lane="HRC1", mode=MODE, controls=CTRL, footings={})
table = []
for ft in FOOTS:
    D_, DN, S_ = [], [], []
    for k, r in enumerate(ROWS):
        d, dn = dlaw(r, ft, r["V_kms"], r["R_out_kpc"]); D_.append(d); DN.append(dn); S_.append(EROW[ft][k][0])
        if ft == "canonical": table.append(dict(galaxy=r["galaxy"], source=r["source"], i_deg=r["i_deg"], i_how=r["i_how"],
            R_out_kpc=r["R_out_kpc"], V_kms=r["V_kms"], speed_kind=r["speed_kind"], tilt_safe=SAFE(r), in_record=r["in_record"]))
        table[k][f"Delta_{ft}"] = round(d, 3); table[k][f"Delta_N_{ft}"] = round(dn, 3); table[k][f"s_row_{ft}"] = round(EROW[ft][k][0], 3)
    D_, DN, S_ = map(np.array, (D_, DN, S_))
    def cls(idx):
        if not idx: return dict(n=0)
        M, Er = wmean(D_[idx], S_[idx]); Es = subset_E_s(ft, idx); E = math.sqrt(Er ** 2 + Es ** 2)
        MN, ErN = wmean(DN[idx], S_[idx])
        return dict(n=len(idx), M=M, E_r=Er, E_s=Es, E=E, word=word(len(idx), M, E), M_newton=MN, E_r_newton=ErN)
    allk = list(range(len(ROWS)))
    out = dict(tiltsafe55=cls([k for k in allk if SAFE(ROWS[k])]), tiltsafe50=cls([k for k in allk if SAFE(ROWS[k], 50)]),
               tiltsafe60=cls([k for k in allk if SAFE(ROWS[k], 60)]), all=cls(allk),
               all_no_rot_only=cls([k for k in allk if not ROWS[k]["speed_kind"].startswith("ROT")]),
               split35_hi=cls([k for k in allk if ROWS[k]["i_deg"] >= 35]), split35_lo=cls([k for k in allk if ROWS[k]["i_deg"] < 35]),
               no_paper_flagged_unreliable=cls([k for k in allk if "unreliable" not in ROWS[k]["flags"]]))
    x = [math.log10(math.sin(math.radians(r["i_deg"]))) for r in ROWS]
    sl = slope(x, D_, S_); out["slope"] = dict(b=sl[0], sigma_b=sl[1], word=slope_word(sl)) if sl else dict(word=slope_word(sl))
    nr = [k for k in allk if not ROWS[k]["speed_kind"].startswith("ROT")]
    sl2 = slope([x[k] for k in nr], D_[nr], S_[nr]); out["slope_no_rot_only"] = dict(b=sl2[0], sigma_b=sl2[1], word=slope_word(sl2))
    # Shi+2021 curve average (R >= 0.5 R_out)
    shi = [r for r in ROWS if r["galaxy"] == "AGC 242019"][0]
    out["shi_curve_average"] = float(np.mean([dlaw(shi, ft, V, R)[0] for R, V, _, _ in SHI_CURVE]))
    ctrl_ok = CTRL[ft]["a"] == "PASS" and CTRL[ft]["b"] == "PASS"
    out["WORD"] = out["tiltsafe55"]["word"] if ctrl_ok else "NOT EVALUABLE" + (" (n < 5)" if out["tiltsafe55"]["n"] < 5 else "") + " (control a/b failed)"
    out["SLOPE_WORD"] = out["slope"]["word"] if CTRL[ft]["c"] == "PASS" else "NOT EVALUABLE (control c failed)"
    RES["footings"][ft] = out
    P(f"\n[{ft}] FROZEN WORD (tilt-safe >= 55): {out['WORD']}")
    for key in ("tiltsafe55", "tiltsafe50", "tiltsafe60", "all", "all_no_rot_only", "split35_hi", "split35_lo", "no_paper_flagged_unreliable"):
        c = out[key]
        if c["n"] == 0: P(f"  {key:30s} n 0"); continue
        P(f"  {key:30s} n {c['n']:2d}  M {c['M']:+.3f}  E {c['E']:.3f} (E_r {c['E_r']:.3f}, E_s {c['E_s']:.3f})  [{c['word']}]   vs Newton baryons: {c['M_newton']:+.3f} +- {c['E_r_newton']:.3f}")
    s = out["slope"]; P(f"  tilt slope (all rows): b {s.get('b', float('nan')):+.3f} +- {s.get('sigma_b', float('nan')):.3f} -> {out['SLOPE_WORD']}")
    s = out["slope_no_rot_only"]; P(f"  tilt slope (no ROT-ONLY): b {s['b']:+.3f} +- {s['sigma_b']:.3f} -> {s['word']} (information)")
    P(f"  Shi+2021 AGC 242019 curve average (4 rings, R >= 0.5 R_out): {out['shi_curve_average']:+.3f}")
P("\nrow table (canonical / alt, dex in g):")
for t in table:
    P(f"  {t['galaxy']:26s} {t['source']:17s} i {t['i_deg']:5.1f} ({t['i_how']:24s}) R {t['R_out_kpc']:5.2f} V {t['V_kms']:5.1f}  "
      f"Delta {t['Delta_canonical']:+.3f} / {t['Delta_alt']:+.3f}  Delta_N {t['Delta_N_canonical']:+.3f}  s {t['s_row_canonical']:.3f}  {'SAFE' if t['tilt_safe'] else '    '}  {t['in_record']}")
RES["table"] = table
suf = "_MUTATE" if MODE == "mutate" else ""
json.dump(RES, open(os.path.join(HERE, f"hrc1{suf}.json"), "w"), indent=1, default=float)
TR = "kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."
open(os.path.join(HERE, f"hrc1{suf}.out"), "w").write("\n".join(OUT) + "\n" + TR + "\n")
if MODE == "main":
    with open(os.path.join(HERE, "hrc1_table.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(table[0].keys())); w.writeheader(); w.writerows(table); f.write("# " + TR + "\n")
