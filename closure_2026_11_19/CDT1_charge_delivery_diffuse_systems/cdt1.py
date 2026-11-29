#!/usr/bin/env python3
"""CDT1: does form B's own charge machinery (budget, delivery fraction, which baryons count) predict the deficit in the
diffuse gas-rich systems?  Candidates FROZEN in CANDIDATES_FROZEN.md (sha256 in CRITERIA_SHA256.txt) before this script.

    python3 cdt1.py            -> cdt1.out, cdt1.json
    python3 cdt1.py --mutate   -> cdt1_MUTATE.out (kernel nu = 1 through udp1's own mutate path)

UDP1's code (closure_2026_11_19/UDP1_udg_population_host_field/udp1.py) is EXECUTED up to its 'main' block, not edited
and not copied; nothing it would write is written.  Adopts nothing.  kappa = 1/2 FITTED; not theory closed.  Footings
never pooled.  Cold dark energy is a gravitating field component, never a particle."""
import os, sys, json, math, csv
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); CL = os.path.dirname(HERE)
UDP = os.path.join(CL, "UDP1_udg_population_host_field", "udp1.py")
MUT = "--mutate" in sys.argv
TAG = "cdt1_MUTATE" if MUT else "cdt1"

src = open(UDP).read()
cut = src.index("# ------------------------------------------------------------------ main")
NS = {"__file__": UDP, "__name__": "udp1_exec"}
exec(compile(src[:cut], UDP, "exec"), NS)
assert NS["MUT"] == MUT
ROWS, evaluate, gl, A0, G, MSUN, KPC, CEN, SPd, FRT = (NS[k] for k in ("ROWS", "evaluate", "gl", "A0", "G", "MSUN", "KPC", "CEN", "SP", "FRT"))
R12 = NS["R12"]; LN10 = math.log(10)
FOOTS = ("canonical", "alt")
OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(s)

# ---------------------------------------------------------------- CSD1 S-ref D_1 at z 0 (csd1_ref.out lines 15-33)
def load_sref():
    L = open(os.path.join(CL, "..", "closure_2026_11_14", "CSD1_charge_delivery_at_the_caustic", "csd1_ref.out")).read().splitlines()
    t = {}
    for foot, (a, b) in (("canonical", (15, 23)), ("alt", (25, 33))):
        xs, ys = [], []
        for ln in L[a - 1:b]:
            xs.append(float(ln.split("log M_b")[1].split(":")[0])); ys.append(float(ln.split("=")[1].split("/")[0]))
        t[foot] = (np.array(xs), np.array(ys))
    return t
SREF = load_sref()
def s1(logMb, foot):
    x, y = SREF[foot]; return float(np.interp(logMb, x, y))   # np.interp clamps to the ends

# ---------------------------------------------------------------- per-row geometry from UDP1's own evaluation
def rowgeom(r, foot):
    """returns list of points (R_m, gN, gB, gobs) and (Mb, Ms) in Msun"""
    a0 = A0[foot]; r["_foot"] = foot
    k = r["kind"]
    if k == "sparc":
        a = r["rot"]; R = a[:, 0] * KPC; Vo = a[:, 1] * 1e3
        gN = np.maximum(((a[:, 3] * 1e3) * np.abs(a[:, 3] * 1e3) + 0.5 * (a[:, 4] * 1e3) ** 2 + 0.7 * (a[:, 5] * 1e3) ** 2) / R, 1e-16)
        gB = gl(gN / a0) * a0; gobs = Vo ** 2 / R
        Ms = r["Mstar"]; Mb = Ms + 1.33 * SPd[r["name"]]["MHI"] * 1e9
        return [(R[i], gN[i], gB[i], gobs[i]) for i in range(len(R))], (Mb, Ms)
    e = evaluate(r, a0, CEN)
    gN = e["gint"] * a0; gobs = gN * 10 ** e["N"][0]; gB = gobs / 10 ** e["B"][0]
    if k == "disp": R = R12 * r["Re_kpc"] * KPC; Mb = Ms = r["Ms"]
    elif k == "frida": R = float(FRT[(r["name"], foot)]["Rlast_kpc"]) * KPC; Mb = r["Mstar"] + r["Mgas"]; Ms = r["Mstar"]
    elif k == "ud1": R = r["R"] * KPC; Mb = r["Mstar"] + r["Mgas"]; Ms = r["Mstar"]
    elif k == "hud": R = r["Rout"] * KPC; Mb = r["Mstar"] + r["Mgas"]; Ms = r["Mstar"]
    else: R = r["R"] * KPC; Mb = r["Mb"]; Ms = r["Mb"] * (1 - r["Mgas_frac"])
    return [(R, gN, gB, gobs)], (Mb, Ms)

def g_model(m, R, gN, gB, Mb, Ms, foot):
    if m == "R0": Q = 59.5 * Mb
    elif m == "C1": Q = 5.41 * Mb
    elif m == "C3": Q = 59.5 * Ms
    elif m == "C2": return gN + min(1.0, s1(math.log10(Mb), foot)) * (gB - gN)
    elif m == "LAW": return gB
    elif m == "N": return gN
    return gN + np.minimum(gB - gN, G * Q * MSUN / R ** 2)
MODELS = ("R0", "C1", "C2", "C3")

# ---------------------------------------------------------------- HIW1 observed-side shift
HIW = {}
for t in csv.DictReader(open(os.path.join(CL, "HIW1_udg_hi_width_red_team", "hiw1_table.csv"))):
    HIW[t["name"]] = float(t["D_B_can_central"]) - float(t["D_B_can_udp1"])

# ---------------------------------------------------------------- UDP1 rows
UT = {t["name"]: t for t in csv.DictReader(open(os.path.join(CL, "UDP1_udg_population_host_field", "udp1_table.csv")))}
RES = {f: {} for f in FOOTS}; KA = {}
for f in FOOTS:
    kaB = kaN = kaM = 0.0
    for r in ROWS:
        pts, (Mb, Ms) = rowgeom(r, f)
        D = {}
        for m in MODELS + ("LAW", "N"):
            D[m] = float(np.mean([math.log10(go / g_model(m, R, gN, gB, Mb, Ms, f)) for (R, gN, gB, go) in pts]))
        rM = math.sqrt(G * Mb * MSUN / A0[f]); Rm = float(np.mean([p[0] for p in pts]))
        sh = HIW.get(r["name"], 0.0) if r["kind"] in ("hud", "frida") else 0.0
        RES[f][r["name"]] = dict(cls=r["cls"], kind=r["kind"], logMb=math.log10(Mb), fstar=Ms / Mb, x=Rm / rM, R_kpc=Rm / KPC,
                                 shift=sh, **{m: D[m] + sh for m in D}, raw={m: D[m] for m in D})
        if not MUT:
            ref = float(UT[r["name"]]["D_B_can" if f == "canonical" else "D_B_alt"])
            kaB = max(kaB, abs(D["LAW"] - ref))
            if f == "canonical": kaN = max(kaN, abs(D["N"] - float(UT[r["name"]]["D_N"])))
        elif r["kind"] != "frida":   # AMENDMENT_A1 (post hoc, after the first mutate run): FRIDA's B is FRD1's recorded value (UDP1's own exclusion)
            ev = evaluate(r, A0[f], CEN)
            if not (r["kind"] == "disp" and math.isfinite(ev["rJ_over_r12"]) and ev["rJ_over_r12"] < NS["REV"]):   # cut rows, as UDP1
                kaM = max(kaM, max(abs(D[m] - D["N"]) for m in MODELS))
    if not MUT:
        KA[f"KA1 [{f}] f = 1 reproduces UDP1 D_B per row (dex)"] = (kaB, 1e-3)
        if f == "canonical": KA["KA2 f = 0 reproduces UDP1 D_N per row (dex)"] = (kaN, 1e-3)
    else:
        KA[f"MUTATE [{f}] nu = 1: max |D_cand - D_N| over rows"] = (kaM, 1e-6)

# ---------------------------------------------------------------- U320
def u320(foot):
    d = os.path.join(CL, "U320_ugca320_sealed_rotation_curve")
    pt = list(csv.DictReader(open(os.path.join(d, "prediction_table.csv"))))
    Rp = np.array([float(t["R_kpc"]) for t in pt]); vN = np.array([float(t["v_newton"]) for t in pt])
    vL = np.array([float(t["v_law_" + foot]) for t in pt])
    ob = list(csv.DictReader(open(os.path.join(d, "observed_curve.csv"))))
    Ro = np.array([float(t["R_kpc"]) for t in ob]); Vo = np.array([float(t["V_kms"]) for t in ob])
    m = (Ro >= Rp.min()) & (Ro <= Rp.max()); Ro, Vo = Ro[m], Vo[m]
    gN = np.interp(Ro, Rp, vN) ** 2 * 1e6 / (Ro * KPC); gB = np.interp(Ro, Rp, vL) ** 2 * 1e6 / (Ro * KPC)
    if MUT: gB = gN.copy()
    Ms = 10 ** 8.31; Mb = Ms + 1.33 * 10 ** 8.96
    out = {}
    for mname in MODELS + ("LAW", "N"):
        g = np.array([g_model(mname, R * KPC, a, b, Mb, Ms, foot) for R, a, b in zip(Ro, gN, gB)])
        lnr = np.log(Vo / np.sqrt(g * Ro * KPC) * 1e3)
        out[mname] = dict(inner=float(np.median(lnr[Ro <= 2.5])), outer=float(np.median(lnr[(Ro >= 5) & (Ro <= 11.4)])))
    return out

# ---------------------------------------------------------------- LTH1 SPARC inner (lth1.py selection)
def lth1(foot):
    a0 = A0[foot]; NS2 = {}
    meta = {}
    DATA = NS["DATA"]
    for ln in open(os.path.join(DATA, "SPARC_Lelli2016c.mrt")):
        p = ln.split()
        if len(p) < 18 or not p[1].isdigit(): continue
        try: meta[p[0]] = dict(inc=float(p[5]), L=float(p[7]), Rd=float(p[11]), MHI=float(p[13]), Vflat=float(p[15]), Q=int(p[17]))
        except ValueError: continue
    eN = NS["invert"](0.01)
    per = {m: [] for m in MODELS + ("LAW", "N")}
    for nm, s in meta.items():
        fn = os.path.join(DATA, "sparc_data", nm + "_rotmod.dat")
        if not os.path.exists(fn): continue
        a = np.loadtxt(fn, comments="#", ndmin=2)
        vf = s["Vflat"] if s["Vflat"] > 0 else a[:, 1].max()
        if not (vf < 80 and s["inc"] > 30 and s["Q"] in (1, 2) and s["Rd"] > 0): continue
        R = a[:, 0]; V = a[:, 1]
        vb2 = (a[:, 3] * np.abs(a[:, 3]) + 0.5 * a[:, 4] ** 2 + 0.7 * a[:, 5] ** 2) * 1e6
        gN = vb2 / (R * KPC)
        m = (gN > 0) & (V > 0) & (R > 0) & (R / s["Rd"] < 2)
        if m.sum() < 2: continue
        gB = NS["g_law"](gN[m], a0, eN)
        Ms = 0.5 * s["L"] * 1e9; Mb = Ms + 1.33 * s["MHI"] * 1e9
        for mname in per:
            g = np.array([g_model(mname, RR * KPC, x, y, Mb, Ms, foot) for RR, x, y in zip(R[m], gN[m], gB)])
            per[mname].append(float(np.median(np.log10(V[m] * 1e3 / np.sqrt(g * R[m] * KPC)))))
    return {m: (float(np.median(v)), len(v)) for m, v in per.items()}

# ---------------------------------------------------------------- grading
LOWDISP = ("Crater II", "NGC 147", "IC 1613", "DF2", "DF4", "PUDG_R16")
CTRL = {"SPARC control": "R5 SPARC control", "MW satellites": "D1 MW satellites", "M31 satellites": "D2 M31 satellites",
        "LG field": "D3 LG field", "cluster UDGs (stars)": "D5 cluster UDGs (stars)"}
def med(f, m, cls=None, names=None):
    v = [x[m] for n, x in RES[f].items() if (cls is None or x["cls"] == cls) and (names is None or n in names)]
    return float(np.median(v)) if v else float("nan"), len(v)
P(f"CDT1: form B's own charge machinery on the diffuse low family. TEST lane. Candidates FROZEN (CANDIDATES_FROZEN.md). "
  f"Adopts nothing; every candidate NOT ADOPTED. kappa = 1/2 FITTED; not theory closed.{'  MUTATION: nu = 1' if MUT else ''}")
P("CSD1 S-ref D_1 (z 0) table used for C2: " + "; ".join(f"{f}: " + ", ".join(f"{x:.2f}->{y:.3f}" for x, y in zip(*SREF[f])) for f in FOOTS))
GR = {}
for f in FOOTS:
    U = u320(f); L = lth1(f)
    P(f"\n===== [{f}] class medians (dex in g; HUD / FRIDA carry HIW1's observed-side correction) =====")
    hdr = f"{'set':34s}" + "".join(f"{m:>9s}" for m in ("N", "LAW") + MODELS)
    P(hdr)
    rowsP = [("HUD (105, HIW1 central)", dict(cls="R2 ALFALFA HUDs (W50, statistical i)")), ("FRIDA (9, HIW1 central)", dict(cls="R1 FRIDA gas-rich UDGs")),
             ("AGC 114905", dict(names=("AGC 114905",))), ("six LOW dispersion rows", dict(names=LOWDISP))] + \
            [(k, dict(cls=v)) for k, v in CTRL.items()]
    tab = {}
    for lab, kw in rowsP:
        vals = {m: med(f, m, **kw) for m in ("N", "LAW") + MODELS}
        tab[lab] = {m: v[0] for m, v in vals.items()}
        P(f"{lab:34s}" + "".join(f"{vals[m][0]:+9.3f}" for m in ("N", "LAW") + MODELS) + f"   n={vals['R0'][1]}")
    for nm in LOWDISP:
        x = RES[f][nm]; P(f"   {nm:14s} log M_b {x['logMb']:.2f} R/r_M {x['x']:.2f}: " + " ".join(f"{m} {x[m]:+.3f}" for m in ("N",) + MODELS))
    tab["U320 inner (ln V)"] = {m: U[m]["inner"] for m in U}; tab["U320 outer (ln V)"] = {m: U[m]["outer"] for m in U}
    tab["LTH1 SPARC inner (dex V)"] = {m: L[m][0] for m in L}
    for lab in ("U320 inner (ln V)", "U320 outer (ln V)", "LTH1 SPARC inner (dex V)"):
        P(f"{lab:34s}" + "".join(f"{tab[lab][m]:+9.3f}" for m in ("N", "LAW") + MODELS) + (f"   n={L['R0'][1]}" if "LTH1" in lab else ""))
    # words
    W = {}
    ctrls = list(CTRL) + ["LTH1 SPARC inner (dex V)"]
    for m in MODELS[1:]:
        def closes(lab):
            g0 = tab[lab]["R0"]; g1 = tab[lab][m]
            return (g1 - g0) >= 0.5 * abs(g0) and g1 <= 0.10 if g0 < 0 else False
        moves = closes("HUD (105, HIW1 central)") and closes("FRIDA (9, HIW1 central)") and closes("U320 inner (ln V)")
        broken = [c for c in ctrls if abs(tab[c][m]) > abs(tab[c]["R0"]) + 0.05]
        hud_shift = tab["HUD (105, HIW1 central)"][m] - tab["HUD (105, HIW1 central)"]["R0"]
        if moves and not broken: w = "MOVES THE LOW FAMILY, CONTROLS HOLD"
        elif moves: w = "MOVES THE LOW FAMILY, BREAKS A CONTROL (" + ", ".join(broken) + ")"
        elif abs(hud_shift) < 0.05: w = "DOES NOT MOVE THE LOW FAMILY" + (" (and breaks " + ", ".join(broken) + ")" if broken else "")
        else: w = "PARTIAL" + (" (breaks " + ", ".join(broken) + ")" if broken else "")
        W[m] = dict(word=w, hud_shift=hud_shift, broken=broken)
        P(f"  {m}: {w}  [HUD shift {hud_shift:+.3f}]")
    GR[f] = dict(table=tab, words=W)

P("\n===== words, both footings (a word holds only if both agree) =====")
FIN = {}
for m in MODELS[1:]:
    a, b = GR["canonical"]["words"][m]["word"], GR["alt"]["words"][m]["word"]
    FIN[m] = a if a == b else f"NO VERDICT (FOOTING): {a} / {b}"
    P(f"  {m}: {FIN[m]}  (candidate, NOT ADOPTED)")

# ---------------------------------------------------------------- matched-control diagnostic (reported)
P("\n===== matched-control diagnostic (reported): HUDs vs SPARC control rows at the same M_b and R / r_M =====")
DIAG = {}
for f in FOOTS:
    sp = [x for x in RES[f].values() if x["kind"] == "sparc"]
    pairs = []
    for n, x in RES[f].items():
        if x["kind"] != "hud": continue
        mt = [s["LAW"] for s in sp if abs(s["logMb"] - x["logMb"]) <= 0.3 and abs(math.log10(s["x"] / x["x"])) <= 0.15]
        if mt: pairs.append((x["LAW"], float(np.median(mt)), len(mt)))
    if pairs:
        h = float(np.median([p[0] for p in pairs])); s_ = float(np.median([p[1] for p in pairs]))
        DIAG[f] = dict(n_hud_matched=len(pairs), hud_median=h, sparc_matched_median=s_, diff=h - s_)
        P(f"  [{f}] {len(pairs)} of 105 HUDs have SPARC rows at matched (M_b, R/r_M): HUD median {h:+.3f}, matched SPARC median "
          f"{s_:+.3f}, difference {h - s_:+.3f} dex -> {'NO f(M_b, R/r_M) SERVES BOTH' if h - s_ < -0.3 else 'separable'}")
    hx = [x["x"] for x in RES[f].values() if x["kind"] == "hud"]; sx = [x["x"] for x in sp]
    hm = [x["logMb"] for x in RES[f].values() if x["kind"] == "hud"]; sm = [x["logMb"] for x in sp]
    P(f"  [{f}] R/r_M: HUD median {np.median(hx):.2f} (range {min(hx):.2f}-{max(hx):.2f}); SPARC last-3 median {np.median(sx):.2f} "
      f"(range {min(sx):.2f}-{max(sx):.2f}). log M_b: HUD {np.median(hm):.2f}; SPARC {np.median(sm):.2f}")
    fs = [x["fstar"] for x in RES[f].values() if x["kind"] == "hud"]; fsp = [x["fstar"] for x in sp if x["logMb"] < 9.5]
    P(f"  [{f}] stellar fraction M*/M_b: HUD median {np.median(fs):.3f}; SPARC (log M_b < 9.5, n {len(fsp)}) median {np.median(fsp):.3f}")

P("\nKnown answers / mutation:")
for k, (v, t) in KA.items(): P(f"  [{'PASS' if v <= t else 'FAIL'}] {k}: {v:.2e} (line {t})")
if MUT:
    for f in FOOTS:
        dd = max(abs(GR[f]["table"][k][m] - GR[f]["table"][k]["N"]) for k in GR[f]["table"] if not k.startswith("FRIDA") for m in MODELS)   # A1
        P(f"  [{'PASS' if dd < 1e-6 else 'FAIL'}] MUTATE [{f}] every class / U320 / LTH1 median of every candidate equals Newton: {dd:.2e}")
P("\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.")
open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n")
json.dump(dict(lane="CDT1", date="2026-11-19", KA={k: dict(value=v, line=t) for k, (v, t) in KA.items()}, grades=GR, final=FIN, diag=DIAG,
               note="Candidates NOT ADOPTED. Adopts nothing. kappa = 1/2 FITTED; not theory closed."),
          open(os.path.join(HERE, TAG + ".json"), "w"), indent=1, default=float)
