#!/usr/bin/env python3
"""BEO1 C2 (one fugacity for the low family) and C3 (shape inside the HUD class). FROZEN_CRITERIA.md (aee0866573).

    nice -n 17 python3 beo1_c2c3.py            -> beo1_c2c3.out / .json
    nice -n 17 python3 beo1_c2c3.py --mutate   -> beo1_c2c3_MUTATE.out / .json (HUD g_obs permuted among HUD rows; C3 only)

UDP1's row builder is executed from its source text with the FRIDA block replaced (the sealed FRIDA folder is never
opened); CDT1's rowgeom and U320 logic are copied. FRIDA rows dropped. Neither lane is edited. Families: L (primary,
the record's law), E (secondary, exponential nu). nu_z = 1 + z / (t - z). kappa = 1/2 FITTED. Footings never pooled.
Adopts nothing."""
import os, sys, json, math, csv, re
sys.dont_write_bytecode = True
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE))
CL = os.path.join(REPO, "closure_2026_11_19")
UDP = os.path.join(CL, "UDP1_udg_population_host_field", "udp1.py")
MUT = "--mutate" in sys.argv
TAG = "beo1_c2c3_MUTATE" if MUT else "beo1_c2c3"
OUT = []; J = dict(lane="BEO1", part="C2+C3", criteria="aee0866573", mutate=MUT)
def P(s=""):
    print(s, flush=True); OUT.append(s)

# ---------------------------------------------------------------- UDP1 row builder without the FRIDA block
src = open(UDP).read()
src = src[:src.index("# ------------------------------------------------------------------ main")]
a, b = src.index("# R1: FRIDA"), src.index("# R2: Leisman")
ifr = re.search(r"I_FR = \{.*?\}   # FRD1's T2[^\n]*", src[a:b], re.S).group(0)
repl = ifr + "\n" + ('add(name="AGC 114905", cls="R3 AGC 114905 resolved", kind="ud1", env="field", Vobs=26.9, '
                    's_meas=(2 / LN10) * 2.0 / 26.9, Vbar=21.4, R=9.9, Mstar=8.3e7, Mgas=1.22e9, H=dict(kind="field"), '
                    'Sigma=float("nan"), src="UD1 (Mancera Pina+2024)")\n')
src = src[:a] + repl + src[b:]
assert "FRD1_frida" not in src.replace("closure_2026_11_19/FRD1_frida_udg_sealed_prediction/frd1.py", "")
NS = {"__file__": UDP, "__name__": "udp1_exec"}
_argv = sys.argv; sys.argv = [_argv[0]]
exec(compile(src, UDP, "exec"), NS)
sys.argv = _argv
ROWS, evaluate, gl, A0, G, MSUN, KPC, CEN, SPd = (NS[k] for k in ("ROWS", "evaluate", "gl", "A0", "G", "MSUN", "KPC", "CEN", "SP"))
R12 = NS["R12"]; FOOTS = ("canonical", "alt")
ROWS = [r for r in ROWS if r["kind"] != "frida"]

def rowgeom(r, foot):   # CDT1's rowgeom (frida branch removed)
    a0 = A0[foot]; r["_foot"] = foot; k = r["kind"]
    if k == "sparc":
        a = r["rot"]; R = a[:, 0] * KPC; Vo = a[:, 1] * 1e3
        gN = np.maximum(((a[:, 3] * 1e3) * np.abs(a[:, 3] * 1e3) + 0.5 * (a[:, 4] * 1e3) ** 2 + 0.7 * (a[:, 5] * 1e3) ** 2) / R, 1e-16)
        gB = gl(gN / a0) * a0; gobs = Vo ** 2 / R
        Ms = r["Mstar"]; Mb = Ms + 1.33 * SPd[r["name"]]["MHI"] * 1e9
        return [(R[i], gN[i], gB[i], gobs[i]) for i in range(len(R))], (Mb, Ms)
    e = evaluate(r, a0, CEN)
    gN = e["gint"] * a0; gobs = gN * 10 ** e["N"][0]; gB = gobs / 10 ** e["B"][0]
    if k == "disp": R = R12 * r["Re_kpc"] * KPC; Mb = Ms = r["Ms"]
    elif k == "ud1": R = r["R"] * KPC; Mb = r["Mstar"] + r["Mgas"]; Ms = r["Mstar"]
    elif k == "hud": R = r["Rout"] * KPC; Mb = r["Mstar"] + r["Mgas"]; Ms = r["Mstar"]
    else: R = r["R"] * KPC; Mb = r["Mb"]; Ms = r["Mb"] * (1 - r["Mgas_frac"])
    return [(R, gN, gB, gobs)], (Mb, Ms)

HIW = {t["name"]: float(t["D_B_can_central"]) - float(t["D_B_can_udp1"])
       for t in csv.DictReader(open(os.path.join(CL, "HIW1_udg_hi_width_red_team", "hiw1_table.csv")))}
UT = {t["name"]: t for t in csv.DictReader(open(os.path.join(CL, "UDP1_udg_population_host_field", "udp1_table.csv")))}
CDT = json.load(open(os.path.join(CL, "CDT1_charge_delivery_diffuse_systems", "cdt1.json")))

def lognu(gN, gB, a0, z, fam):
    """log10 nu_z per point; L: t from the row's own law value, E: t = exp(sqrt(gN/a0))"""
    gN = np.asarray(gN, float); gB = np.asarray(gB, float)
    if fam == "L": t = gB / (gB - gN)
    else: t = np.exp(np.minimum(np.sqrt(gN / a0), 700.0))
    return np.log10(1 + z / (t - z))

# ---------------------------------------------------------------- rows
DATA = {}
for f in FOOTS:
    rows = []
    for r in ROWS:
        pts, (Mb, Ms) = rowgeom(r, f)
        R_, gN, gB, go = (np.array([p[i] for p in pts]) for i in range(4))
        sh = HIW.get(r["name"], 0.0) if r["kind"] == "hud" else 0.0
        rows.append(dict(name=r["name"], cls=r["cls"], kind=r["kind"], gN=gN, gB=gB, go=go, sh=sh, Mb=Mb, R=R_))
    DATA[f] = rows
# U320 (CDT1's u320, per point)
def u320(foot):
    d = os.path.join(CL, "U320_ugca320_sealed_rotation_curve")
    pt = list(csv.DictReader(open(os.path.join(d, "prediction_table.csv"))))
    Rp = np.array([float(t["R_kpc"]) for t in pt]); vN = np.array([float(t["v_newton"]) for t in pt])
    vL = np.array([float(t["v_law_" + foot]) for t in pt])
    ob = list(csv.DictReader(open(os.path.join(d, "observed_curve.csv"))))
    Ro = np.array([float(t["R_kpc"]) for t in ob]); Vo = np.array([float(t["V_kms"]) for t in ob])
    m = (Ro >= Rp.min()) & (Ro <= Rp.max()); Ro, Vo = Ro[m], Vo[m]
    gN = np.interp(Ro, Rp, vN) ** 2 * 1e6 / (Ro * KPC); gB = np.interp(Ro, Rp, vL) ** 2 * 1e6 / (Ro * KPC)
    go = (Vo * 1e3) ** 2 / (Ro * KPC)
    i = Ro <= 2.5
    return dict(gN=gN[i], gB=gB[i], go=go[i])

LOWDISP = ("Crater II", "NGC 147", "IC 1613", "DF2", "DF4", "PUDG_R16")
CLASSES = [("HUD", dict(cls="R2 ALFALFA HUDs (W50, statistical i)"), "HUD (105, HIW1 central)", "low"),
           ("six LOW dispersion", dict(names=LOWDISP), "six LOW dispersion rows", "low"),
           ("AGC 114905", dict(names=("AGC 114905",)), "AGC 114905", "low1"),
           ("SPARC control", dict(cls="R5 SPARC control"), "SPARC control", "ctrl"),
           ("MW satellites", dict(cls="D1 MW satellites"), "MW satellites", "ctrl"),
           ("M31 satellites", dict(cls="D2 M31 satellites"), "M31 satellites", "ctrl"),
           ("cluster UDGs (stars)", dict(cls="D5 cluster UDGs (stars)"), "cluster UDGs (stars)", "ctrl")]
def members(f, cls=None, names=None):
    return [x for x in DATA[f] if (cls is None or x["cls"] == cls) and (names is None or x["name"] in names)]

def resid(x, a0, z, fam):
    return float(np.mean(np.log10(x["go"]) - np.log10(x["gN"]) - lognu(x["gN"], x["gB"], a0, z, fam))) + x["sh"]

def resid_matrix_fn(rows, a0, fam):
    """returns function z -> vector of row residuals (vectorised over rows)"""
    def fn(z):
        return np.array([resid(x, a0, z, fam) for x in rows])
    return fn

def zc_from_vec_fn(fn_median):
    lo_v, hi_v = fn_median(0.0), fn_median(1.0)
    if lo_v < 0: return 0.0, "BELOW NEWTON"
    if hi_v > 0: return 1.0, "ABOVE THE FAMILY"
    lo, hi = 0.0, 1.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if fn_median(mid) > 0: lo = mid
        else: hi = mid
    return 0.5 * (lo + hi), "inside"

def class_zc(rows, a0, fam, rng):
    # precompute per-row residual on a fine z grid for bootstrap speed, then bisection on interpolated medians
    zg = np.linspace(0.0, 1.0, 2001)
    M = np.array([[resid(x, a0, z, fam) for z in zg] for x in rows])     # rows x grid (monotone decreasing in z)
    fn = lambda z, idx=None: float(np.median([resid(x, a0, z, fam) for x in (rows if idx is None else [rows[i] for i in idx])]))
    z0, flag = zc_from_vec_fn(lambda z: fn(z))
    out = dict(n=len(rows), z_C=z0, flag=flag, med_N=fn(0.0), med_law=fn(1.0))
    if len(rows) > 1:
        idx = rng.integers(0, len(rows), (2000, len(rows)))
        med = np.median(M[idx], axis=1)                                 # 2000 x grid
        zs = []
        for m in med:
            if m[0] < 0: zs.append(0.0)
            elif m[-1] > 0: zs.append(1.0)
            else:
                k = int(np.argmax(m <= 0))
                z1, z2, v1, v2 = zg[k - 1], zg[k], m[k - 1], m[k]
                zs.append(float(z1 + (z2 - z1) * v1 / (v1 - v2)) if v1 != v2 else float(z2))
        zs = np.array(zs)
        out.update(lo=float(np.percentile(zs, 2.5)), hi=float(np.percentile(zs, 97.5)),
                   frac_below_newton=float(np.mean(med[:, 0] < 0)), frac_above=float(np.mean(med[:, -1] > 0)))
    return out

# ---------------------------------------------------------------- known answers
def known_answers():
    ok = True; KA = {}
    for f in FOOTS:
        a0 = A0[f]; dB = dN = 0.0
        for x in DATA[f]:
            t = UT[x["name"]]
            r1 = resid(x, a0, 1.0, "L") - x["sh"]; r0 = resid(x, a0, 0.0, "L") - x["sh"]
            dB = max(dB, abs(r1 - float(t["D_B_can" if f == "canonical" else "D_B_alt"]))); dN = max(dN, abs(r0 - float(t["D_N"])))
        KA[f"[{f}] per row z=1 vs UDP1 D_B (L)"] = dB; KA[f"[{f}] per row z=0 vs UDP1 D_N"] = dN
        ok &= dB <= 5.01e-5 and dN <= 5.01e-5
        tab = CDT["grades"][f]["table"]; dm = 0.0
        for lab, kw, cdl, _ in CLASSES:
            rows = members(f, **kw)
            m1 = float(np.median([resid(x, a0, 1.0, "L") for x in rows])); m0 = float(np.median([resid(x, a0, 0.0, "L") for x in rows]))
            dm = max(dm, abs(m1 - tab[cdl]["LAW"]), abs(m0 - tab[cdl]["N"]))
        U = u320(f)
        uN = float(np.median(np.log10(U["go"] / U["gN"]))); uL = float(np.median(np.log10(U["go"] / U["gB"])))
        du = max(abs(uN - tab["U320 inner (ln V)"]["N"] * 2 / math.log(10)), abs(uL - tab["U320 inner (ln V)"]["LAW"] * 2 / math.log(10)))
        KA[f"[{f}] class medians z=1/z=0 vs CDT1 LAW/N"] = dm; KA[f"[{f}] U320 inner vs CDT1 (x 2/ln10)"] = du
        ok &= dm <= 5e-5 and du <= 5e-5
        J.setdefault("U320_inner", {})[f] = dict(N=uN, LAW=uL, n_points=int(len(U["go"])))
    for k, v in KA.items(): P(f"  KA {k}: {v:.2e}")
    return ok, KA

# ---------------------------------------------------------------- C3 machinery
ZG3 = np.round(np.linspace(0.0, 1.0, 1001), 3)
def c3_fit(Lobs, LN, y, nuf, idx, fam_t):
    """idx: (B, n) resample indices; returns dict of arrays per resample (B) : rms_a, rms_b, rms_c, z_c, slope"""
    n = idx.shape[1]; B = idx.shape[0]
    C = np.zeros((B, len(Lobs))); np.add.at(C, (np.repeat(np.arange(B), n), idx.ravel()), 1.0)
    def rms_offset(r):
        m1 = C @ r / n; m2 = C @ (r * r) / n; return np.sqrt(np.maximum(m2 - m1 * m1, 0.0))
    ra = Lobs - LN; lnu = np.log10(nuf(y)); rb = ra - lnu
    t = fam_t(y)
    Rc = ra[None, :] - np.log10(1 + ZG3[:, None] / (t[None, :] - ZG3[:, None]))    # grid x n
    sc = C @ (Rc * Rc).T / n                                                         # B x grid
    kc = np.argmin(sc, axis=1)
    rms_c = np.sqrt(sc[np.arange(B), kc])
    # slope of ra on lnu with intercept
    mx = C @ lnu / n; my = C @ ra / n; sxy = C @ (lnu * ra) / n - mx * my; sxx = C @ (lnu * lnu) / n - mx * mx
    return dict(a=rms_offset(ra), b=rms_offset(rb), c=rms_c, z=ZG3[kc], slope=sxy / sxx, c_a=my, c_b=my - mx)

def c3_word(real, boot):
    dab = boot["a"] - boot["b"]; dca = boot["c"] - boot["a"]; dcb = boot["c"] - boot["b"]
    s_ab, s_ca, s_cb = dab.std(ddof=1), dca.std(ddof=1), dcb.std(ddof=1)
    A, Bm, Cm = real["a"][0], real["b"][0], real["c"][0]
    if A - Cm > 2 * s_ca and Bm - Cm > 2 * s_cb: w = "SATURATING SHAPE"
    elif Bm - A > 2 * s_ab and not (A - Cm > 2 * s_ca): w = "NEWTON-PARALLEL"
    elif A - Bm > 2 * s_ab: w = "LAW-PARALLEL"
    else: w = "NOT SEPARATED"
    return w, dict(sd_ab=float(s_ab), sd_ca=float(s_ca), sd_cb=float(s_cb))

def tL(y): return (np.sqrt(y) / 2 + np.sqrt(1 + y / 4)) ** 2
def tE(y): return np.exp(np.minimum(np.sqrt(y), 700.0))
def nuL(y): return 0.5 + np.sqrt(0.25 + 1.0 / y)
def nuE(y): return 1.0 / (1.0 - np.exp(-np.sqrt(y)))

def c3(f, rows, mutate=False):
    a0 = A0[f]
    go = np.array([x["go"][0] for x in rows]); gN = np.array([x["gN"][0] for x in rows]); sh = np.array([x["sh"] for x in rows])
    Mb = np.array([x["Mb"] for x in rows]); R = np.array([x["R"][0] for x in rows])
    if mutate: go = go[np.random.default_rng(20261207507).permutation(len(go))]
    Lobs = np.log10(go) + sh; LN = np.log10(gN); y = gN / a0; n = len(rows)
    ident = np.arange(n)[None, :]
    res = {}
    for fam, nuf, tf in (("L", nuL, tL), ("E", nuE, tE)):
        real = c3_fit(Lobs, LN, y, nuf, ident, tf)
        rng = np.random.default_rng(20261207504)
        boot = c3_fit(Lobs, LN, y, nuf, rng.integers(0, n, (2000, n)), tf)
        w, sds = c3_word(real, boot)
        res[fam] = dict(n=n, rms_a=float(real["a"][0]), rms_b=float(real["b"][0]), rms_c=float(real["c"][0]), z_c=float(real["z"][0]),
                        c_a=float(real["c_a"][0]), c_b=float(real["c_b"][0]), slope=float(real["slope"][0]),
                        slope_sd=float(boot["slope"].std(ddof=1)), reading=w, **sds)
    if mutate: return res
    # K3 / K4 (L-family)
    rng = np.random.default_rng(20261207505)
    LNt = np.log10(G * Mb * MSUN / R ** 2); yt = 10 ** LNt / a0
    ra = res["L"]
    for kname, truth in (("K3", "newton"), ("K4", "law")):
        words = []; slopes = []
        for _ in range(200):
            if truth == "newton": Lt = LNt + ra["c_a"] + rng.normal(0, ra["rms_a"], n)
            else: Lt = LNt + np.log10(nuL(yt)) + ra["c_b"] + rng.normal(0, ra["rms_b"], n)
            Mb2 = Mb * 10 ** rng.normal(0, 0.10, n); R2 = R * 10 ** rng.normal(0, 0.08, n)
            LN2 = np.log10(G * Mb2 * MSUN / R2 ** 2); Lo2 = Lt + np.log10(R / R2); y2 = 10 ** LN2 / a0
            real = c3_fit(Lo2, LN2, y2, nuL, ident, tL)
            boot = c3_fit(Lo2, LN2, y2, nuL, rng.integers(0, n, (2000, n)), tL)
            w, _ = c3_word(real, boot); words.append(w); slopes.append(float(real["slope"][0]))
        if truth == "newton":
            frac = float(np.mean([w in ("NEWTON-PARALLEL", "SATURATING SHAPE") for w in words]))
        else:
            frac = float(np.mean([w == "LAW-PARALLEL" for w in words]))
        res[kname] = dict(frac=frac, pass_=bool(frac >= 0.5), counts={w: words.count(w) for w in set(words)},
                          mean_slope=float(np.mean(slopes)), sd_slope=float(np.std(slopes, ddof=1)))
    return res

# ---------------------------------------------------------------- main
P(f"BEO1 C2 + C3. L-family PRIMARY (z = 1 is the record's law per row), E-family SECONDARY (exponential nu).{'  MUTATION (C3 only): HUD g_obs permuted' if MUT else ''}")
P("rows: " + ", ".join(f"{lab} {len(members('canonical', **kw))}" for lab, kw, _, _ in CLASSES) + "; FRIDA dropped; CFG936 tidal dwarfs left out (no per-row table)")
if not MUT:
    ok, KA = known_answers(); J["known_answers"] = dict(values=KA, pass_=bool(ok))
    P(f"Known answers: {'PASS' if ok else 'FAIL -> C2 / C3 STOPPED'}")
    if not ok:
        open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n"); json.dump(J, open(os.path.join(HERE, TAG + ".json"), "w"), indent=1, default=float); sys.exit(1)
    J["C2"] = {}
    for fam in ("L", "E"):
        J["C2"][fam] = {}
        for f in FOOTS:
            a0 = A0[f]; rng = np.random.default_rng(20261207503); C = {}
            for lab, kw, _, kind in CLASSES:
                C[lab] = class_zc(members(f, **kw), a0, fam, rng); C[lab]["kind"] = kind
            U = u320(f)
            urows = [dict(go=U["go"][i:i + 1], gN=U["gN"][i:i + 1], gB=U["gB"][i:i + 1], sh=0.0) for i in range(len(U["go"]))]
            fnm = lambda z: float(np.median([resid(x, a0, z, fam) for x in urows]))
            zu, fl = zc_from_vec_fn(fnm); C["U320 inner"] = dict(n=1, z_C=zu, flag=fl, med_N=fnm(0.0), med_law=fnm(1.0), kind="low1")
            for lab, c in C.items():
                iv = f"[{c['lo']:.3f}, {c['hi']:.3f}] (clamped: below Newton {c['frac_below_newton']:.2f}, above {c['frac_above']:.2f})" if "lo" in c else "(single object: information)"
                P(f"[C2 {fam} {f}] {lab:22s} n {c['n']:3d}  median N {c['med_N']:+.3f} law {c['med_law']:+.3f}  z_C {c['z_C']:.4f} {c['flag'] if c['flag'] != 'inside' else ''}  95 % {iv}")
            lows = [C["HUD"], C["six LOW dispersion"]]
            if any(c["hi"] - c["lo"] > 0.8 for c in lows): w = "NO POWER"
            else:
                mlo = max(c["lo"] for c in lows); mhi = min(c["hi"] for c in lows)
                w = "ONE FUGACITY SERVES THE LOW FAMILY" if (mlo <= mhi and mlo < 0.9) else "DOES NOT"
            sc = C["SPARC control"]; ctrl_ok = (sc["lo"] <= 1.0 <= sc["hi"]) or sc["lo"] >= 0.95
            above = [lab for lab, c in C.items() if c["flag"] == "ABOVE THE FAMILY"]
            P(f"[C2 {fam} {f}] reading: {w}; SPARC control check {'PASS' if ctrl_ok else 'FAIL'}; classes ABOVE THE FAMILY: {', '.join(above) or 'none'}")
            J["C2"][fam][f] = dict(classes=C, reading=w, control_pass=bool(ctrl_ok), above=above)
        r = [J["C2"][fam][f] for f in FOOTS]
        if not all(x["control_pass"] for x in r): fw = "NO WORD"
        elif any(x["reading"] == "NO POWER" for x in r): fw = "NO POWER"
        elif all(x["reading"] == "ONE FUGACITY SERVES THE LOW FAMILY" for x in r): fw = "ONE FUGACITY SERVES THE LOW FAMILY"
        else: fw = "DOES NOT"
        J["C2"][fam]["word"] = fw
        P(f"[C2 {fam}] WORD: {fw}{'' if fam == 'L' else '  (SECONDARY: z = 1 is not the record law)'}")
J["C3"] = {}
for f in FOOTS:
    rows = members(f, cls="R2 ALFALFA HUDs (W50, statistical i)")
    res = c3(f, rows, mutate=MUT)
    for fam in ("L", "E"):
        x = res[fam]
        P(f"[C3 {fam} {f}] n {x['n']}: rms a (Newton-parallel) {x['rms_a']:.4f} (c {x['c_a']:+.3f}), b (law-parallel) {x['rms_b']:.4f} (c {x['c_b']:+.3f}), "
          f"c (saturating) {x['rms_c']:.4f} (z {x['z_c']:.3f}); sd(a-b) {x['sd_ab']:.4f} sd(c-a) {x['sd_ca']:.4f} sd(c-b) {x['sd_cb']:.4f}; "
          f"slope b {x['slope']:+.3f} +/- {x['slope_sd']:.3f}; reading {x['reading']}{'' if fam == 'L' else ' (information)'}")
    if not MUT:
        for k in ("K3", "K4"):
            P(f"[C3 L {f}] {k}: frac {res[k]['frac']:.3f} (need 0.5) {'PASS' if res[k]['pass_'] else 'FAIL'}; words {res[k]['counts']}; mock mean slope {res[k]['mean_slope']:+.3f} (sd {res[k]['sd_slope']:.3f})")
        res["word"] = res["L"]["reading"] if (res["K3"]["pass_"] and res["K4"]["pass_"]) else "NO POWER"
        P(f"[C3 L {f}] WORD: {res['word']}")
    J["C3"][f] = res
P("kappa = 1/2 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")
open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n")
json.dump(J, open(os.path.join(HERE, TAG + ".json"), "w"), indent=1, default=float)
