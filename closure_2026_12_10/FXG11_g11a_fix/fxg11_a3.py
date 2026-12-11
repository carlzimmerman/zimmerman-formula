#!/usr/bin/env python3
"""FXG11 A3 (AMENDMENT_A3_CRITERIA.md, committed alone first): the baryon-budget law Q = Q_base s / f_b,obs graded in
two readings (A: b Q_rule6; B: C s M_halo) x two layouts (T: total only, law local; P: profile scaled).
f_b,obs from the LCDM SHMRs coded in PA7 (Moster 2013 primary, Behroozi 2013 bracket; not framework-native,
disclosed); X-COP from its on-disk gas, stellar and hydrostatic masses. Grades: G11a KRR W1 / raw D7, G10a (QX8),
FDP1 budget, X-COP b. Reuses fxg11.py's prefix verbatim.
    nice -n 15 python3 -I -B fxg11_a3.py -> fxg11_a3.json / .out
Information only: adopts nothing, changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled."""
import os, sys, io, math, json, contextlib
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
SRC = open(os.path.join(HERE, "fxg11.py")).read().replace('OUTTAG = "fxg11"', 'OUTTAG = "fxg11_a3"', 1)
CUT = SRC.index("# ======================================================================== ARM (b1)")
NSP = {"__file__": os.path.join(HERE, "fxg11.py"), "__name__": "fxg11_a3"}
sys.argv = [NSP["__file__"]]
exec(compile(SRC[:CUT], NSP["__file__"], "exec"), NSP)
np, P, save, RES, chk = (NSP[k] for k in ("np", "P", "save", "RES", "chk"))
G, NS, LAY, asm, node, M3_base, lin, FOOTS, BINS, g_krr, gline, gsum, rM_of, NC, E, GROUPS = (NSP[k] for k in (
    "G", "NS", "LAY", "asm", "node", "M3_base", "lin", "FOOTS", "BINS", "g_krr", "gline", "gsum", "rM_of", "NC", "E", "GROUPS"))
RES["A3"] = {}
C = 5.41; S = 1.0 / (1.0 + C); GAS_DEX = 0.095
def Mph(x): return np.sqrt(0.25 + np.asarray(x, float) ** 2) - 0.5

# ---------------- SHMRs: PA7's relation block, executed verbatim, and the lane's own copy checked against it
PA7 = open(os.path.join(REPO, "particle_path_a", "PA7_forward_halo_compiler_sparc", "pa7.py")).read()
BLK = PA7[PA7.index("def mfun(x):"):PA7.index("COMBOS = ")]
SH = {"np": np, "math": math, "H": 0.674, "RHOC": 277.5 * 0.674 ** 2}
exec(compile(BLK, "pa7.py[relations]", "exec"), SH)
def lms_moster_copy(lM):
    M = 10 ** lM; M1 = 10 ** 11.590
    return np.log10(M * 2 * 0.0351 / ((M / M1) ** -1.376 + (M / M1) ** 0.608))
chk("SHMR_copy_equals_PA7", bool(np.array_equal(lms_moster_copy(SH["LMG"]), SH["SHMR_TAB"][("M", "DM")])))
REL = {"moster": ("M", "DM"), "behroozi": ("B", "DM")}
def lm200(lms, rel): return SH["lm200_of_ms"](lms, *REL[rel])
def b_of_kids(Mb, rel):
    """b = s / f_b,obs, f_b,obs = M_b,obs / M200c, stellar part = M_b minus the harness's 0.095 dex term."""
    lgMb = math.log10(Mb); return float(S * 10 ** lm200(lgMb - GAS_DEX, rel) / Mb)

ARM = dict(name=None, rel="moster", inv=False, b1=False)
def Xe_of(X, b, reading): return X * b if reading == "A" else C * b
def M3_A3(f, Mb, z, k, sup="S1", mult=1.0, t1=False):
    if ARM["name"] is None or not str(sup).startswith("R6"): return M3_base(f, Mb, z, k, sup, mult, t1)
    reading, lay = ARM["name"].split("-")
    p = node(f, "c", math.log10(Mb)); rM = rM_of(f, Mb); X = p["X"]; xs = p["xset"]
    b = 1.0 if ARM["b1"] else b_of_kids(Mb, ARM["rel"])
    if ARM["inv"]: b = 1.0 / b
    Xe = X if ARM["b1"] else Xe_of(X, b, reading)
    c0 = np.vectorize(lambda x: float(E.M3(p, x)))
    c0s = float(E.M3(p, xs)); cin = min(float(Mph(xs)), Xe)
    def M(r):
        x = np.asarray(r, float) / rM; c = c0(x)
        if lay == "P": cc = (Xe / X) * c
        else: cc = np.where(x <= xs, np.minimum(Mph(x), Xe), cin + (c - c0s) * (Xe - cin) / (X - c0s))
        return Mb * (1.0 + cc)
    return M
NS["M3_formB"] = M3_A3
def bld(f, counts="W1", **a):
    LAY.update(name="C0", scale=1.0); ARM.update(name=None, rel="moster", inv=False, b1=False); ARM.update(a)
    NS["NCNT"] = NC[counts]; NS["_cache"].clear()
    try:
        cl = NS["components"]("B", f, 3, "central", "R6cX"); return lin(asm(cl, "a1", 0.013))
    finally:
        ARM.update(name=None, rel="moster", inv=False, b1=False); NS["NCNT"] = NC["W1"]; NS["_cache"].clear()

GS = open(os.path.join(REPO, "closure_2026_12_09", "G11R1_g11a_grader_reconciliation", "g11r1.py")).read()
RAWBLK = GS[GS.index("# ---------------- RAW11 data"):GS.index("# ======================================================================== 1. THE WALK")]
exec(compile(RAWBLK, "g11r1.py[RAW11 block]", "exec"), G)
G["load_raw"]("K1000"); dK, CK = G["RAW"]["K1000"]["DATA"]["D7_as_published"]; g_S = G["g_S"]

# ======================================================================== K0
P("\n===== K0")
REFK = {("W1", "canonical"): 199.1117588282, ("W1", "alt"): 195.8266541520}
REFR = {"canonical": 58.8261340458, "alt": 63.3682174101}
for f in FOOTS:
    for nm in ("A-T", "A-P"):
        v = bld(f, "W1", name=nm, b1=True); g = g_krr(v); rel = abs(g["chi2"] / REFK[("W1", f)] - 1)
        chk(f"K0_b1|{nm}|{f}", rel <= 1e-9, chi2=g["chi2"], rel=rel)
    v = bld(f, "W1", name="A-T", b1=True); g = g_S(v, dK, CK); chk(f"K0_raw_b1|{f}", abs(g["chi2"] / REFR[f] - 1) <= 1e-6, chi2=g["chi2"])
save()

# ======================================================================== b at the KiDS bins
P("\n===== b = s / f_b,obs at the KiDS bins (stellar = M_b - 0.095 dex; M200c from the SHMR)")
LGB = [b["lmG_med"] + 0.095 + b["fe"] * NS["FIMF"]["central"] for b in BINS]
KB = {}
for rel in REL:
    bb = [b_of_kids(10 ** l, rel) for l in LGB]; KB[rel] = bb
    P(f"  {rel}: log M_b " + ", ".join(f"{l:.3f}" for l in LGB) + " -> b " + ", ".join(f"{x:.2f}" for x in bb)
      + f"; reading A X_e/X = b; reading B X_e/X = C b / X = " + ", ".join(f"{C * x / 59.486:.3f}" for x in bb))
RES["A3"]["kids_b"] = dict(lgMb=LGB, b=KB)

# ======================================================================== (1) G11a, four arms
P("\n===== (1) G11a, four arms (Moster 2013 primary)")
def cells(f, vW1, vW0, tag):
    o = {}
    for nm, v, gr in (("KRR W1 (registered)", vW1, "krr"), ("KRR W0", vW0, "krr"), ("raw K1000 D7 W1", vW1, "raw")):
        g = g_krr(v) if gr == "krr" else g_S(v, dK, CK); o[nm] = gsum(g)
        o[nm]["group_words"] = {k: ("PASSES" if g[k]["pass_"] else "FAILS") for k in GROUPS}
        P(f"  [{f}] {tag} | {nm}: {gline(g)} -> {'PASSES' if g['pass_'] else 'FAILS'}")
    return o
ARMS = ("A-T", "A-P", "B-T", "B-P")
for f in FOOTS:
    for nm in ARMS:
        RES["A3"][f"G11a|{nm}|{f}"] = cells(f, bld(f, "W1", name=nm), bld(f, "W0", name=nm), nm)
    for nm in ("A-T", "B-T"):
        g = g_krr(bld(f, "W1", name=nm, rel="behroozi")); RES["A3"][f"G11a_behroozi|{nm}|{f}"] = dict(chi2=g["chi2"])
        P(f"  [{f}] {nm} Behroozi bracket (no word) | KRR W1: chi2 {g['chi2']:.2f}")
    gm = g_krr(bld(f, "W1", name="A-T", inv=True)); c0 = RES["A3"][f"G11a|A-T|{f}"]["KRR W1 (registered)"]["chi2"]
    RES["A3"][f"MUTATE_inv_b|{f}"] = dict(chi2=gm["chi2"], bites=bool(abs(gm["chi2"] - c0) > 1.0))
    P(f"  [{f}] MUTATE b -> 1/b in A-T: chi2 {gm['chi2']:.2f} vs {c0:.2f} -> {'BITES' if abs(gm['chi2'] - c0) > 1.0 else 'DOES NOT BITE'}")
    save()

# ======================================================================== (2) G10a, QX8 algebraic grader
P("\n===== (2) G10a SPARC, QX8 algebraic grader (Upsilon free per galaxy)")
sys.path.insert(0, os.path.join(REPO, "closure_2026_11_06", "QX8_sparc_exact_field"))
with contextlib.redirect_stdout(io.StringIO()):
    import qx8 as Q8
GAL = Q8.load_sparc(); UPS = Q8.UPS
A0 = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}; XF = {f: float(node(f, "c", LGB[0])["X"]) for f in FOOTS}
LINE = {"canonical": 0.0660, "alt": 0.0658}; GN, MSUN, KPC_S = 6.6743e-11, 1.98892e30, Q8.KPC_S
def g10(f, nm, rel="moster"):
    a0 = A0[f]; rows = []; bs = []
    for q in GAL:
        GB = np.maximum(q["GB"], 1e-300); nu = Q8.nu(GB / a0)
        if nm is None: k = 1.0
        else:
            reading, lay = nm.split("-")
            Ms = UPS * q["meta"]["L36"] * 1e9; Mb = Ms + 1.33 * q["meta"]["MHI"] * 1e9
            b = S * 10 ** lm200(np.log10(np.maximum(Ms, 1.0)), rel) / Mb; bs.append(float(b[list(UPS).index(0.5)]))
            Xe = Xe_of(XF[f], b, reading)[None, :]
            if lay == "P": k = Xe / XF[f]
            else:
                rM = np.sqrt(GN * Mb * MSUN / a0)[None, :]; x = q["Rm"][:, None] / rM; mp = np.maximum(Mph(x), 1e-300)
                k = np.minimum(mp, Xe) / mp
        rows.append(Q8.fit_one(q, np.log10(np.maximum(GB * (1.0 + k * (nu - 1.0)), 1e-300))))
    st = Q8.pooled(rows); return st, (bs if bs else None)
def band_dist(u): return max(0.0, 0.50 - u, u - 0.80)
for f in FOOTS:
    st0, _ = g10(f, None); RES["A3"][f"G10a_record|{f}"] = st0
    want = {"canonical": (0.0541, 0.52), "alt": (0.0537, 0.44)}[f]
    chk(f"K0_G10a|{f}", abs(st0["rms"] - want[0]) < 6e-4 and abs(st0["U_median"] - want[1]) < 0.011, **st0)
    P(f"  [{f}] record: rms {st0['rms']:.4f} U {st0['U_median']:.2f}")
    for nm in ARMS:
        st, bs = g10(f, nm)
        ok = st["rms"] <= LINE[f] and band_dist(st["U_median"]) <= band_dist(st0["U_median"]) + 1e-12
        RES["A3"][f"G10a|{nm}|{f}"] = dict(st, word="PASSES" if ok else "FAILS", b_at_U05=dict(median=float(np.median(bs)), min=float(np.min(bs)), max=float(np.max(bs))))
        P(f"  [{f}] {nm}: rms {st['rms']:.4f} U {st['U_median']:.2f} -> G10a {'PASSES' if ok else 'FAILS'}; "
          f"b at Upsilon 0.5 median {np.median(bs):.2f} (range {np.min(bs):.2f}-{np.max(bs):.2f})")
    save()

# ======================================================================== (3) budget
P("\n===== (3) budget (FDP1): charge per original baryon of the turnaround region, in units of C")
for f in FOOTS:
    X = XF[f]; o = {}
    for reading in ("A", "B"):
        kb = [Xe_of(X, b, reading) / X * C for b in KB["moster"]]           # charge / region's original baryons = C X_e / X
        sb = [Xe_of(X, b, reading) / X * C for b in [RES["A3"][f"G10a|{reading}-T|{f}"]["b_at_U05"]["max"]]]
        mx = max(kb + sb); word = "BROKEN" if mx > C * (1 + 1e-12) else "WITHIN"
        o[reading] = dict(per_region_kids=kb, sparc_max=sb[0], word=word)
        P(f"  [{f}] reading {reading}: charge / original baryon of the region: KiDS bins " + ", ".join(f"{v:.2f}" for v in kb)
          + f"; SPARC max {sb[0]:.2f}; share C = {C} -> {word}")
    RES["A3"][f"budget|{f}"] = o
save()

# ======================================================================== (4) X-COP
P("\n===== (4) X-COP: b = s / f_b,obs at R500 (gas + stars over hydrostatic)")
from astropy.io import fits
DATA = os.path.join(REPO, "real_research", "data", "xcop")
R5J = json.load(open(os.path.join(DATA, "xcop_r500_ettori2019.json")))
def li(r, m, t):
    r = np.asarray(r, float); m = np.asarray(m, float)
    if t < r[0] or t > r[-1]: return float("nan")
    return float(10 ** np.interp(math.log10(t), np.log10(r), np.log10(m)))
XB = {}
for name in sorted(d for d in os.listdir(DATA) if os.path.isdir(os.path.join(DATA, d))):
    p_ = os.path.join(DATA, name)
    with fits.open(os.path.join(p_, f"{name}_hydro_mass.fits")) as h: hm = h[1].data.copy(); r500h = float(h[1].header["R500"])
    with fits.open(os.path.join(p_, f"{name}_fgas_profile.fits")) as h: gas = h[1].data.copy()
    hr = np.array(hm["RADIUS"], float); hM = np.array(hm["M_FORW"], float); okh = np.isfinite(hM) & (hM > 0)
    gr = np.array(gas["RADIUS"], float) * r500h; gM = np.array(gas["MGAS"], float); okg = np.isfinite(gM) & (gM > 0) & (gr > 0)
    R500 = R5J[name]["R500"] * 1e3; ms = 0.0; stars = False
    if os.path.exists(os.path.join(p_, f"{name}_mstar.fits")):
        with fits.open(os.path.join(p_, f"{name}_mstar.fits")) as h: st = h[2].data.copy()
        sr = np.array(st["RADIUS"], float); sM = np.array(st["MSTAR"], float); oks = np.isfinite(sM) & (sM > 0) & (sr > 0)
        ms = li(sr[oks], sM[oks], R500); stars = True
    mg = li(gr[okg], gM[okg], R500); mh = li(hr[okh], hM[okh], R500)
    fb = (mg + (ms if np.isfinite(ms) else 0.0)) / mh; XB[name] = dict(f_b=fb, b=S / fb, stars=stars, mgas=mg, mstar=ms, mhse=mh)
    P(f"  {name}: f_b,obs(R500) {fb:.4f} (stars {'yes' if stars else 'no'}) -> b {S / fb:.3f}")
bv = np.array([v["b"] for v in XB.values() if np.isfinite(v["b"])])
xw = "UNMOVED" if np.all(np.abs(bv - 1) <= 0.10) else "NOT EVALUABLE"
RES["A3"]["xcop"] = dict(clusters=XB, n=len(bv), median_b=float(np.median(bv)), min_b=float(bv.min()), max_b=float(bv.max()), word=xw)
P(f"  X-COP: n {len(bv)}, b median {np.median(bv):.3f} (range {bv.min():.3f}-{bv.max():.3f}) -> {xw}")
save()

# ======================================================================== words
P("\n===== words")
for f in FOOTS:
    W = {}
    for nm in ARMS:
        g11 = RES["A3"][f"G11a|{nm}|{f}"]["KRR W1 (registered)"]["row_pass"]; bud = RES["A3"][f"budget|{f}"][nm[0]]["word"]
        g10 = RES["A3"][f"G10a|{nm}|{f}"]["word"]
        rows = [r for r, bad in (("G11a", not g11), ("budget", bud == "BROKEN"), ("G10a", g10 == "FAILS"), ("X-COP", xw != "UNMOVED")) if bad]
        W[nm] = dict(word="BARYON-BUDGET LAW PASSES G11a" if not rows else "FAILS", rows=rows)
        P(f"  [{f}] {nm}: {W[nm]['word']} {rows if rows else ''}")
    best = [nm for nm in ARMS if not W[nm]["rows"]]
    W["overall"] = "BARYON-BUDGET LAW PASSES G11a" if best else "FAILS"
    P(f"  [{f}] OVERALL: {W['overall']}")
    RES["A3"][f"words|{f}"] = W
save()
P("A3 done. Information only; adopts nothing; changes no gate word.")
