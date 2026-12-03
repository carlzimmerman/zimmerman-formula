"""L189Z1 (FROZEN_CRITERIA.md, e43d0b1e82): form B's own deep-MOND BTFR zero point at z = 2.0 to 2.5.

Form B around a slow (v_L < v*(z)) disc: the law's own halo inside the third caustic R_3, XJ1's exact junction beyond it
(RGD1's reading B6, graded; C6 = XJ1's literal cap, reported). No separate retained halo (route E's cold sector is retired).
Statistic: Delta = log10[a0_inf / a0(0)], a0_inf = g_obs (g_obs - g_bar) / g_bar (the law inverted at the measured radius).
XJ1's layout (halo, surf_kpc, m_nfw) is executed read-only from the prefix of xj1_lens3.py, the way RGD1 does.
SI throughout. Footings never pooled. kappa = 1/2 FITTED. Adopts nothing.
Usage: python3 l189z1.py [--twin T1]   (T1 = RGD1's wrong twin: R_fold in place of R_3)
"""
import os, sys, io, json, math, csv, contextlib
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
TWIN = "--twin" in sys.argv and sys.argv[sys.argv.index("--twin") + 1] or None
RCOL = 2 if TWIN == "T1" else 7
OUT = []; CHK = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
def check(name, ok, msg=""):
    CHK.append((name, bool(ok))); P(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  ({msg})" if msg else ""))

G = 6.67430e-11; MSUN = 1.98892e30; KPC = 3.0856775814913673e19
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; FOOT = ("canonical", "alt")

# ------------------------------------------------------------------ XJ1's layout, read-only (RGD1's loader)
XJD = os.path.join(REPO, "closure_2026_11_14", "XJ1_exact_junction_zero_velocity_surface")
_src = open(os.path.join(XJD, "xj1_lens3.py")).read(); _cut = _src.index("# ---------------- JNT2's boundary (main mode), copied")
XNS = {"__file__": os.path.join(XJD, "xj1_lens3.py"), "__name__": "xj1_lens3_lib"}
_argv = sys.argv; sys.argv = [_argv[0]]
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(_src[:_cut], "xj1_lens3_prefix", "exec"), XNS)
sys.argv = _argv
x_halo, x_surf, x_m_nfw = XNS["halo"], XNS["surf_kpc"], XNS["m_nfw"]
sys.path.insert(0, os.path.join(REPO, "closure_2026_11_13", "JNT2_crossing_speed_joint")); import jnt2_common as C
for ft in FOOT: assert abs(C.A0[ft] / A0[ft] - 1) < 1e-12

_LAY = {}
def layout(ft, lMb, z):
    key = (ft, round(lMb, 9), round(z, 6))
    if key not in _LAY:
        X, xs, xta, xf, rM = x_halo(ft, lMb, z)
        _LAY[key] = dict(X=float(X), rs=float(xs * rM), rta=float(xta * rM), rM=float(rM), Rfold=float(xf * rM),
                         R3=float(x_surf(ft, z, lMb, RCOL)) * KPC, mt=float(x_m_nfw(xta / xs)))
    return _LAY[key]
def CR(L, r):
    """XJ1's reference cold mass in units of M_b (NFW shape, X at turnaround)."""
    return L["X"] * np.asarray(x_m_nfw(np.minimum(np.asarray(r, float), L["rta"]) / L["rs"]), float) / L["mt"]

# ------------------------------------------------------------------ baryons, law, form B
def Mdisc(r, Mb, re):
    Rd = re / 1.678; u = np.asarray(r, float) / Rd
    return Mb * MSUN * (1.0 - (1.0 + u) * np.exp(-u))          # kg
def gbar(r, Mb, re): return G * Mdisc(r, Mb, re) / np.asarray(r, float) ** 2
def glaw(gN, a0): gN = np.asarray(gN, float); return 0.5 * gN + np.sqrt(0.25 * gN * gN + a0 * gN)
def mlaw(r, Mb, re, a0):
    gN = gbar(r, Mb, re); return (glaw(gN, a0) - gN) * np.asarray(r, float) ** 2 / (G * Mb * MSUN)
def mcold(r, Mb, re, a0, L, cap=False, R3=None):
    R3 = L["R3"] if R3 is None else R3; X = L["X"]
    if not math.isfinite(R3): m = mlaw(r, Mb, re, a0); return np.minimum(m, X) if cap else m
    ml3 = float(mlaw(R3, Mb, re, a0)); CR3 = float(CR(L, R3))
    t = max(0.0, (X - min(ml3, X)) / (X - CR3)) if X > CR3 else 0.0
    Cin = min(ml3, X) if cap else ml3
    inner = np.minimum(mlaw(r, Mb, re, a0), X) if cap else mlaw(r, Mb, re, a0)
    return np.where(np.asarray(r) <= R3, inner, Cin + t * (CR(L, r) - CR3))
def gB(r, Mb, re, a0, L, cap=False, R3=None):
    return gbar(r, Mb, re) + G * Mb * MSUN * mcold(r, Mb, re, a0, L, cap, R3) / np.asarray(r, float) ** 2
def a0_inf(g, gb): return g * (g - gb) / gb
def a0_inf_MUT(g, gb): return g * g / gb                      # twin T3
def dlogM_atV(g_target, r, re, a00, Mb):
    lo, hi = math.log10(Mb) - 4, math.log10(Mb) + 4
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if glaw(gbar(r, 10 ** mid, re), a00) < g_target: lo = mid
        else: hi = mid
    return 0.5 * (lo + hi) - math.log10(Mb)

# ------------------------------------------------------------------ a0(z): Lambda and the DESI DR2 envelope (A')
DCSV = os.path.join(REPO, "sonnet55_push", "puzzle_32pi", "p13c_desi_dr2_chains_a0z.csv")
SNF = ("DESI+CMB+Pantheon+", "DESI+CMB+Union3", "DESI+CMB+DESY5")
_q = {(r["fit"], float(r["z"])): r for r in csv.DictReader(open(DCSV))}
ZD = np.array(sorted({z for (f, z) in _q if f in SNF}))
DLO = np.array([min(float(_q[(F, z)]["q16"]) for F in SNF) for z in ZD])
DHI = np.array([max(float(_q[(F, z)]["q84"]) for F in SNF) for z in ZD])
DMID = np.array([float(np.median([float(_q[(F, z)]["q50"]) for F in SNF])) for z in ZD])
def ratio(case, z):
    if case == "Lambda": return 1.0
    return float(np.interp(z, ZD, {"DESI-lo": DLO, "DESI-mid": DMID, "DESI-hi": DHI}[case]))
CASES = ("Lambda", "DESI-mid", "DESI-hi", "DESI-lo")

# ------------------------------------------------------------------ rivals (paper_numbers.py S4, copied)
OM, OL, H0_KMS = 0.315, 0.685, 67.4; hh = H0_KMS / 100
E = lambda z: math.sqrt(OM * (1 + z) ** 3 + OL)
fN = lambda x: math.log(1 + x) - x / (1 + x)
def c_DM14(M, z):
    a = 0.520 + (0.905 - 0.520) * math.exp(-0.617 * z ** 1.21); b = -0.101 + 0.026 * z
    return 10 ** (a + b * math.log10(M * hh / 1e12))
def c_D08(M, z): return 5.71 * (M * hh / 2e12) ** (-0.084) * (1 + z) ** (-0.47)
def ratio_halo(z, cfun, M, dlogc):
    c0, cz = cfun(M, 0.0), cfun(M, z) * 10 ** dlogc
    return E(z) ** (4 / 3) * (cz ** 2 / fN(cz)) / (c0 ** 2 / fN(c0))
def lcdm_band(z):
    v = [math.log10(ratio_halo(z, cf, M, d)) for cf in (c_DM14, c_D08) for M in (1e11, 1e12) for d in (-0.11, 0.0, 0.11)]
    return min(v), max(v)

# ------------------------------------------------------------------ targets (ledger, read-only)
sys.path.insert(0, os.path.join(REPO, "prep_2026", "a0z_crossscale"))
with contextlib.redirect_stdout(io.StringIO()):
    import highz_target_ledger_verified_2026 as LED
NAMES = ("OLAS M0717-02064", "OLAS M1149-00683", "SL2S 0217", "A1689B11")
INWIN = ("OLAS M0717-02064", "A1689B11")
def corners(o):
    z, Ms, Mm = o["z"], o["Mstar"], o.get("Mmol"); lMs = math.log10(Ms)
    if Mm is not None and o.get("Mmol_tag") == "PUB-UPPERLIM": Mlo, Mhi = Ms, Ms + 2 * Mm
    elif Mm is not None: Mlo, Mhi = Ms + Mm, Ms + 2 * Mm
    else:
        mm = Ms * float(LED.mu_mol_tacconi(z, lMs)); Mlo, Mhi = Ms + 0.5 * mm, Ms + 2 * mm
    re = o.get("Rsize") or float(LED.re_vdw14_kpc(z, lMs))
    rm = (o["Rout"],) if o.get("Rout") else (2 * re, 3 * re)
    return [(Mb, re, r) for Mb in (Mlo, Mhi) for r in rm]
TROWS = {o["name"]: o for o in LED.T if o["name"] in NAMES}
assert set(TROWS) == set(NAMES)

# ------------------------------------------------------------------ one evaluation
def evaluate(ft, Mb, re_kpc, r_kpc, z, case, cap=False, R3=None, inv=a0_inf):
    a00 = A0[ft]; a0z = a00 * ratio(case, z); L = layout(ft, math.log10(Mb), z)
    r, re = r_kpc * KPC, re_kpc * KPC
    gb = float(gbar(r, Mb, re)); g = float(gB(r, Mb, re, a0z, L, cap, R3)); g0 = float(glaw(gb, a00))
    return dict(Delta=math.log10(inv(g, gb) / a00), dlogV=0.5 * math.log10(g / g0), dlogM=dlogM_atV(g, r, re, a00, Mb),
                y=gb / a00, r_over_R3=r / (L["R3"] if R3 is None else R3), R3_kpc=L["R3"] / KPC, Rfold_kpc=L["Rfold"] / KPC,
                X=L["X"], rs_kpc=L["rs"] / KPC, rta_kpc=L["rta"] / KPC, rM_kpc=L["rM"] / KPC, mt=L["mt"],
                mlaw_R3=float(mlaw(L["R3"], Mb, re, a0z)), a0z=a0z)

P(f"L189Z1 form B's BTFR zero point at z = 2-2.5 (criteria e43d0b1e82){'   TWIN ' + TWIN if TWIN else ''}")
P("kappa = 1/2 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.\n")
RES = dict(lane="L189Z1", criteria="e43d0b1e82", twin=TWIN, checks={}, targets={}, grid={}, rivals={}, words={})

# ------------------------------------------------------------------ checks
P("Checks")
for ft, ref in (("canonical", 21.65), ("alt", 21.62)):
    if TWIN: break
    sh = json.load(open(os.path.join(XJD, "shells", f"xj1_shells_{ft}_M10.45.json")))["at_z"]["2.2"]["R_3"]
    v = x_surf(ft, 2.2, 10.45, 7)
    check(f"K1 [{ft}] surf_kpc col 7 at z 2.2, log M_b 10.45 = shell file R_3", abs(v / sh - 1) < 1e-9 and abs(v - ref) < 0.01, f"{v:.4f} kpc vs {sh:.4f}")
k2 = max(abs(evaluate(ft, 1e9, 1.0, 1.0, 2.5, "Lambda")["Delta"]) for ft in FOOT)
check("K2 inside R_3 (1e9 Msun, r 1 kpc, z 2.5, Lambda): Delta = 0", k2 < 1e-12, f"max |Delta| {k2:.1e}")
k3a = max(abs(evaluate(ft, 1e8, 0.4, r, 2.5, "Lambda", R3=math.inf)["Delta"]) for ft in FOOT for r in (1, 3, 8, 20))
L0 = layout("canonical", 9.0, 2.5); rr = np.geomspace(0.5, 30, 7) * KPC
k3b = float(np.max(np.abs(mcold(rr, 1e9, 1.0 * KPC, A0["canonical"], L0, R3=1e-6 * KPC) - CR(L0, rr))))
check("K3 R_3 -> inf gives the law at every radius; R_3 -> 0 gives the pure reference", k3a < 1e-12 and k3b < 1e-6, f"{k3a:.1e}, {k3b:.1e}")
gN_ = np.geomspace(1e-4, 1e-1, 4) * A0["canonical"]
k4 = float(np.max(np.abs(a0_inf(glaw(gN_, A0["canonical"]), gN_) / A0["canonical"] - 1)))
k4m = float(np.max(np.abs(a0_inf_MUT(glaw(gN_, A0["canonical"]), gN_) / A0["canonical"] - 1)))
check("K4 deep limit: the inversion returns a0 exactly", k4 < 1e-9, f"{k4:.1e}")
check("T3 (twin bites) the mutated inversion g^2/g_bar fails K4", k4m > 1e-9, f"{k4m:.2e}")
i2 = int(np.argmin(abs(ZD - 2.0)))
check("K-D DESI envelope at z = 2 is -0.099 to -0.029 dex", abs(math.log10(DLO[i2]) + 0.099) < 0.0015 and abs(math.log10(DHI[i2]) + 0.029) < 0.0015,
      f"{math.log10(DLO[i2]):+.4f} to {math.log10(DHI[i2]):+.4f}; centre {math.log10(DMID[i2]):+.4f}")
lo25, hi25 = lcdm_band(2.5); KL = abs(lo25 - 0.23) <= 0.02 and abs(hi25 - 0.46) <= 0.02
check("K-L LCDM emergent band at z = 2.5 within 0.02 of +0.23 / +0.46", KL, f"{lo25:+.3f} to {hi25:+.3f}")
LCDM_LO25 = lo25 if KL else 0.23
check("K-H log E(2.5) = +0.58 within 0.01", abs(math.log10(E(2.5)) - 0.58) <= 0.01, f"{math.log10(E(2.5)):+.4f}")
RES["checks"] = {n: ok for n, ok in CHK}

# ------------------------------------------------------------------ T2: the retired L189 halo on top of the law
def nfw_enc(M200, z, r):
    Hz = H0_KMS * 1e3 / 3.0856775814913673e22 * E(z); r200 = (G * M200 * MSUN / (100 * Hz ** 2)) ** (1 / 3); c = c_DM14(M200, z)
    return M200 * MSUN * fN(c * r / r200) / fN(c), r200
Mh, r200 = nfw_enc(3e11, 2.5, 3 * KPC)
t2 = {}
for ft in FOOT:
    r, re = 3 * KPC, 1.2 * KPC; gb = float(gbar(r, 1e10, re)); g = float(glaw(gb, A0[ft])) + G * Mh / r ** 2
    t2[ft] = dict(Delta=math.log10(a0_inf(g, gb) / A0[ft]), dark_frac_in_3kpc=Mh / (Mh + Mdisc(r, 1e10, re)))
check("T2 (twin bites) L189's retired 3e11 halo on top of the law gives Delta >= +0.1 at 1e10 Msun, 3 kpc",
      all(v["Delta"] >= 0.1 for v in t2.values()) if not TWIN else True,
      "; ".join(f"{f[:3]} Delta {v['Delta']:+.3f}, dark fraction {v['dark_frac_in_3kpc']:.2f}" for f, v in t2.items()) + f"; r200 {r200 / KPC:.0f} kpc")
RES["twin_T2"] = t2

# ------------------------------------------------------------------ targets
P("\nTargets (each at its own z, then at z = 2.07 and 2.5): corners (M_b, r_e, r_meas)")
for nm in NAMES:
    o = TROWS[nm]; RES["targets"][nm] = {}
    for zlab, z in (("own", o["z"]), ("2.07", 2.07), ("2.5", 2.5)):
        for ft in FOOT:
            rows = []
            for (Mb, re, r) in corners(o):
                vL = C.vL_kms(Mb, z); vs = C.vstar_kms(ft, z)
                row = dict(Mb=Mb, re_kpc=re, r_kpc=r, vL_kms=vL, vstar_kms=vs)
                for cs in CASES: row[cs] = evaluate(ft, Mb, re, r, z, cs)
                row["C6_Lambda"] = evaluate(ft, Mb, re, r, z, "Lambda", cap=True)
                rows.append(row)
            RES["targets"][nm][f"{zlab}|{ft}"] = rows
            if zlab == "own" or nm in INWIN:
                P(f"  {nm} z {z:.3f} [{ft}]")
                for w in rows:
                    L_, D_ = w["Lambda"], w["DESI-mid"]
                    P(f"    M_b {w['Mb']:.2e} r_e {w['re_kpc']:.2f} r {w['r_kpc']:.2f} kpc | y {L_['y']:.3f} R_3 {L_['R3_kpc']:.2f} kpc r/R_3 {L_['r_over_R3']:.2f} "
                      f"m_law(R_3) {L_['mlaw_R3']:.2f} X {L_['X']:.2f} | Lambda: Delta {L_['Delta']:+.4f} dlogV {L_['dlogV']:+.4f} dlogM {L_['dlogM']:+.4f} "
                      f"| DESI mid {D_['Delta']:+.4f} [hi {w['DESI-hi']['Delta']:+.4f}, lo {w['DESI-lo']['Delta']:+.4f}] | C6 {w['C6_Lambda']['Delta']:+.4f} "
                      f"| v_L {w['vL_kms']:.0f} < v* {w['vstar_kms']:.0f}")
m1 = all(w["vL_kms"] < w["vstar_kms"] for nm in NAMES for k, rows in RES["targets"][nm].items() for w in rows)
check("M1 every target corner is slower than v*(z) (rule 6 applies, not the hot rule)", m1)

# ------------------------------------------------------------------ grid
P("\nGrid (r_e = r / 2.5), Delta under Lambda [DESI mid]:")
for z in (2.07, 2.5):
    for ft in FOOT:
        g = {}
        for lMb in (8.0, 8.5, 9.0, 9.5, 10.0, 10.5):
            for r in (1, 2, 3, 5, 8):
                g[f"{lMb}|{r}"] = {cs: evaluate(ft, 10 ** lMb, r / 2.5, r, z, cs) for cs in ("Lambda", "DESI-mid", "DESI-hi")}
        RES["grid"][f"{z}|{ft}"] = g
        P(f"  z {z} [{ft}]  rows log M_b, columns r = 1 2 3 5 8 kpc")
        for lMb in (8.0, 8.5, 9.0, 9.5, 10.0, 10.5):
            P(f"    {lMb:4.1f} R_3 {g[f'{lMb}|1']['Lambda']['R3_kpc']:5.2f} | " + "  ".join(
                f"{g[f'{lMb}|{r}']['Lambda']['Delta']:+.3f} [{g[f'{lMb}|{r}']['DESI-mid']['Delta']:+.3f}]" for r in (1, 2, 3, 5, 8)))

# ------------------------------------------------------------------ words
P("\nRivals and words")
for z in (2.07, 2.5):
    lo, hi = lcdm_band(z); RES["rivals"][str(z)] = dict(lcdm_lo=lo, lcdm_hi=hi, hubble=math.log10(E(z)))
    P(f"  z {z}: LCDM emergent {lo:+.3f} to {hi:+.3f}; a0 ~ H(z) {math.log10(E(z)):+.3f}")
for z in (2.07, 2.5):
    e = [math.log10(ratio_halo(z, c_DM14, 1e12, d)) for d in (-0.11, 0.0, 0.11)]
    RES["rivals"][str(z)]["dm14_1e12"] = e
    P(f"  information (no word): DM14 at M = 1e12 only, dlogc -0.11 / 0 / +0.11, z {z}: " + " / ".join(f"{v:+.3f}" for v in e))
def word(gap): return "SEPARATES" if gap >= 0.26 else "SEPARATES AT 0.10 ONLY" if gap >= 0.20 else "DOES NOT SEPARATE"
for ft in FOOT:
    for cs in ("Lambda", "DESI-mid", "DESI-hi"):
        vals = [w[cs]["Delta"] for nm in INWIN for w in RES["targets"][nm][f"own|{ft}"]]
        vals += [v[cs]["Delta"] for v in RES["grid"][f"2.5|{ft}"].values()]
        DB = max(vals); gap = LCDM_LO25 - DB; gH = math.log10(E(2.5)) - DB
        RES["words"][f"{ft}|{cs}"] = dict(Delta_B_max=DB, Delta_B_min=min(vals), gap_lcdm=gap, word_lcdm=word(gap), gap_hubble=gH, word_hubble=word(gH))
        P(f"  [{ft}] {cs:8s}: form B Delta over in-window targets + z 2.5 grid {min(vals):+.4f} to {DB:+.4f}; gap to LCDM lower edge {gap:+.3f} -> {word(gap)}; "
          f"to a0 ~ H(z) {gH:+.3f} -> {word(gH)}")
    inw = [w["Lambda"]["Delta"] for nm in INWIN for w in RES["targets"][nm][f"own|{ft}"]]
    zw = "FORM B ZERO POINT = 0.00" if max(abs(v) for v in inw) <= 0.01 else "FORM B ZERO POINT MOVES"
    RES["words"][f"{ft}|zero_point"] = dict(word=zw, range=[min(inw), max(inw)])
    P(f"  [{ft}] Lambda, in-window target corners: Delta {min(inw):+.4f} to {max(inw):+.4f} -> {zw}")

P(f"\nchecks {sum(ok for _, ok in CHK)} of {len(CHK)} pass")
RES["n_checks"] = [sum(ok for _, ok in CHK), len(CHK)]
tag = f"_{TWIN}" if TWIN else ""
json.dump(RES, open(os.path.join(HERE, f"l189z1{tag}.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, f"l189z1{tag}.out"), "w").write("\n".join(OUT) + "\n")
