#!/usr/bin/env python3
"""DR4LIT8: is the Khoperskov P3 local-dark-density exclusion like-for-like?

Converts form B's flattened near-Sun phantom (CFG553's PD = the full QUMOND field on the McMillan17 census
baryons) to its spherical equivalent at R0 -- the angular average of rho_ph on the sphere r = R0, which is
identically dM(<r)/dr / (4 pi r^2) -- and compares Khoperskov et al.'s q = 1 spherical-halo value with it.

Frozen criteria: FROZEN_CRITERIA.md (committed alone, 02ec1320af). Information only. No gate word moves.
kappa = 1/2 FITTED; footings never pooled; nothing outside this lane is written. Machinery is executed
read-only from the record (CFG532 -> CFG516 -> CFG514), exactly as CFG553 imports it.

Run:  python3 -B dr4lit8_run.py            (exit 0 all checks pass, 2 a check failed)
      DR4LIT8_MUTATE=1 python3 -B dr4lit8_run.py   (midplane value used as the spherical equivalent; must exit 1)
      DR4LIT8_MUTATE=2 python3 -B dr4lit8_run.py   (word rule flipped; must exit 1)
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "2"
import sys, json, math, time, io, hashlib, contextlib, subprocess, warnings
import numpy as np
np.seterr(all="ignore")          # CFG514's McMillan model is evaluated to R = 3 Mpc by the grid; overflow is harmless

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
MUT = os.environ.get("DR4LIT8_MUTATE", "0")
TAG = "_MUTATE" + MUT if MUT in ("1", "2") else ""

SEALED = os.path.join(REPO, "campaign_fresh_gravity", "CFG553_sealed_gaia_dr4_predictions", "cfg553_predictions.json")
DECISION = os.path.join(REPO, "prep_2026", "gaia_dr4_prep", "OWNER_DECISION_2026-11-24b_DR4_MILKY_WAY_SEAL.md")
SEALED_SHA = "f8bea44f44c8117ddd395c08e476315a774aabce7289a36c4e506c6f11ccf4b9"
DECISION_SHA = "f060081b6fe77b3555539f178026cf4192040d917626525750e2fc86951da667"
SCORER_DIR = os.path.join(REPO, "closure_2026_11_24", "MWB1_milky_way_dr4_scorer")
SCORER = os.path.join(SCORER_DIR, "mwb1_score.py")
SCORER_SHA = "661cc415916148558b59ecbcf371cb5e79f9b86228614ce4702bef7ee962f6dd"
LIT7 = os.path.join(REPO, "deepseek_push", "AGENTS_2026_12_21_DR4_SWING2", "DR4LIT7_third_party_dr4_mw_score")
LIT7_PRIMARY = os.path.join(LIT7, "mwb1_khoperskov_2612.26826_primary.json")

FOOTS = ("canonical", "alt")
MSUNPC3_GEVCM3 = 1.98847e30 * 299792458.0 ** 2 / 1.602176634e-10 / 3.0856775814913673e18 ** 3
MSTAR, MSTAR_ERR = 5.43e10, 0.57e10
DS = MSTAR_ERR / MSTAR
S_LIST = [1 - DS, 1 - DS / 2, 1.0, 1 + DS / 2, 1 + DS]
S_LAB = ["s-", "s-/2", "s1", "s+/2", "s+"]
# measurements, verbatim from DR4LIT7 VALUES.md (no new fetch)
MEAS = {"primary": (0.0117, 0.0008), "slow": (0.0118, 0.00065), "fast": (0.0116, 0.0007)}
Z11 = 1.1                 # kpc, the record's K_z row height
MU, WT = np.polynomial.legendre.leggauss(200)

OUT, CHECKS = [], []


def P(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True); OUT.append(s)


def check(cond, msg):
    CHECKS.append((bool(cond), msg)); P(f"  [{'PASS' if cond else 'FAIL'}] {msg}")
    return bool(cond)


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


T0 = time.time()
P("=" * 112)
P(f"DR4LIT8  spherical-equivalent P3   {'*** MUTATE ' + MUT + ' ***' if MUT else 'PRIMARY'}")
P("Information only. kappa = 1/2 FITTED; footings never pooled; DR4LIT7's sealed label stands as that lane's.")
P("=" * 112)

# ------------------------------------------------------------------ C1 hash gates
P("\n--- C1 hash gates")
ok_sealed = sha(SEALED) == SEALED_SHA
ok_dec = sha(DECISION) == DECISION_SHA
ok_scorer = sha(SCORER) == SCORER_SHA
P(f"  sealed CFG553  sha256 {sha(SEALED)}")
P(f"  decision file  sha256 {sha(DECISION)}")
P(f"  scorer         sha256 {sha(SCORER)}")
check(ok_sealed and ok_dec, "C1 hash gates: the sealed CFG553 predictions and the owner decision file are the sealed bytes")
SEAL = json.load(open(SEALED))

# ------------------------------------------------------------------ record machinery, executed read-only
P("\n--- record machinery (read-only exec of CFG514's committed head, then CFG516's definition block)")
# CFG553 imports through CFG532's head, which loads an external TeX compilation that is not in this checkout
# (_external_data/cfg532_work/...). The chain CFG532 -> CFG516 -> CFG514 is therefore entered one level lower:
# CFG514's committed head, then CFG516's committed definitions (its lines 100-234, verbatim, no main loop).
# Nothing is edited. That this route reproduces CFG553's sealed PD and RM-phi values exactly is checks C2 / C3.
SRC514 = os.path.join(REPO, "campaign_fresh_gravity", "CFG514_directional_milky_way", "cfg514_directional.py")
SRC516 = os.path.join(REPO, "campaign_fresh_gravity", "CFG516_round_cold_energy", "cfg516_mw.py")
src = open(SRC514).read()
head = src.split("# ------------------------------------------------------------------ build the framework / rival")[0]
N5 = {"__file__": os.path.abspath(SRC514)}
os.environ.pop("CFG532_MUTATE", None)
with contextlib.redirect_stdout(io.StringIO()), warnings.catch_warnings():
    warnings.simplefilter("ignore")
    exec(compile(head, "cfg514_head", "exec"), N5)
N5["GR"] = N5["Grid"]()                     # CFG516 builds its own GR = Grid() before its definitions
N5["Q_MUT"] = 0.3                           # CFG516's homeoid axis ratio (evaluated at def time; not used here)
_l516 = open(SRC516).read().split("\n")
with contextlib.redirect_stdout(io.StringIO()), warnings.catch_warnings():
    warnings.simplefilter("ignore")
    exec(compile("\n".join(_l516[99:235]), "cfg516_defs", "exec"), N5)
G, A0, GR, nu_mono = N5["G"], N5["A0"], N5["GR"], N5["nu_mono"]
Base, build_PD, flux_mass, Mtab, RS = N5["Base"], N5["build_PD"], N5["flux_mass"], N5["Mtab"], N5["RS"]
FieldModel, Mcold_phi, Mcold_v = N5["FieldModel"], N5["Mcold_phi"], N5["Mcold_v"]
KZ_UNIT, R0 = N5["KZ_UNIT"], N5["R0"]
rho_mcm, rho_stars = N5["rho_baryon"], N5["rho_stars_only"]
P(f"  grid {GR.n}x{GR.n} cells, R and |z| to {GR.Re[-1]:.0f} kpc; record R0 = {R0} kpc; 2 pi G unit {KZ_UNIT:.6f}")


def rho_b1(s):
    return lambda R, z: s * rho_stars(R, z) + (rho_mcm(R, z) - rho_stars(R, z))


def sphere_avg(fun, r):
    """(1/2) int_{-1}^{1} f(r sqrt(1-mu^2), r|mu|) dmu, in Msun/pc^3 (grid densities are Msun/kpc^3)."""
    R = r * np.sqrt(np.maximum(1.0 - MU ** 2, 0.0)); z = r * np.abs(MU)
    return 0.5 * float(np.sum(WT * np.asarray(fun(R, z), float))) / 1e9


def slab(fun, lo, hi):
    """mean density over lo <= |z| <= hi at R0, Msun/pc^3 (trapezoid)."""
    zz = np.linspace(lo, hi, 1801); rr = np.full_like(zz, R0)
    return float(np.trapz(fun(rr, zz), zz)) / (hi - lo) / 1e9


def dist(m, sig, lo, hi):
    """MWB1's distance to a band, in sigma; 0 inside."""
    if lo <= m <= hi:
        return 0.0, "inside"
    if m > hi:
        return (m - hi) / sig, "above"
    return (lo - m) / sig, "below"


# ------------------------------------------------------------------ the per-variant build
ROWS = {}
for foot in FOOTS:
    ROWS[foot] = {}
    for s, lab in zip(S_LIST, S_LAB):
        key = f"B1_{lab}"
        rb = rho_b1(s)
        base = Base(key, rb)                       # CFG532's Mix([(stars, s), (gas, 1)]) by linearity
        pd, rho_ph = build_PD(base, 1.0, foot)
        mid = float(pd.gm.rho_d(np.array([R0]), np.array([0.0]))[0]) / 1e9
        sph = sphere_avg(pd.gm.rho_d, R0)
        sph817 = sphere_avg(pd.gm.rho_d, 8.17)
        # route B: the record's own spherical-equivalent construction (dM_ph/dr / 4 pi r^2; CFG516's RM-phi)
        Mc = flux_mass(pd.gm.gRz, RS) - base.Menc
        dMdr = np.gradient(Mc, RS)
        rB = float(np.interp(math.log(R0), np.log(RS), dMdr)) / (4 * math.pi * R0 ** 2) / 1e9
        # baryon leakage on the same sphere, and the baryon-only vertical force
        bav = sphere_avg(rb, R0)
        _, dzN = base.m.gRz(np.array([R0]), np.array([Z11]))
        K_N = float(dzN[0]) / KZ_UNIT
        K_PD = float(pd.Kz(np.array([R0]), np.array([Z11]))[0]) / KZ_UNIT
        K_ph = K_PD - K_N
        r11 = math.hypot(R0, Z11)
        M_ph_r11 = float(flux_mass(pd.gm.gRz, [r11])[0]) - float(Mtab(base.Menc, np.array([r11]))[0])
        M_req = 2 * math.pi * 1e6 * K_ph * r11 ** 3 / Z11       # spherical M(<r11) that gives the same K_z
        rho_Keq = sph * (M_req / M_ph_r11)
        # would a spherical model renormalised to that K_z survive the in-plane force?
        zc = float(GR.zc[0])
        vN = math.sqrt(max(R0 * float(base.m.gRz(np.array([R0]), np.array([zc]))[0][0]), 0.0))
        fm_phi = FieldModel(base, 1.0, Mcold=Mc)
        vphi = math.sqrt(max(R0 * float(fm_phi.gRz(np.array([R0]), np.array([zc]))[0][0]), 0.0))
        fK = M_req / M_ph_r11
        vK = math.sqrt(max(vN ** 2 + fK * (vphi ** 2 - vN ** 2), 0.0))
        # a spherical model with the record's phantom radial shape, renormalised to Khoperskov's own v_c(R0)
        VMEAS = 236.8
        fV = (VMEAS ** 2 - vN ** 2) / max(vphi ** 2 - vN ** 2, 1e-30)
        rho_Veq = sph * fV
        ROWS[foot][key] = dict(s=s, rho_mid=mid, rho_sph=sph, rho_sph_R0_8p17=sph817, rho_routeB=rB,
                               rho_b_mid=float(rb(np.array([R0]), np.array([0.0]))[0]) / 1e9,
                               rho_pole_over_plane=float(pd.gm.rho_d(np.array([zc]), np.array([R0]))[0]) / 1e9 / mid,
                               rho_b_sphere=bav, Kz11_PD=K_PD, Kz11_baryon=K_N, Kz11_phantom=K_ph,
                               M_phantom_lt_r11=M_ph_r11, M_required_for_Kz=M_req, rho_Kz_equivalent=rho_Keq,
                               vc_R0_baryon=vN, vc_R0_RMphi=vphi, vc_R0_Kz_renormalised=vK,
                               f_vc=fV, rho_vc_equivalent=rho_Veq,
                               slab_0_1p1=slab(pd.gm.rho_d, 0.0, 1.1), slab_1p1_2p0=slab(pd.gm.rho_d, 1.1, 2.0))
        P(f"  [{foot:<9}] {key:<8} midplane {mid:.5f}  rho_sph {sph:.6f}  routeB {rB:.6f}  "
          f"<rho_b> {bav:.5f}  Kz_ph {K_ph:.1f}  rho_Kz {rho_Keq:.5f}  v_c(b,N) {vN:.1f}  v_c(RMphi) {vphi:.1f}  "
          f"v_c(Kz-scaled) {vK:.1f}")

# sealed model values, read from the sealed JSON
SEALB = {foot: {m: SEAL["bands"][foot][m]["P3_rho_dark_Msun_pc3"] for m in ("RMv", "RMphi", "PD", "NFW")}
         for foot in FOOTS}
SEALP = {foot: {m: SEAL["predictions"][foot][m]["B1_s1"]["P3"]["rho_dark_Msun_pc3"] for m in ("RMv", "RMphi", "PD")}
         for foot in FOOTS}

# ------------------------------------------------------------------ bands
BAND = {}
for foot in FOOTS:
    for q, f in (("rho_sph", "rho_sph"), ("rho_mid", "rho_mid"), ("rho_routeB", "rho_routeB"),
                 ("rho_Kz", "rho_Kz_equivalent"), ("rho_vc", "rho_vc_equivalent")):
        v = [ROWS[foot][f"B1_{l}"][f] for l in S_LAB]
        BAND[f"{foot}|{q}"] = dict(central=ROWS[foot]["B1_s1"][f], lo=min(v), hi=max(v),
                                   cv=np.std(v) / abs(np.mean(v)), at_s=v)
    for m in ("RMv", "RMphi", "PD"):
        BAND[f"{foot}|sealed_{m}"] = dict(central=SEALP[foot][m], lo=SEALB[foot][m]["lo"],
                                          hi=SEALB[foot][m]["hi"], at_s=SEALB[foot][m]["at_s"])

# ------------------------------------------------------------------ C2 / C3 reproduction of the sealed values
P("\n--- C2 / C3 reproduction of the sealed per-model values")
d2 = max(abs(ROWS[f]["B1_s1"]["rho_mid"] / SEALP[f]["PD"] - 1) for f in FOOTS)
check(d2 < 1e-6, f"C2 the PD midplane phantom density re-derived equals the sealed PD P3 value "
                 f"({SEALP['canonical']['PD']:.5f} / {SEALP['alt']['PD']:.5f}); max rel dev {d2:.1e} (< 1e-6)")
d3 = max(abs(ROWS[f]["B1_s1"]["rho_routeB"] / SEALP[f]["RMphi"] - 1) for f in FOOTS)
check(d3 < 0.02, f"C3 route B (Gauss-flux dM/dr) equals the sealed RM-phi local density "
                 f"({SEALP['canonical']['RMphi']:.5f} / {SEALP['alt']['RMphi']:.5f}); max rel dev {d3:.2%} (< 2%)")

# ------------------------------------------------------------------ the mutant is the whole point: C4 / C5
P("\n--- C4 / C5: does the direct angular average equal the record's spherical-equivalent construction?")
if MUT == "1":
    P("  *** MUTATE 1: the midplane (in-plane) value is used IN PLACE OF the angular average ***")
    for foot in FOOTS:
        for key in ROWS[foot]:
            ROWS[foot][key]["rho_sph"] = ROWS[foot][key]["rho_mid"]
    for foot in FOOTS:
        v = [ROWS[foot][f"B1_{l}"]["rho_sph"] for l in S_LAB]
        BAND[f"{foot}|rho_sph"] = dict(central=ROWS[foot]["B1_s1"]["rho_sph"], lo=min(v), hi=max(v),
                                       cv=np.std(v) / abs(np.mean(v)), at_s=v)
d4, d5 = 0.0, 0.0
for foot in FOOTS:
    for l in S_LAB:
        r = ROWS[foot][f"B1_{l}"]
        d4 = max(d4, abs(r["rho_sph"] / r["rho_routeB"] - 1))
        d5 = max(d5, r["rho_sph"] / r["rho_mid"])
check(d4 < 0.05, f"C4 route A (direct angular average on the sphere) = route B (Gauss-flux derivative): "
                 f"max rel dev {d4:.2%} (< 5%)")
check(d5 < 0.5, f"C5 the spherical equivalent is smaller than the midplane value on every cell: max ratio {d5:.3f} (< 0.5)")

P("\n--- C6 the vertical-force equivalent")
d6 = min(ROWS[f][f"B1_{l}"]["rho_Kz_equivalent"] / ROWS[f][f"B1_{l}"]["rho_sph"]
         for f in FOOTS for l in S_LAB)
check(d6 > 1.0, f"C6 the K_z-matched spherical density exceeds the enclosed-mass-matched one on every cell: "
                f"min ratio {d6:.2f} (> 1)")

# ------------------------------------------------------------------ sigma distances
P("\n--- sigma distances (MWB1's rule: 0 inside a band, else the distance to the nearest edge / sigma)")
D = {}
for name, (m, sig) in MEAS.items():
    D[name] = {}
    for foot in FOOTS:
        D[name][foot] = {}
        for cmp_key in ("rho_sph", "rho_routeB", "rho_Kz", "rho_vc", "sealed_RMv", "sealed_RMphi", "sealed_PD"):
            b = BAND[f"{foot}|{cmp_key}"]
            dd, side = dist(m, sig, b["lo"], b["hi"])
            D[name][foot][cmp_key] = dict(d=dd, side=side, lo=b["lo"], hi=b["hi"])
for name in ("primary", "slow", "fast"):
    m, sig = MEAS[name]
    P(f"  {name:<8} {m:.4f} +- {sig:.5f}")
    for foot in FOOTS:
        s = "   ".join(f"{k}: {D[name][foot][k]['d']:.2f}sigma {D[name][foot][k]['side']}"
                       for k in ("rho_sph", "rho_routeB", "rho_Kz", "rho_vc", "sealed_RMv", "sealed_RMphi", "sealed_PD"))
        P(f"    [{foot:<9}] {s}")

# ------------------------------------------------------------------ the word
P("\n--- the word (frozen rule, FROZEN_CRITERIA.md section 5)")
d_can = D["primary"]["canonical"]["rho_sph"]["d"]
d_alt = D["primary"]["alt"]["rho_sph"]["d"]


def word_rule(dc, da, flipped=False):
    if flipped:
        return "DR4LIT8-MODEL-MISMATCH" if (dc >= 3 and da >= 3) else "DR4LIT8-EXCLUSION-SURVIVES"
    return "DR4LIT8-EXCLUSION-SURVIVES" if (dc >= 3 and da >= 3) else "DR4LIT8-MODEL-MISMATCH"


WORD = word_rule(d_can, d_alt, flipped=(MUT == "2"))
if MUT == "2":
    P("  *** MUTATE 2: the word rule is flipped (a >=3 sigma gap is read as MODEL-MISMATCH) ***")
P(f"  d(primary, B_sph) canonical {d_can:.2f} sigma ({D['primary']['canonical']['rho_sph']['side']}); "
  f"alt {d_alt:.2f} sigma ({D['primary']['alt']['rho_sph']['side']})  ->  {WORD}")

# ------------------------------------------------------------------ C7 the unedited scorer, regression on DR4LIT7's file
P("\n--- C7 regression: the unedited scorer on DR4LIT7's own primary measurement file")
P(f"  scorer sha256 {sha(SCORER)} (expected {SCORER_SHA[:12]}...)")
r7 = subprocess.run([sys.executable, "-B", "mwb1_score.py", "--score", LIT7_PRIMARY],
                    cwd=SCORER_DIR, capture_output=True, text=True, timeout=900)
open(os.path.join(HERE, f"dr4lit8_score_regression{TAG}.out"), "w").write(r7.stdout + r7.stderr)
lab7 = None
for line in r7.stdout.splitlines():
    if line.startswith("Khoperskov") and '"canonical"' in line:
        lab7 = json.loads(line[line.index("{"):])
P(f"  labels read back: {json.dumps(lab7)}")
ok7 = (lab7 is not None and lab7["canonical"].get("P3_rho_dark_Msun_pc3") == "EXCLUDED (vertical)"
       and lab7["alt"].get("P3_rho_dark_Msun_pc3") == "NO VERDICT FOR FORM B")
check(ok7, "C7 the sealed scorer still reads P3 EXCLUDED (vertical) canonical / NO VERDICT FOR FORM B alt "
           "on DR4LIT7's primary file (no drift; that lane's label stands)")

# ------------------------------------------------------------------ C8 planted probes
P("\n--- C8 planted probes through the unedited scorer (labelled; not data)")
PROBES = {}
for pname, key, sig_key in (("sph_equiv", "rho_sph", "rho_sph"), ("kz_equiv", "rho_Kz", "rho_Kz")):
    b = BAND[f"canonical|{sig_key}"]
    val = b["central"]; sg = max(0.5 * (b["hi"] - b["lo"]), 1e-5)
    pj = dict(id=f"DR4LIT8 PLANTED PROBE {pname} -- NOT A MEASUREMENT (form B's own spherical-equivalent value)",
              R0_kpc=R0, gaia_release="DR4", published="2026-12-21",
              ref="DR4LIT8 (planted; information only)",
              notes=("Planted probe, not data. The value is the DR4LIT8 spherical-equivalent density of form B's own "
                     f"flattened phantom ({pname}) at R0, canonical footing, B1_s1; sigma = the census band half-width. "
                     "It asks only whether form B's sealed P3 bracket admits the spherical equivalent of form B's "
                     "flattened model."),
              scalars={"P3_rho_dark_Msun_pc3": dict(value=val, sigma_stat=sg, sigma_sys=0.0)})
    pj_path = os.path.join(HERE, f"dr4lit8_planted_{pname}{TAG}.json")
    json.dump(pj, open(pj_path, "w"), indent=1)
    rp = subprocess.run([sys.executable, "-B", "mwb1_score.py", "--score", pj_path],
                        cwd=SCORER_DIR, capture_output=True, text=True, timeout=900)
    open(os.path.join(HERE, f"dr4lit8_planted_{pname}{TAG}.out"), "w").write(rp.stdout + rp.stderr)
    lab = None
    for line in rp.stdout.splitlines():
        if line.startswith("DR4LIT8 PLANTED") and '"canonical"' in line:
            lab = json.loads(line[line.index("{"):])
    PROBES[pname] = dict(value=val, sigma=sg, labels=lab)
    P(f"  planted {pname:<9} value {val:.6f} +- {sg:.6f} -> {json.dumps(lab)}")

ok8 = (PROBES["sph_equiv"]["labels"] is not None
       and PROBES["sph_equiv"]["labels"]["canonical"].get("P3_rho_dark_Msun_pc3") == "NO VERDICT FOR FORM B"
       and PROBES["sph_equiv"]["labels"]["alt"].get("P3_rho_dark_Msun_pc3") == "NO VERDICT FOR FORM B")
check(ok8, "C8 the planted spherical-equivalent value reads NO VERDICT FOR FORM B on both footings "
           "(form B's own sealed bracket does admit the spherical equivalent of its flattened model)")

# ------------------------------------------------------------------ summary table
P("\n--- table 1: form B's own local dark density at the Sun (PD, the flattened QUMOND phantom)")
P(f"  {'footing':<10}{'rho_ph(R0,0)':>14}{'slab<1.1':>11}{'slab1.1-2.0':>13}{'rho_sph(R0)':>13}"
  f"{'rho_sph(8.17)':>15}{'rho_Kz-eq':>11}{'<rho_b>sph':>11}")
for foot in FOOTS:
    r = ROWS[foot]["B1_s1"]
    P(f"  {foot:<10}{r['rho_mid']:>14.5f}{r['slab_0_1p1']:>11.5f}{r['slab_1p1_2p0']:>13.5f}"
      f"{r['rho_sph']:>13.6f}{r['rho_sph_R0_8p17']:>15.6f}{r['rho_Kz_equivalent']:>11.5f}{r['rho_b_sphere']:>11.5f}")
P("\n--- table 2: the same in GeV/cm^3 (x 37.966)")
for foot in FOOTS:
    r = ROWS[foot]["B1_s1"]
    P(f"  {foot:<10} midplane {r['rho_mid'] * MSUNPC3_GEVCM3:.3f}  slab<1.1 {r['slab_0_1p1'] * MSUNPC3_GEVCM3:.3f}"
      f"  slab1.1-2.0 {r['slab_1p1_2p0'] * MSUNPC3_GEVCM3:.3f}  rho_sph {r['rho_sph'] * MSUNPC3_GEVCM3:.3f}"
      f"  rho_Kz {r['rho_Kz_equivalent'] * MSUNPC3_GEVCM3:.3f}")
P("\n--- table 1b: flattening diagnostics (PD, B1_s1)")
for foot in FOOTS:
    r = ROWS[foot]["B1_s1"]
    P(f"  {foot:<10} rho_b(R0,0) {r['rho_b_mid']:.5f}  midplane/rho_b {r['rho_mid'] / r['rho_b_mid']:.3f}"
      f"  pole/plane {r['rho_pole_over_plane']:.4f}  M_ph(<r11) {r['M_phantom_lt_r11']:.3e}"
      f"  M_req(K_z) {r['M_required_for_Kz']:.3e}  ratio {r['M_required_for_Kz'] / r['M_phantom_lt_r11']:.2f}")
P("\n--- table 1c: would the K_z-renormalised spherical model survive the in-plane force? (v_c at R0)")
P(f"  sealed P2_Vc_R0: RM-v {SEAL['predictions']['canonical']['RMv']['B1_s1']['P2']['Vc_R0']:.1f} / "
  f"RM-phi {SEAL['predictions']['canonical']['RMphi']['B1_s1']['P2']['Vc_R0']:.1f} / "
  f"NFW {SEAL['predictions']['footing_independent']['NFW']['B1_s1']['P2']['Vc_R0']:.1f} km/s "
  f"(read from the sealed JSON); Khoperskov 236.8 +- 2.1")
for foot in FOOTS:
    r = ROWS[foot]["B1_s1"]
    P(f"  {foot:<10} baryons only {r['vc_R0_baryon']:.1f}  + spherical phantom (RM-phi, the sealed value) "
      f"{r['vc_R0_RMphi']:.1f}  + K_z-renormalised phantom {r['vc_R0_Kz_renormalised']:.1f}  "
      f"| v_c-anchored: f {r['f_vc']:.2f}, rho {r['rho_vc_equivalent']:.6f} "
      f"({r['rho_vc_equivalent'] * MSUNPC3_GEVCM3:.3f} GeV/cm^3)")
P("\n--- table 3: bands (min/max over the five census baryon variants), Msun/pc^3")
for foot in FOOTS:
    for q in ("rho_sph", "rho_routeB", "rho_Kz"):
        b = BAND[f"{foot}|{q}"]
        P(f"  {foot:<10} {q:<11} central {b['central']:.6f}  band [{b['lo']:.6f}, {b['hi']:.6f}]  cv {100 * b['cv']:.2f}%")
    for m in ("RMv", "RMphi", "PD"):
        b = BAND[f"{foot}|sealed_{m}"]
        P(f"  {foot:<10} sealed {m:<5} central {b['central']:.6f}  band [{b['lo']:.6f}, {b['hi']:.6f}]")

P(f"\nchecks: {sum(a for a, _ in CHECKS)}/{len(CHECKS)} pass; runtime {time.time() - T0:.0f} s")

RES = dict(lane="DR4LIT8", word=WORD, mutate=MUT,
           criteria_commit="02ec1320af",
           inputs=dict(sealed_sha256=sha(SEALED), decision_sha256=sha(DECISION), scorer_sha256=sha(SCORER),
                       measurements=MEAS, R0_record_kpc=R0, R0_khoperskov_kpc=8.17,
                       Msun_pc3_to_GeV_cm3=MSUNPC3_GEVCM3),
           coverage={foot: ROWS[foot] for foot in FOOTS},
           sealed={foot: dict(predictions=SEALP[foot], bands={m: dict(lo=SEALB[foot][m]["lo"], hi=SEALB[foot][m]["hi"])
                                                             for m in SEALB[foot]}) for foot in FOOTS},
           bands=BAND, distances=D, d_canonical=d_can, d_alt=d_alt,
           probes=PROBES, checks=[dict(ok=a, msg=b) for a, b in CHECKS])
json.dump(RES, open(os.path.join(HERE, f"dr4lit8_results{TAG}.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, f"dr4lit8{TAG}.out"), "w").write("\n".join(OUT) + "\n")

if MUT == "1":
    sys.exit(1 if not all(a for a, _ in CHECKS) else 0)      # nonzero == the designed failure happened
if MUT == "2":
    sys.exit(1 if WORD == "DR4LIT8-MODEL-MISMATCH" else 0)   # nonzero == the flipped rule was produced
sys.exit(0 if all(a for a, _ in CHECKS) else 2)
