#!/usr/bin/env python3
"""DR4LIT6 audit (addendum A1): what does a Khoperskov-family fit return if form B is true?

Truth: form B's flattened field PD (CFG553 / CFG516 build_PD on the McMillan17 census baryons), read-only execution of
CFG514's committed head and CFG516's lines 100-234, as DeepSeek's DR4LIT8 runs them. Fitting family (axisymmetric
proxy of Khoperskov et al. 2026, arXiv:2612.26826, Sect. 3.1): fixed census gas + census bulge; free thin and thick
exponential discs; spherical Einasto halo, n = 5.87. Fit to g_R, g_z within 9.2 kpc of the Sun and |z| <= 3 kpc.

  python3 -B dr4lit6_audit.py                 normal run (control K0, test A, info B and C)
  python3 -B dr4lit6_audit.py --mutate M1     truth without phantom (fitted halo must vanish)
  python3 -B dr4lit6_audit.py --mutate M2     truth with the round RM-phi cold part (halo must equal DR4LIT8's value)
Information only; adopts nothing; frozen v3s kappa = 1/2 FITTED; footings never pooled.
"""
import os, io, sys, json, math, contextlib, warnings
import numpy as np
from scipy.optimize import nnls

np.seterr(all="ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
MUT = sys.argv[sys.argv.index("--mutate") + 1] if "--mutate" in sys.argv else None
TAG = f"_MUTATE_{MUT}" if MUT else ""
LINES = []


def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LINES.append(s)


# ------------------------------------------------------------------ record machinery (read-only, unedited)
SRC514 = os.path.join(REPO, "campaign_fresh_gravity", "CFG514_directional_milky_way", "cfg514_directional.py")
SRC516 = os.path.join(REPO, "campaign_fresh_gravity", "CFG516_round_cold_energy", "cfg516_mw.py")
head = open(SRC514).read().split("# ------------------------------------------------------------------ build the framework / rival")[0]
N5 = {"__file__": os.path.abspath(SRC514)}
os.environ.pop("CFG532_MUTATE", None)
with contextlib.redirect_stdout(io.StringIO()), warnings.catch_warnings():
    warnings.simplefilter("ignore"); exec(compile(head, "cfg514_head", "exec"), N5)
N5["GR"] = N5["Grid"](); N5["Q_MUT"] = 0.3
_l = open(SRC516).read().split("\n")
with contextlib.redirect_stdout(io.StringIO()), warnings.catch_warnings():
    warnings.simplefilter("ignore"); exec(compile("\n".join(_l[99:235]), "cfg516_defs", "exec"), N5)
GR, Base, build_PD, FieldModel, Mcold_phi = N5["GR"], N5["Base"], N5["build_PD"], N5["FieldModel"], N5["Mcold_phi"]
KZ_UNIT, R0, G = N5["KZ_UNIT"], N5["R0"], N5["G"]
rho_mcm, rho_stars = N5["rho_baryon"], N5["rho_stars_only"]
c = N5
PC2, PC3 = 1e6, 1e9

# DR4LIT8's census variants and spherical equivalents (read from its committed RESULT.md, section 1)
DS = 0.105
S_LIST = [1 - DS, 1 - DS / 2, 1.0, 1 + DS / 2, 1 + DS]
SPH_EQ = {"canonical": 0.006700, "alt": 0.007570}
KH = dict(rho=(0.0117, 0.0008), sig_disc=(30.5, 6.1), sig11=(66.0, 4.5), vc=(236.8, 2.1))   # Khoperskov headline values
R_REF, D_HELIO, Z_MAX = 8.2, 9.2, 3.0
FOOTS = ("canonical", "alt")


def bulge(R, z):
    z = np.abs(z); rp = np.maximum(np.sqrt(R * R + (z / c["Q_B"]) ** 2), 1e-7)
    return c["RHO0_B"] / (1 + rp / c["R0_B"]) ** c["ALPHA_B"] * np.exp(-(rp / c["RCUT_B"]) ** 2)


def gas(R, z):
    return rho_mcm(R, z) - rho_stars(R, z)


def expdisc(Rd, h):
    return lambda R, z: (1.0 / (2 * h)) * np.exp(-np.abs(z) / h - R / Rd) * PC2     # Sigma0 = 1 Msun/pc^2


N_EIN = 5.87


def einasto(r2):
    return lambda R, z: np.exp(-2 * N_EIN * ((np.sqrt(R * R + z * z) / r2) ** (1 / N_EIN) - 1)) * PC3   # rho_-2 = 1 Msun/pc^3


# ------------------------------------------------------------------ fit points and weights
Rc, zc = GR.Rc, GR.zc
RRp, ZZp = np.meshgrid(Rc, zc, indexing="ij")
cosphi = (RRp ** 2 + R0 ** 2 + ZZp ** 2 - D_HELIO ** 2) / (2 * np.maximum(RRp, 1e-9) * R0)
frac = np.where(cosphi <= -1, 1.0, np.where(cosphi >= 1, 0.0, np.arccos(np.clip(cosphi, -1, 1)) / math.pi))
sel = (frac > 0) & (ZZp <= Z_MAX)
PR, PZ = RRp[sel], ZZp[sel]
W_STAR = (rho_stars(PR, PZ) * frac[sel] * GR.VOL[sel])
W_UNI = (frac[sel] * GR.VOL[sel])


def comp_field(fun, name):
    b = Base(name, fun)
    return b.m.gRz(PR, PZ), b


def design(cols, truth, w):
    """stack g_R and g_z, each normalised by the truth's weighted RMS (departure D1), weights sqrt(w)."""
    tR, tZ = truth
    sR = math.sqrt(np.sum(w * tR ** 2) / np.sum(w)); sZ = math.sqrt(np.sum(w * tZ ** 2) / np.sum(w))
    sw = np.sqrt(w / np.sum(w))
    A = np.array([np.concatenate([sw * cR / sR, sw * cZ / sZ]) for cR, cZ in cols]).T
    y = np.concatenate([sw * tR / sR, sw * tZ / sZ])
    return A, y


THIN_RD = np.round(np.arange(1.6, 3.6001, 0.25), 3); THIN_H = np.round(np.arange(0.15, 0.4501, 0.05), 3)
THICK_RD = np.round(np.arange(1.6, 4.4001, 0.35), 3); THICK_H = np.round(np.arange(0.6, 1.6001, 0.2), 3)
HALO_R2 = np.round(np.geomspace(6, 30, 9), 3)
P(f"DR4LIT6 audit  mutate={MUT}  fit points {sel.sum()} (heliocentric <= {D_HELIO} kpc, |z| <= {Z_MAX} kpc); "
  f"nodes thin {len(THIN_RD)}x{len(THIN_H)}, thick {len(THICK_RD)}x{len(THICK_H)}, halo {len(HALO_R2)}")
F_THIN = {(a, h): comp_field(expdisc(a, h), f"thin{a}_{h}") for a in THIN_RD for h in THIN_H}
F_THICK = {(a, h): comp_field(expdisc(a, h), f"thick{a}_{h}") for a in THICK_RD for h in THICK_H}
F_HALO = {r2: comp_field(einasto(r2), f"ein{r2}") for r2 in HALO_R2}


def fit(truth, fixed, w):
    """fixed = field of the fixed components at the points; returns best node and amplitudes.
    Columns are scaled once per truth (same normalisation as design()); the NNLS is solved per node."""
    t = (truth[0] - fixed[0], truth[1] - fixed[1])
    tR, tZ = t
    sR = math.sqrt(np.sum(w * tR ** 2) / np.sum(w)); sZ = math.sqrt(np.sum(w * tZ ** 2) / np.sum(w))
    sw = np.sqrt(w / np.sum(w))
    col = lambda g: np.concatenate([sw * g[0] / sR, sw * g[1] / sZ])
    y = np.concatenate([sw * tR / sR, sw * tZ / sZ])
    CT = {k: col(v[0]) for k, v in F_THIN.items()}; CK = {k: col(v[0]) for k, v in F_THICK.items()}
    CH = {k: col(v[0]) for k, v in F_HALO.items()}
    best = None
    for kt, ct in CT.items():
        for kk, ck in CK.items():
            for kh, ch in CH.items():
                x, res = nnls(np.column_stack([ct, ck, ch]), y)
                if best is None or res < best[0]:
                    best = (res, kt, kk, kh, x)
    return best


def readoff(best, fixed_base):
    res, kt, kk, kh, x = best
    s_thin, s_thick, rho_m2 = x
    rho_halo = rho_m2 * einasto(kh)(np.array([R_REF]), np.array([0.0]))[0] / PC3
    sig_disc = s_thin * math.exp(-R0 / kt[0]) + s_thick * math.exp(-R0 / kk[0])
    pts = (np.array([R0]), np.array([1.1]))
    kz = fixed_base.m.gRz(*pts)[1][0] + s_thin * F_THIN[kt][1].m.gRz(*pts)[1][0] \
        + s_thick * F_THICK[kk][1].m.gRz(*pts)[1][0] + rho_m2 * F_HALO[kh][1].m.gRz(*pts)[1][0]
    pr = (np.array([R_REF]), np.array([GR.zc[0]]))
    gr = fixed_base.m.gRz(*pr)[0][0] + s_thin * F_THIN[kt][1].m.gRz(*pr)[0][0] \
        + s_thick * F_THICK[kk][1].m.gRz(*pr)[0][0] + rho_m2 * F_HALO[kh][1].m.gRz(*pr)[0][0]
    return dict(rho_halo=float(rho_halo), sig_disc=float(sig_disc), sig11=float(kz / KZ_UNIT), vc=float(math.sqrt(R_REF * gr)),
                node=dict(thin=kt, thick=kk, r_m2=kh), amps=[float(v) for v in x], resid=float(res))


def dists(r):
    key = {"rho": "rho_halo", "sig_disc": "sig_disc", "sig11": "sig11", "vc": "vc"}
    return {k: abs(r[key[k]] - KH[k][0]) / KH[k][1] for k in KH}


OUT = {"mutate": MUT}
checks = []

# ------------------------------------------------------------------ control K0 (normal run only)
if MUT is None:
    kt, kk, kh = (2.6, 0.3), (3.0, 1.0), HALO_R2[4]
    amp = (500.0 * math.exp(R0 / 2.6) / math.exp(R0 / 2.6), 120.0, 0.01 / (einasto(kh)(np.array([R_REF]), np.array([0.0]))[0] / PC3))
    fixed_s1 = Base("fixed_s1", lambda R, z: bulge(R, z) + gas(R, z))
    fxp = fixed_s1.m.gRz(PR, PZ)
    tr = [fxp[i] + amp[0] * F_THIN[kt][0][i] + amp[1] * F_THICK[kk][0][i] + amp[2] * F_HALO[kh][0][i] for i in (0, 1)]
    b = fit(tr, fxp, W_STAR); r = readoff(b, fixed_s1)
    true_rho = 0.01; true_sig = amp[0] * math.exp(-R0 / 2.6) + amp[1] * math.exp(-R0 / 3.0)
    e1, e2 = abs(r["rho_halo"] / true_rho - 1), abs(r["sig_disc"] / true_sig - 1)
    ok = e1 < 0.02 and e2 < 0.02
    checks.append(ok)
    P(f"K0 {'PASS' if ok else 'FAIL'}  family member recovered: rho_halo {r['rho_halo']:.6f} (true 0.010000, {e1:.2%}), "
      f"Sigma_disc {r['sig_disc']:.3f} (true {true_sig:.3f}, {e2:.2%}), node {r['node']}")
    OUT["K0"] = dict(pass_=ok, rho_err=e1, sig_err=e2)

# ------------------------------------------------------------------ test A
res = {}
for foot in FOOTS:
    res[foot] = {}
    for s in S_LIST:
        base = Base(f"census_s{s}", lambda R, z, s=s: s * rho_stars(R, z) + gas(R, z))
        fixed = Base(f"fixed_s{s}", lambda R, z, s=s: s * bulge(R, z) + gas(R, z))
        if MUT == "M1":
            truth_f = base.m
        elif MUT == "M2":
            Mc, _ = Mcold_phi(base, 1.0, foot)
            truth_f = FieldModel(base, 1.0, Mcold=Mc)
        else:
            truth_f, _ = build_PD(base, 1.0, foot)
        truth = truth_f.gRz(PR, PZ)
        fxp = fixed.m.gRz(PR, PZ)
        row = {}
        for wname, w in (("stellar", W_STAR), ("uniform", W_UNI)):
            r = readoff(fit(truth, fxp, w), fixed)
            r["d"] = dists(r); row[wname] = r
        res[foot][f"{s:.4f}"] = row
        r = row["stellar"]
        P(f"  {foot:<9} s={s:.4f} stellar: rho_halo {r['rho_halo']:.5f} (d {r['d']['rho']:.2f})  Sigma_disc {r['sig_disc']:.2f} "
          f"(d {r['d']['sig_disc']:.2f})  Sigma(1.1) {r['sig11']:.2f} (d {r['d']['sig11']:.2f})  v_c {r['vc']:.1f} (d {r['d']['vc']:.2f})  "
          f"| uniform rho_halo {row['uniform']['rho_halo']:.5f}  node {r['node']}")
OUT["A"] = res


def word(r_c, r_a):
    dc, da = r_c["d"], r_a["d"]
    if dc["rho"] >= 3 and da["rho"] >= 3:
        return "AUDIT-EXCLUSION-HOLDS"
    if any(d["rho"] <= 2 and d["sig_disc"] <= 2 for d in (dc, da)):
        return "AUDIT-EXCLUSION-DISSOLVES"
    return "AUDIT-EXCLUSION-MOVES"


prim = {f: res[f]["1.0000"]["stellar"] for f in FOOTS}
if MUT is None:
    W = word(prim["canonical"], prim["alt"]) if all(checks) else "NOT EVALUABLE"
    vari = {(f, s, wn): word(res["canonical"][s][wn], res["alt"][s][wn]) for f in ("both",) for s in res["canonical"] for wn in ("stellar", "uniform")}
    P(f"  word on every census variant x weighting: " + json.dumps({f"{k[1]}/{k[2]}": v for k, v in vari.items()}))
    # info B
    for foot in FOOTS:
        rows = []
        for ss in (0.0, 0.001, 0.002, 0.003):
            sg = math.hypot(KH["rho"][1], ss)
            rows.append(f"sys {ss}: vs DR4LIT8 sph-eq {abs(KH['rho'][0] - SPH_EQ[foot]) / sg:.2f}, vs audit fit {abs(KH['rho'][0] - prim[foot]['rho_halo']) / sg:.2f}")
        P(f"  B {foot}: " + "; ".join(rows))
    # info C
    sealed = json.load(open(os.path.join(REPO, "campaign_fresh_gravity", "CFG553_sealed_gaia_dr4_predictions", "cfg553_predictions.json")))
    for foot in FOOTS:
        b = sealed["bands"][foot]["RMv"]["P2_V20"]; lo, hi = min(b["at_s"]), max(b["at_s"])
        for name, v, sg in (("Dillamore 214.9 (qualifies)", 214.9, 3.5), ("Khoperskov 225 (extrapolated, Q5 fails)", 225.0, 1.0)):
            dband = 0.0 if lo <= v <= hi else min(abs(v - lo), abs(v - hi)) / sg
            P(f"  C {foot}: {name}: d from RM-v V20 band [{lo:.2f}, {hi:.2f}] = {dband:.2f}; from record's self-built 202.5 = {abs(v - 202.5) / sg:.2f}")
    P(f"DR4LIT6 audit checks {sum(checks)}/{len(checks)}   WORD: {W}")
    OUT["word"] = W
    code = 0
elif MUT == "M1":
    m = max(prim[f]["rho_halo"] for f in FOOTS)
    bites = m < 0.001
    P(f"M1 (no phantom) max fitted rho_halo {m:.6f}; bites (< 0.001): {bites}")
    OUT["bites"] = bites; code = 1 if bites else 0
else:
    errs = {f: abs(prim[f]["rho_halo"] / SPH_EQ[f] - 1) for f in FOOTS}
    bites = all(e < 0.15 for e in errs.values())
    P(f"M2 (round RM-phi cold part) fitted rho_halo vs DR4LIT8 spherical equivalent: " +
      ", ".join(f"{f} {prim[f]['rho_halo']:.5f} vs {SPH_EQ[f]:.5f} ({errs[f]:.1%})" for f in FOOTS) + f"; bites (< 15 %): {bites}")
    OUT["bites"] = bites; code = 1 if bites else 0

open(os.path.join(HERE, f"dr4lit6_audit{TAG}.out"), "w").write("\n".join(LINES) + "\n")
json.dump(OUT, open(os.path.join(HERE, f"dr4lit6_audit{TAG}.json"), "w"), indent=1, default=str)
sys.exit(code)
