#!/usr/bin/env python3
"""RKZ2: form B's vertical bracket on the halo-free census rows (criteria RKZ2_CRITERIA.md, departure D1).

  python3 -I rkz2.py <repo root> stage1 [--mutate]   controls, bands, gaps (reads only the measurements' errors)
  python3 -I rkz2.py <repo root> stage2              the words (run once)
  python3 -I rkz2.py <repo root> pulsars             POST-RESULT information on PSR1's values, no word

kappa = 1/2 FITTED; canonical / alt never pooled. Adopts nothing.
"""
import csv, importlib.util, json, math, os, sys
import numpy as np

ROOT = os.path.abspath(sys.argv[1]); MODE = sys.argv[2]; MUTATE = "--mutate" in sys.argv
PSR = os.path.join(ROOT, "closure_2026_12_07", "PSR1_pulsar_line_of_sight_accelerations")
KZD = os.path.join(ROOT, "closure_2026_12_02", "KZD1_vertical_force_self_built")
HERE = os.path.dirname(os.path.abspath(__file__))
LOG = []


def say(s=""):
    print(s); LOG.append(s)


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m; spec.loader.exec_module(m); return m


EV = load("psr1_eval", os.path.join(PSR, "psr1_eval.py"))
FB = load("psr1_field", os.path.join(PSR, "psr1_field.py"))
G, ACC, A0_SI, R0, KZ_UNIT = FB.G, FB.ACC, FB.A0_SI, FB.R0, FB.KZ_UNIT
assert abs(2 * math.pi * G * 1e6 - 27.0234) < 1e-3 and R0 == 8.122
ROWS = [("low", "R_Lian_F_Lia"), ("middle lower", "R_Lian_F_Val"), ("middle upper", "R_APO_L_Lia"), ("high", "R_APO_L_Val")]
MASSES = ["H_M085", "H_M101", "H_M117", "H_M138"]
FOOT = ["canonical", "alt"]
Z1, Z2 = (0.11, 0.20) if MUTATE else (1.1, 2.0)
F = EV.load_fields(ROOT)


def law_g(gN, a0):                       # the record's law, g^2 / (a0 + g) = g_N
    return 0.5 * (gN + np.sqrt(gN * gN + 4 * gN * a0))


def exp_g(gN, a0):                       # CFG553's nu_mono kernel (control K3 only)
    return gN / (-np.expm1(-np.sqrt(np.maximum(gN / a0, 1e-30))))


# ---------------------------------------------------------------- enclosed baryon mass on spheres, by density integration
_RE = np.linspace(0.0, 18.0, 3601); _RC = 0.5 * (_RE[:-1] + _RE[1:]); _DR = np.diff(_RE)
_dz = 0.001 * 1.02 ** np.arange(400); _ZE = np.concatenate([[0.0], np.cumsum(_dz)]); _ZE = _ZE[_ZE <= 18.5]
_ZC = 0.5 * (_ZE[:-1] + _ZE[1:]); _DZ = np.diff(_ZE)
_RR, _ZZ = np.meshgrid(_RC, _ZC, indexing="ij")
_DV = 4 * math.pi * _RR * _DR[:, None] * _DZ[None, :]          # both sides of the plane
_SR = np.sqrt(_RR ** 2 + _ZZ ** 2).ravel(); _ORD = np.argsort(_SR); _SRS = _SR[_ORD]
_g0 = F["N__mcm"]["iR"].grid[0]
RS = np.linspace(float(_g0[0]), float(_g0[-1]), 341)          # the tables' own radial range (about 0.5 to 17.5 kpc)
_MB = {}


def census_mass(tag):
    if tag not in _MB:
        rho, _ = FB.census_density(tag)
        dm = (rho(_RR, _ZZ) * _DV)
        cum = np.cumsum(dm.ravel()[_ORD])
        _MB[tag] = dict(dm=dm, Menc=np.interp(RS, _SRS, cum))
    return _MB[tag]


def annulus_mass(tag, R1, R2, h):
    dm = census_mass(tag)["dm"]
    sel = (_RR >= R1) & (_RR < R2) & (_ZZ < h)
    return float(dm[sel].sum())


def annulus_flux_mass(tag, R1, R2, h, n=4001):
    """outward Gauss flux of the N table through the annular cylinder, / 4 pi G -> Msun."""
    T = F[f"N__{tag}"]
    z = np.linspace(-h, h, n); R = np.linspace(R1, R2, n)
    gR1 = T["iR"](np.column_stack([np.full(n, R1), z])); gR2 = T["iR"](np.column_stack([np.full(n, R2), z]))
    side = 2 * math.pi * (R2 * np.trapz(gR2, z) - R1 * np.trapz(gR1, z))        # outward: +R at R2, -R at R1
    gzt = T["iz"](np.column_stack([R, np.full(n, h)])); gzb = T["iz"](np.column_stack([R, np.full(n, -h)]))
    caps = 2 * math.pi * (np.trapz(gzt * R, R) - np.trapz(gzb * R, R))
    return float(-(side + caps) / ACC / (4 * math.pi * G))


# ---------------------------------------------------------------- the readings
def rmv_mc(tag, foot, kernel=law_g):
    T = F[f"N__{tag}"]
    gNp = np.abs(T["iR"](np.column_stack([RS, np.zeros_like(RS)])))            # m/s^2
    return RS ** 2 * (kernel(gNp, A0_SI[foot]) / ACC) / G - census_mass(tag)["Menc"]


_MC = {}


def g_at(model, tag, foot, R, z):
    """signed (g_R, g_z) in m/s^2 of a reading at one point. model: EF, RMv, RMv_exp, N, Hfit, H_Mxxx."""
    if model == "EF":
        T = F[f"L_{foot}__{tag}"]
    elif model.startswith("RMv"):
        T = F[f"N__{tag}"]
    else:
        T = F[f"{model}__{tag}"]
    p = np.array([[R, z]]); gR, gz = float(T["iR"](p)[0]), float(T["iz"](p)[0])
    if model.startswith("RMv"):
        k = (tag, foot, model)
        if k not in _MC:
            _MC[k] = rmv_mc(tag, foot, exp_g if model == "RMv_exp" else law_g)
        r = math.hypot(R, z)
        if not (RS[0] <= r <= RS[-1]):
            raise ValueError("RM-v outside its radial table")
        gs = G * float(np.interp(r, RS, _MC[k])) / r ** 2 * ACC
        gR -= gs * R / r; gz -= gs * z / r
    return gR, gz


def K(model, tag, foot, z, R=R0):
    return -g_at(model, tag, foot, R, z)[1] / KZ_UNIT


def dist(m, s, bands):
    """distance of m from the nearest of the intervals in units of s (0 inside)."""
    return min(0.0 if lo <= m <= hi else min(abs(m - lo), abs(m - hi)) / s for lo, hi in bands)


def lfl(dF, dH):
    if dF >= 3 and dH >= 3: return "BOTH EXCLUDED"
    if dF <= 2 and dH >= 3: return "FORM B PREFERRED"
    if dH <= 2 and dF >= 3: return "PREDICTED HALO PREFERRED"
    return "LEVEL"


def gap(a, b):
    return max(0.0, a[0] - b[1], b[0] - a[1])


def bands(foot, z):
    ef = [K("EF", t, foot, z) for _, t in ROWS]; rm = [K("RMv", t, foot, z) for _, t in ROWS]
    hh = [K(m, t, foot, z) for _, t in ROWS for m in MASSES]
    return dict(EF=(min(ef), max(ef)), RMv=(min(rm), max(rm)), H=(min(hh), max(hh)), ef=ef, rm=rm)


def ratio_bands(foot):
    q = lambda mod, t: K(mod, t, foot, Z2) / K(mod, t, foot, Z1)
    ef = [q("EF", t) for _, t in ROWS]; rm = [q("RMv", t) for _, t in ROWS]; hh = [q(m, t) for _, t in ROWS for m in MASSES]
    return dict(EF=(min(ef), max(ef)), RMv=(min(rm), max(rm)), H=(min(hh), max(hh)))


# ---------------------------------------------------------------- stage 1
def stage1():
    ok = True
    def check(c, msg):
        nonlocal ok
        ok = ok and bool(c); say(f"  [{'PASS' if c else 'FAIL'}] {msg}")
    say(f"RKZ2 stage 1{'  *** MUTATE: heights 0.11 / 0.20 kpc ***' if MUTATE else ''}  (no measured value is read; kappa = 1/2 FITTED)")
    pred = json.load(open(os.path.join(KZD, "kzd1_predictions.json")))["predictions"]
    say("\nControls")
    dev = []
    for foot in FOOT:
        pd = pred[foot]["PD"]["B1_s1"]
        for z, key in ((Z1, "Kz11_R0"), (Z2, "Kz20_R0")):
            mine = K("EF", "mcm", foot, z); dev.append(mine / pd[key] - 1)
            say(f"    K1 {foot:<9} z {z:4.2f}: exact field on mcm {mine:7.2f} | KZD1 sealed PD B1_s1 {pd[key]:7.2f} | {dev[-1]:+.2%}")
    check(max(abs(d) for d in dev) <= 0.10, f"K1 exact field on mcm against the sealed PD, within 10 %: max |dev| {max(abs(d) for d in dev):.2%}")
    lc = pred["footing_independent"]["LCDM_predicted"]["M2"]["B1_s1"]; dev = []
    for iR, R in enumerate([5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 11.0, 12.0, 13.0, 14.0, 15.0, 16.0]):
        if 6.0 <= R <= 14.0:
            for iz, z in ((1, Z1), (2, Z2)):
                dev.append(K("H_M117", "mcm", "canonical", z, R) / lc["Kz_grid"][iR][iz] - 1)
    check(max(abs(d) for d in dev) <= 0.05, f"K2 H_M117 on mcm against KZD1's LCDM_predicted M200 1.17e12 (R 6-14, 2 heights), within 5 %: max |dev| {max(abs(d) for d in dev):.2%}, median {np.median(np.abs(dev)):.2%}")
    k2_fail = max(abs(d) for d in dev) > 0.05
    dev = []
    for foot in FOOT:
        rv = pred[foot]["RMv"]["B1_s1"]
        for z, key in ((Z1, "Kz11_R0"), (Z2, "Kz20_R0")):
            mine = K("RMv_exp", "mcm", foot, z); law = K("RMv", "mcm", foot, z); dev.append(mine / rv[key] - 1)
            say(f"    K3 {foot:<9} z {z:4.2f}: RM-v (CFG553 kernel) on mcm {mine:7.2f} | KZD1 sealed RM-v {rv[key]:7.2f} | {dev[-1]:+.2%} | with the record's law {law:7.2f} ({law / mine - 1:+.2%})")
    check(max(abs(d) for d in dev) <= 0.03, f"K3 RM-v construction against the sealed RM-v, within 3 %: max |dev| {max(abs(d) for d in dev):.2%}")
    dev = []
    for tag in [t for _, t in ROWS] + ["mcm"]:
        for R1, R2 in ((1.0, 6.0), (6.0, 12.0)):
            a = annulus_mass(tag, R1, R2, 3.0); b = annulus_flux_mass(tag, R1, R2, 3.0); dev.append(b / a - 1)
            say(f"    K4 {tag:<13} R {R1:.0f}-{R2:.0f}, |z| <= 3: density {a:.4e} | Gauss flux of the N table {b:.4e} Msun | {dev[-1]:+.2%}")
    check(max(abs(d) for d in dev) <= 0.02, f"K4 census density against the N table's Gauss flux, within 2 %: max |dev| {max(abs(d) for d in dev):.2%}")
    if MUTATE:
        say(f"\nMUTATE {'BITES (K2 fails)' if k2_fail else 'DOES NOT BITE'}")
        return 0 if k2_fail else 1
    say(f"\nControls: {'ALL PASS' if ok else 'NOT READY'}")

    say("\nEnclosed masses at R0 (1e10 Msun): baryons M_b(<R0), RM-v cold mass M_c(<R0) canonical / alt; V_c(R0) km/s: Newton, RM-v, exact field, H_M117")
    for lab, t in ROWS + [("McMillan (info)", "mcm")]:
        i = int(np.argmin(np.abs(RS - R0)))
        vc = lambda mod, foot: math.sqrt(max(-g_at(mod, t, foot, R0, 0.0)[0] * R0 / ACC, 0.0))
        say(f"  {lab:<16} M_b {census_mass(t)['Menc'][i] / 1e10:5.2f} | M_c {rmv_mc(t, 'canonical')[i] / 1e10:5.2f} / {rmv_mc(t, 'alt')[i] / 1e10:5.2f} | "
            f"V_c N {vc('N', 'canonical'):5.1f}, RM-v {vc('RMv', 'canonical'):5.1f} / {vc('RMv', 'alt'):5.1f}, EF {vc('EF', 'canonical'):5.1f} / {vc('EF', 'alt'):5.1f}, H {vc('H_M117', 'canonical'):5.1f}")

    say("\nK_z(R0, z) / (2 pi G), Msun/pc^2, at z = 1.1 | 2.0 kpc | ratio")
    out = dict(rows={}, bands={}, sigma={}, controls_pass=ok)
    for lab, t in ROWS + [("McMillan (info)", "mcm")]:
        say(f"  {lab} ({t})")
        out["rows"][t] = {}
        for mod, foots in (("N", ["canonical"]), ("RMv", FOOT), ("EF", FOOT), ("Hfit", ["canonical"]), ("H_M085", ["canonical"]), ("H_M101", ["canonical"]),
                           ("H_M117", ["canonical"]), ("H_M138", ["canonical"])):
            for foot in foots:
                k1, k2 = K(mod, t, foot, Z1), K(mod, t, foot, Z2)
                key = f"{mod}|{foot}" if len(foots) == 2 else mod
                out["rows"][t][key] = [k1, k2, k2 / k1]
                say(f"    {key:<14} {k1:7.2f} | {k2:7.2f} | {k2 / k1:.3f}")
    kz = json.load(open(os.path.join(KZD, "kzd1_dr4.json")))
    s1, s2 = kz["scalars"]["Kz11_R0"][1], kz["scalars"]["Kz20_R0"][1]          # the errors only
    out["sigma"] = dict(M1=s1, M2=s2, P=2.2)
    say(f"\nMeasurement errors (values not read): M1 KZD1 K(1.1) sigma_m {s1:.2f}; M2 KZD1 K(2.0) sigma_m {s2:.2f}; P published sigma 2.20")
    say("\nBands over the four halo-free rows, and gaps in sigma_m")
    for foot in FOOT:
        out["bands"][foot] = {}
        for z, zs, sig in ((Z1, "1.1", (("M1", s1), ("P", 2.2))), (Z2, "2.0", (("M2", s2),))):
            b = bands(foot, z); out["bands"][foot][zs] = {k: list(b[k]) for k in ("EF", "RMv", "H")}
            say(f"  {foot:<9} z {zs}: RM-v {b['RMv'][0]:6.2f}-{b['RMv'][1]:6.2f} | exact field {b['EF'][0]:6.2f}-{b['EF'][1]:6.2f} | halo {b['H'][0]:6.2f}-{b['H'][1]:6.2f}")
            for mn, s in sig:
                say(f"      {mn}: gap RM-v to halo {gap(b['RMv'], b['H']) / s:5.2f} sigma | exact field to halo {gap(b['EF'], b['H']) / s:5.2f} sigma | RM-v to exact field {gap(b['RMv'], b['EF']) / s:5.2f} sigma")
        rb = ratio_bands(foot); out["bands"][foot]["ratio"] = {k: list(v) for k, v in rb.items()}
        say(f"  {foot:<9} ratio K(2.0)/K(1.1): RM-v {rb['RMv'][0]:.3f}-{rb['RMv'][1]:.3f} | exact field {rb['EF'][0]:.3f}-{rb['EF'][1]:.3f} | halo {rb['H'][0]:.3f}-{rb['H'][1]:.3f}")
    json.dump(out, open(os.path.join(HERE, "rkz2_stage1.json"), "w"), indent=1)
    return 0 if ok else 1


# ---------------------------------------------------------------- stage 2
def stage2():
    s1j = json.load(open(os.path.join(HERE, "rkz2_stage1.json")))
    if not s1j["controls_pass"]:
        say("NOT READY: a stage 1 control failed; numbers below are diagnostics only")
    kz = json.load(open(os.path.join(KZD, "kzd1_dr4.json")))
    M = {"M1": (kz["scalars"]["Kz11_R0"][0], kz["scalars"]["Kz11_R0"][1], Z1, "KZD1 DR4 K_z(R0, 1.1)"),
         "M2": (kz["scalars"]["Kz20_R0"][0], kz["scalars"]["Kz20_R0"][1], Z2, "KZD1 DR4 K_z(R0, 2.0)"),
         "P": (66.4, 2.2, Z1, "published K_z(1.1), carried by row RKZ")}
    say("RKZ2 stage 2 (run once). kappa = 1/2 FITTED; canonical / alt never pooled. KZD1 lane values are self-built, not independent of the theory's author.")
    say("Bracket = RM-v band + exact-field band; RM-phi NOT BUILT (its sealed band on McMillan baryons sits about 3.5 below RM-v's at 1.1 kpc), so the bracket may be slightly too narrow on its low side.")
    res = {}
    for mn in ("M1", "M2", "P"):
        m, s, z, lab = M[mn]
        say(f"\n##### {mn}: {lab} = {m:.2f} +- {s:.2f} Msun/pc^2")
        for foot in FOOT:
            b = bands(foot, z)
            dB = dist(m, s, [b["RMv"], b["EF"]]); dR = dist(m, s, [b["RMv"]]); dE = dist(m, s, [b["EF"]]); dH = dist(m, s, [b["H"]])
            w1 = "EXCLUDED (vertical)" if dB >= 3 else "NO VERDICT for form B"
            cp = lambda Fb: "  CANNOT PREFER" if gap(Fb, b["H"]) / s < 1 else ""
            say(f"  {foot}")
            say(f"    bands: RM-v {b['RMv'][0]:.2f}-{b['RMv'][1]:.2f} | exact field {b['EF'][0]:.2f}-{b['EF'][1]:.2f} | halo {b['H'][0]:.2f}-{b['H'][1]:.2f}")
            say(f"    d: bracket {dB:.2f} | RM-v {dR:.2f} | exact field {dE:.2f} | halo {dH:.2f}")
            say(f"    W1 kill-only on the bracket: {w1}")
            say(f"    W2 like for like, F = bracket: {lfl(dB, dH)}{'  CANNOT PREFER' if min(gap(b['RMv'], b['H']), gap(b['EF'], b['H'])) / s < 1 else ''}")
            say(f"    W3 RM-v alone: {'EXCLUDED (vertical)' if dR >= 3 else 'NO VERDICT'} ; like for like {lfl(dR, dH)}{cp(b['RMv'])}")
            say(f"    W3 exact field alone (row RKZ's reading on halo-free baryons): {'EXCLUDED (vertical)' if dE >= 3 else 'NO VERDICT'} ; like for like {lfl(dE, dH)}{cp(b['EF'])}")
            zr = [(v - m) / s for v in b["rm"]]; ze = [(v - m) / s for v in b["ef"]]
            say(f"    W4 z by row (low, middle lower, middle upper, high): RM-v {' '.join(f'{x:+.2f}' for x in zr)} -> {sum(abs(x) >= 3 for x in zr)} of 4 rows beyond 3 sigma")
            say(f"                                                         exact field {' '.join(f'{x:+.2f}' for x in ze)} -> {sum(abs(x) >= 3 for x in ze)} of 4 rows beyond 3 sigma")
            res[f"{mn}|{foot}"] = dict(m=m, s=s, d_bracket=dB, d_RMv=dR, d_EF=dE, d_H=dH, W1=w1, W2=lfl(dB, dH), W3_RMv=lfl(dR, dH), W3_EF=lfl(dE, dH),
                                       z_RMv=zr, z_EF=ze, n3_RMv=int(sum(abs(x) >= 3 for x in zr)), n3_EF=int(sum(abs(x) >= 3 for x in ze)))
    hv, hs = kz["scalars"]["H_Kz20_over_Kz11"][0], kz["headline"]["H|canonical"]["sigma"]
    say(f"\nInformation, no word: KZD1's ratio K(2.0)/K(1.1) = {hv:.3f} +- {hs:.3f}")
    for foot in FOOT:
        rb = ratio_bands(foot)
        say(f"  {foot:<9} RM-v {rb['RMv'][0]:.3f}-{rb['RMv'][1]:.3f} (d {dist(hv, hs, [rb['RMv']]):.2f}) | exact field {rb['EF'][0]:.3f}-{rb['EF'][1]:.3f} (d {dist(hv, hs, [rb['EF']]):.2f}) | halo {rb['H'][0]:.3f}-{rb['H'][1]:.3f} (d {dist(hv, hs, [rb['H']]):.2f})")
    json.dump(res, open(os.path.join(HERE, "rkz2_stage2.json"), "w"), indent=1)
    return 0


# ---------------------------------------------------------------- pulsars (post-result information)
def pulsars():
    pos = [r for r in csv.DictReader(open(os.path.join(PSR, "psr1_positions.csv"))) if r["kept"] == "1"]
    P = {}
    for r in csv.DictReader(open(os.path.join(PSR, "psr1_predictions.csv"))):
        P[(r["compilation"], r["name"], r["table"])] = float(r["dalos_m_s2"])
    meas = {(r["compilation"], r["name"]): float(r["a_m_s2"]) for r in csv.DictReader(open(os.path.join(PSR, "psr1_measured.csv")))}

    def rmv_dalos(tag, foot, l_deg, b_deg, d_kpc):
        l, b = math.radians(l_deg), math.radians(b_deg)
        n = np.array([-math.cos(b) * math.cos(l), math.cos(b) * math.sin(l), math.sin(b)])
        S = np.array([R0, 0.0, 0.0]); X = S + d_kpc * n
        def g3(x):
            R = math.hypot(x[0], x[1]); gR, gz = g_at("RMv", tag, foot, R, x[2])
            return np.array([gR * x[0] / R, gR * x[1] / R, gz])
        return float((g3(X) - g3(S)) @ n)

    say("RKZ2 pulsar block: POST-RESULT information only (PSR1's frozen grade is not re-run; no word is read here). kappa = 1/2 FITTED")
    # control: the same geometry code reproduces PSR1's committed N predictions when the cold mass is switched off
    tag0 = ROWS[0][1]; devs = []
    for r in pos:
        if r["compilation"] != "Moran2024": continue
        l, b = math.radians(float(r["l_deg"])), math.radians(float(r["b_deg"]))
        n = np.array([-math.cos(b) * math.cos(l), math.cos(b) * math.sin(l), math.sin(b)]); S = np.array([R0, 0.0, 0.0]); X = S + float(r["d_kpc"]) * n
        gN = lambda x: np.array([g_at("N", tag0, "canonical", math.hypot(x[0], x[1]), x[2])[0] * x[0] / math.hypot(x[0], x[1]),
                                 g_at("N", tag0, "canonical", math.hypot(x[0], x[1]), x[2])[0] * x[1] / math.hypot(x[0], x[1]),
                                 g_at("N", tag0, "canonical", math.hypot(x[0], x[1]), x[2])[1]])
        devs.append(abs(float((gN(X) - gN(S)) @ n) - P[("Moran2024", r["name"], f"N__{tag0}")]))
    say(f"  control: this block's geometry against PSR1's committed N predictions ({tag0}): max |difference| {max(devs):.2e} m/s^2")
    out = {}
    for comp in ("Moran2024", "Donlon2024"):
        kept = [r for r in pos if r["compilation"] == comp]
        sg = {r["name"]: float(r["sigma_m_s2"]) for r in kept}; names = [r["name"] for r in kept]
        tabs = [f"L_{f}__{c}" for f in FOOT for _, c in ROWS] + [f"{m}__{c}" for m in MASSES + ["Hfit", "N"] for _, c in ROWS]
        pull = lambda n, t: (meas[(comp, n)] - P[(comp, n, t)]) / sg[n]
        out5 = [n for n in names if all(abs(pull(n, t)) > 5 for t in tabs)]
        say(f"\n##### {comp}: {len(kept)} pulsars; more than 5 sigma from every PSR1 model: {', '.join(out5) if out5 else 'none'}")
        for foot in FOOT:
            say(f"  footing {foot}")
            for lab, tag in ROWS:
                RM = {r["name"]: rmv_dalos(tag, foot, float(r["l_deg"]), float(r["b_deg"]), float(r["d_kpc"])) for r in kept}
                def chi(pred, drop=(), cap=None):
                    t = 0.0
                    for n in names:
                        if n in drop: continue
                        x = (meas[(comp, n)] - pred(n)) / sg[n]
                        t += min(x * x, cap * cap) if cap else x * x
                    return t
                pr = lambda n: RM[n]; pe = lambda n: P[(comp, n, f"L_{foot}__{tag}")]
                S_h = [math.sqrt(sum(((RM[n] - P[(comp, n, f"{m}__{tag}")]) / sg[n]) ** 2 for n in names)) for m in MASSES]
                S_e = math.sqrt(sum(((RM[n] - pe(n)) / sg[n]) ** 2 for n in names))
                rows = []
                for nm, drop, cap in (("all", (), None), ("no outliers", tuple(out5), None), ("capped 3 sigma", (), 3.0)):
                    cR = chi(pr, drop, cap); cE = chi(pe, drop, cap); cH = [chi(lambda n, m=m: P[(comp, n, f"{m}__{tag}")], drop, cap) for m in MASSES]
                    rows.append((nm, cR, cE, min(cH), max(cH), len(names) - len(drop)))
                say(f"    {lab:<13} S(RM-v, halo) {min(S_h):.2f}-{max(S_h):.2f} | S(RM-v, exact field) {S_e:.2f}")
                for nm, cR, cE, h0, h1, N in rows:
                    say(f"       {nm:<15} N {N:2d}: chi2 RM-v {cR:8.1f} | exact field {cE:8.1f} | halo {h0:8.1f}-{h1:8.1f} | chi2_H - chi2_RMv {h0 - cR:+7.1f} to {h1 - cR:+7.1f} | chi2_EF - chi2_RMv {cE - cR:+7.1f}")
                # added after the block's first run (information, like the rest): where the data sit on the line from RM-v to another model
                keep = [n for n in names if n not in out5]; lam = {}
                for lab2, other in (("exact field", pe), ("halo M117", lambda n: P[(comp, n, f"H_M117__{tag}")])):
                    S2 = sum(((other(n) - RM[n]) / sg[n]) ** 2 for n in keep)
                    lm = sum((meas[(comp, n)] - RM[n]) * (other(n) - RM[n]) / sg[n] ** 2 for n in keep) / S2
                    cm = sum(((meas[(comp, n)] - RM[n] - lm * (other(n) - RM[n])) / sg[n]) ** 2 for n in keep)
                    er = math.sqrt(cm / (len(keep) - 1) / S2); lam[lab2] = [lm, er]
                    say(f"       line RM-v (0) -> {lab2} (1), outliers removed, error x sqrt(chi2/dof): {lm:+.2f} +- {er:.2f}  ({abs(lm) / er:.1f} sigma from RM-v, {abs(1 - lm) / er:.1f} from the {lab2})")
                out[f"{comp}|{foot}|{tag}"] = dict(S_halo=[min(S_h), max(S_h)], S_EF=S_e, rows=[list(x) for x in rows], line=lam)
    json.dump(out, open(os.path.join(HERE, "rkz2_pulsars.json"), "w"), indent=1)
    return 0


if __name__ == "__main__":
    rc = dict(stage1=stage1, stage2=stage2, pulsars=pulsars)[MODE]()
    tagn = {"stage1": "rkz2_stage1_MUTATE.out" if MUTATE else "rkz2_stage1.out", "stage2": "rkz2_stage2.out", "pulsars": "rkz2_pulsars.out"}[MODE]
    open(os.path.join(HERE, tagn), "w").write("\n".join(LOG) + "\n")
    sys.exit(rc)
