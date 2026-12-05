"""HSG1: the record's hosted-system rows under the PROPOSED frame convention (KFR1 / KFR2 S3).

Criteria FROZEN_CRITERIA.md (a686801027). POST HOC, information only: changes no gate or scorecard word, adopts nothing;
the convention stays PROPOSED. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED.

Usage: python3 hsg1.py [T1|T2]   (T1: every bracketed speed / 100; T2: R_A and the object's size swapped)
Reads only committed files of the record; no network.
"""
import csv, json, math, os, sys, time, resource
import numpy as np

T0 = time.time()
TWIN = sys.argv[1] if len(sys.argv) > 1 else ""
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
OUT, RES = [], {"lane": "HSG1", "criteria": "a686801027", "twin": TWIN, "checks": {}, "rows": {}, "objects": {}}


def P(s=""):
    print(s); OUT.append(s)


def check(name, ok, msg):
    RES["checks"][name] = dict(ok=bool(ok), msg=msg)
    P(f"{name} {'PASS' if ok else 'FAIL'} :: {msg}")


# ------------------------------------------------------------------ constants and MVS1's formulas (copied from
# closure_2026_12_04/MVS1_moving_sources_at_p9/mvs1.py lines 131-166 and 299-311, unchanged except mw_phantom's host mass
# and scale, which are arguments here)
Gn = 6.67430e-11; AU = 1.495978707e11; PC = 3.0856775814913673e16; KPC = 1e3 * PC
MSUN = 1.98847e30; GMS = 1.32712440018e20; Kn = 4 * math.pi * Gn
MU9 = 1e9 / (1e6 * PC)
RHO_UNIT = MSUN / PC ** 3
L24 = 24.0
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
FOOTS = ("canonical", "alt")


def gammaL(Lpc):
    return Kn * (Lpc * PC) ** 2 / 2


def Vofk(kk, Lpc, mu_, Mfac=1.0):
    chi_ = kk ** 2 / (Kn * Mfac + gammaL(Lpc) * kk ** 2) + mu_ ** 2 / Kn
    return 1 / chi_ - Kn / kk ** 2


def vphase(rho_, kk, Lpc, mu_, Mfac=1.0):
    V = Vofk(kk, Lpc, mu_, Mfac)
    return math.sqrt(rho_ * V) if V > 0 else float("nan")       # nan = dust (Jeans) branch


def host_phantom(Rkpc, a0, Mb=6.0e10, ah_kpc=3.0):
    A_H = ah_kpc * KPC

    def gtot(R):
        gN = Gn * Mb * MSUN / (R + A_H) ** 2
        return 0.5 * gN * (1 + math.sqrt(1 + 4 * a0 / gN))
    R = Rkpc * KPC; h = 1e-4 * R
    div = ((R + h) ** 2 * gtot(R + h) - (R - h) ** 2 * gtot(R - h)) / (2 * h) / R ** 2 / Kn
    rhob = Mb * MSUN * A_H / (2 * math.pi * R * (R + A_H) ** 3)
    return div - rhob, gtot(R) / a0


def phase_speed(rho_ph, xe, size_m, mu_):
    vs = [vphase(rho_ph, 1 / size_m, L24, mu_, Mf) for Mf in (1.0, (1 + 1 / xe) ** 2)]
    vs = [v for v in vs if v == v]
    return max(vs) if vs else float("nan")


# ------------------------------------------------------------------ RB2's boot_median and label (copied, rb2.py:158-164, :470-473)
def boot_median(vals, sds, nb=4000, seed=11):
    rng = np.random.default_rng(seed); vals = np.asarray(vals); sds = np.asarray(sds); n = len(vals); meds = np.empty(nb)
    for b in range(nb):
        ix = rng.integers(0, n, n); meds[b] = np.median(vals[ix] + rng.normal(0, 1, n) * sds[ix])
    q = np.percentile(meds, [2.5, 50, 97.5])
    return dict(median=float(q[1]), ci95=[float(q[0]), float(q[2])], n=int(n))


def label(st):
    lo, hi = st["ci95"]
    if lo <= 0 <= hi: return "B CONSISTENT"
    return "B FAILS HIGH" if lo > 0 else "B FAILS LOW"


# ------------------------------------------------------------------ R_3 (JDB1 jdb1.out:36, :78) and Jacobi radius (KFR2 kfr2_check.py:313)
R3_ZP = {"canonical": -1.636, "alt": -1.635}; R3_SL = 0.3356


def R3_kpc(Mb, f):
    return 10 ** (R3_ZP[f] + R3_SL * math.log10(Mb))


def rJ_iso_kpc(Mb, d_kpc, Vh_kms):
    D = d_kpc * KPC
    return D * (Gn * Mb * MSUN / (2 * (Vh_kms * 1e3) ** 2 * D)) ** (1 / 3) / KPC


def RA_m(Mb, w):
    return 2 * Gn * Mb * MSUN / w ** 2


# ------------------------------------------------------------------ inputs from the record
RB2 = json.load(open(os.path.join(REPO, "closure_2026_11_09/RB2_form_b_hosted_rows/rb2.json")))
X1 = list(csv.DictReader(open(os.path.join(REPO, "rebuild_2026_10_22/X1_hosted_recount/x1_per_system.csv"))))
XF1 = json.load(open(os.path.join(REPO, "closure_2026_11_08/XF1_moving_host_field/xf1.json")))
X1R = {(r["footing"], r["name"]): r for r in X1}

HOST_R3 = {"MW": {"canonical": 99.49, "alt": 99.45}, "MW_bracket": {"canonical": 123.9, "alt": 116.2},
           "M31": {"canonical": 149.4, "alt": 140.1}, "NGC1052": {"canonical": 113.9, "alt": 113.8}}
HOST_MB = {"MW": {"canonical": 6.0e10, "alt": 6.0e10}, "M31": {"canonical": 2.2521e11, "alt": 1.8635e11},
           "NGC1052": {"canonical": 1e11, "alt": 1e11}, "NGC1035": {"canonical": 0.5e10, "alt": 0.5e10}}
VH = {"MW": 200.0, "M31": 230.0}
SPEED_SCALE = 0.01 if TWIN == "T1" else 1.0
WBR = [50e3 * SPEED_SCALE, 300e3 * SPEED_SCALE]          # stated bracket (ASSUMPTION), FROZEN section 4.1


def moves(inside, own, RA, size):
    """reading L: the body moves through the host's clock beyond R_A and carries no boost at its readout."""
    if TWIN == "T2":
        RA, size = size, RA
    return inside and (not own) and RA < size


# ================================================================== KNOWN ANSWERS
P("=" * 100); P("HSG1 known answers" + (f"   [TWIN {TWIN}]" if TWIN else ""))
# KA1 the Sun
ka1 = []
for f, rho0 in (("canonical", 0.0447), ("alt", 0.0514)):
    r = rho0 * RHO_UNIT
    v0 = math.sqrt(r / (1 / gammaL(L24))); v9 = math.sqrt(r / (1 / gammaL(L24) + MU9 ** 2 / Kn))
    ka1.append((f, 229.8e3 / v0, 229.8e3 / v9))
RA_sun = (RA_m(1.0, 229.8e3) * MSUN / MSUN / AU, RA_m(1.0, 247.30e3) / AU)
RA_sun = (2 * GMS / 229.8e3 ** 2 / AU, 2 * GMS / 247.30e3 ** 2 / AU)
tgt = dict(M0=(275.5, 256.9), M9=(4.675e6, 4.360e6), RA=(0.0336, 0.0290))
dev = max(abs(ka1[0][1] / tgt["M0"][0] - 1), abs(ka1[1][1] / tgt["M0"][1] - 1), abs(ka1[0][2] / tgt["M9"][0] - 1),
          abs(ka1[1][2] / tgt["M9"][1] - 1), abs(RA_sun[0] / tgt["RA"][0] - 1), abs(RA_sun[1] / tgt["RA"][1] - 1))
check("KA1", dev <= 0.01, f"Sun Mach mu0 {ka1[0][1]:.1f} / {ka1[1][1]:.1f} (275.5 / 256.9), P9 {ka1[0][2]:.4g} / {ka1[1][2]:.4g} "
      f"(4.675e6 / 4.360e6); R_A {RA_sun[0]:.4f} AU at 229.8, {RA_sun[1]:.4f} AU at 247.30 (0.0336 / 0.0290); max rel dev {dev:.1e}")
RES["objects"]["Sun"] = dict(Mach_mu0=[ka1[0][1], ka1[1][1]], Mach_P9=[ka1[0][2], ka1[1][2]], RA_AU=list(RA_sun))

# KA2 outer globulars (MVS1 GC table, mvs1.py:142-143)
GC = {"Pal 4": dict(LV=1.838e4, rh=15.88, RGC=104.05, sN=0.97, s24=1.28), "Pal 14": dict(LV=1.156e4, rh=27.63, RGC=68.55, sN=0.56, s24=0.90),
      "NGC 2419": dict(LV=5.021e5, rh=19.76, RGC=95.93, sN=4.36, s24=5.54)}
KA2T = {"canonical": {"Pal 4": (3.145e-24, 168), "Pal 14": (7.211e-24, 93.7), "NGC 2419": (3.697e-24, 134)},
        "alt": {"Pal 4": (3.459e-24, 146), "Pal 14": (7.933e-24, 81.7), "NGC 2419": (4.066e-24, 117)}}
d2 = 0.0; ka2 = []
for f in FOOTS:
    for n, g in GC.items():
        rph, xe = host_phantom(g["RGC"], A0[f])
        v = phase_speed(rph, xe, g["rh"] * PC, 0.0)
        M = 50e3 / v
        d2 = max(d2, abs(rph / KA2T[f][n][0] - 1), abs(M / KA2T[f][n][1] - 1))
        ka2.append(f"{f[:3]} {n} rho {rph:.4g} Mach(50) {M:.4g}")
check("KA2", d2 <= 0.01, "; ".join(ka2) + f"; max rel dev {d2:.1e}")

# KA3 RB2 class medians (prim)
KA3T = {"canonical": {"MW ultra-faint": 0.634, "bright M31": 0.273, "MW classical": 0.281},
        "alt": {"MW ultra-faint": 0.592, "bright M31": 0.231, "MW classical": 0.241}}
d3 = 0.0; ka3 = []
for f in FOOTS:
    ps = RB2["footings"][f]["per_system"]
    for c, t in KA3T[f].items():
        rr = [r for r in ps if r["cls"] == c]
        st = boot_median([r["Delta"]["prim"] for r in rr], [r["sd"]["prim"] for r in rr])
        d3 = max(d3, abs(st["median"] - t)); ka3.append(f"{f[:3]} {c} {st['median']:+.3f}")
check("KA3", d3 <= 0.002, "; ".join(ka3) + f"; max |d| {d3:.4f} dex (line 0.002)")

# KA4 the record's moving column (XF1 C2)
KA4T = {"canonical": {"MW classical": 1.208, "bright M31": 1.555}, "alt": {"MW classical": 1.203, "bright M31": 1.555}}
d4 = 0.0; ka4 = []
for f in FOOTS:
    eps = XF1["footings"][f]["C2"]["MW classical"]["eps_used"]
    for c, t in KA4T[f].items():
        rr = [r for r in X1 if r["footing"] == f and r["cls"] == c]
        st = boot_median([float(r["Delta[Newton]"]) - math.log10(1 + eps) for r in rr], [float(r["sdMC[Newton]"]) for r in rr])
        d4 = max(d4, abs(st["median"] - t)); ka4.append(f"{f[:3]} {c} {st['median']:+.3f}")
check("KA4", d4 <= 0.002, "; ".join(ka4) + f"; max |d| {d4:.4f} dex (line 0.002)")

# KA5 R_3 and KFR2's INFO cases
d5 = max(abs(R3_kpc(10 ** 10.825, "canonical") / 99.49 - 1), abs(R3_kpc(10 ** 10.825, "alt") / 99.45 - 1))
KFR2I = (("globular 2e4 at 70", 2e4, 70.0, 200.0, 0.641, 0.174), ("globular 1e5 at 30", 1e5, 30.0, 220.0, 1.1, 0.159),
         ("dwarf 3e5 at 80", 3e5, 80.0, 200.0, 1.59, 0.469), ("LMC-like 3e9 at 50", 3e9, 50.0, 220.0, 35.2, 6.93))
d5b = 0.0; ka5 = []
for lab, Mb, D, Vh, r3t, rjt in KFR2I:
    r3, rj = R3_kpc(Mb, "canonical"), rJ_iso_kpc(Mb, D, Vh)
    d5b = max(d5b, abs(r3 / r3t - 1), abs(rj / rjt - 1)); ka5.append(f"{lab}: R_3 {r3:.3g}, r_J {rj:.3g}")
check("KA5", d5 <= 0.005 and d5b <= 0.01 + 0.005 * 0, f"MW R_3 {R3_kpc(10 ** 10.825, 'canonical'):.2f} / {R3_kpc(10 ** 10.825, 'alt'):.2f} "
      f"(99.49 / 99.45, dev {d5:.1e}); KFR2 INFO " + "; ".join(ka5) + f" (max rel dev {d5b:.1e}, line 1 % on 3-figure quotes)")
ALL_KA = all(c["ok"] for c in RES["checks"].values())
if not ALL_KA:
    P("A known answer failed: no word is printed."); RES["words"] = None
    json.dump(RES, open(os.path.join(HERE, f"hsg1{'_TWIN_' + TWIN if TWIN else ''}.json"), "w"), indent=1)
    sys.exit(0)

# ================================================================== per object, per footing
P("=" * 100); P("Per-object quantities (speed bracket [50, 300] km/s is an ASSUMPTION; P9 = mu_K 1e9 / Mpc)")
WORDS = {}


def vh_host(host, f):
    if host in VH: return VH[host]
    return (Gn * HOST_MB[host][f] * MSUN * A0[f]) ** 0.25 / 1e3      # the law's flat speed of the host's baryons


def object_row(f, name, host, d_kpc, Mb, size_m, rJ_kpc, mw_bracket=False):
    """returns dict with Mach, R_A, own-R_3, inside, moves at each speed end."""
    hostkey = host
    R3h = None
    if host in ("MW", "M31", "NGC1052", "NGC1035"):
        R3h = HOST_R3["MW_bracket" if (host == "MW" and mw_bracket) else host][f] if host != "NGC1035" else R3_kpc(HOST_MB["NGC1035"][f], f)
    inside = (R3h is not None) and d_kpc < R3h
    R3o = R3_kpc(Mb, f)
    own = (rJ_kpc is not None) and (R3o < rJ_kpc)
    o = dict(host=host, d_kpc=d_kpc, host_R3_kpc=R3h, inside=inside, R3_own_kpc=R3o, rJ_kpc=rJ_kpc, own_R3=own, size_pc=size_m / PC)
    if R3h is not None:
        rph, xe = host_phantom(d_kpc, A0[f], HOST_MB[hostkey][f])
        v0 = phase_speed(rph, xe, size_m, 0.0); v9 = phase_speed(rph, xe, size_m, MU9)
        o.update(rho_ph=rph, x_e=xe, v_phase_mu0=v0, v_phase_P9=v9)
        o["Mach_mu0"] = [w / v0 for w in WBR]
        o["Mach_P9"] = ["inf (dust branch)" if v9 != v9 else w / v9 for w in WBR]
    o["RA_pc"] = [RA_m(Mb, w) / PC for w in WBR]
    o["w_RA_eq_size_kms"] = math.sqrt(2 * Gn * Mb * MSUN / size_m) / 1e3
    o["moves"] = [moves(inside, own, RA_m(Mb, w), size_m) for w in WBR]
    # DEPARTURE D1: the baryons-only Jacobi radius (KFR2 kfr2_check.py:313, the test S3 used), beside the frozen one
    if R3h is not None:
        o["rJ_bar_kpc"] = rJ_iso_kpc(Mb, d_kpc, vh_host(host, f))
        o["own_R3_bar"] = R3o < o["rJ_bar_kpc"]
        o["moves_bar"] = [moves(inside, o["own_R3_bar"], RA_m(Mb, w), size_m) for w in WBR]
    return o


# ---- dwarfs (RB2 per-system rows)
CLASSES = ("MW classical", "MW ultra-faint", "bright M31")
for f in FOOTS:
    ps = RB2["footings"][f]["per_system"]
    WORDS[f] = {}
    objs = {}
    for mwb in (False, True):
        for r in ps:
            x = X1R[(f, r["name"])]
            host = {"MW": "MW", "M31": "M31"}.get(r["host"], "field")
            d = float(x["d_host_kpc"]); Mb = 10 ** float(x["logMstar"]); size = r["r12_pc"] * PC
            rJ = r["rJ_over_r12"]["prim"] * r["r12_pc"] / 1e3 if r["rJ_over_r12"]["prim"] is not None else None
            if host == "field":
                o = dict(host="field", d_kpc=d, inside=False, own_R3=False, moves=[False, False], moves_bar=[False, False], own_R3_bar=False, RA_pc=[RA_m(Mb, w) / PC for w in WBR],
                         R3_own_kpc=R3_kpc(Mb, f), rJ_kpc=rJ, size_pc=r["r12_pc"])
            else:
                o = object_row(f, r["name"], host, d, Mb, size, rJ, mwb)
            o.update(cls=r["cls"], B=(r["Delta"]["prim"], r["sd"]["prim"]), N=(float(x["Delta[Newton]"]), float(x["sdMC[Newton]"])),
                     k_i=r["k_i"], s_i=r["s_i"], B_iso=r["Delta"]["iso"], B_strong=r["Delta"]["strong"])
            objs[(mwb, r["name"])] = o
    RES["objects"][f] = {f"{n}{' [MW R3 124/116]' if m else ''}": o for (m, n), o in objs.items()}

    # class statistics: reading L at each speed end, MW R_3 primary and bracket
    P(f"\n[{f}] dwarf classes (RB2 statistic, per-row value Newton if the body moves, else form B prim)")
    cls_res = {}
    for c in CLASSES:
        rows = [o for (m, n), o in objs.items() if not m and o["cls"] == c]
        stB = boot_median([o["B"][0] for o in rows], [o["B"][1] for o in rows])
        cell = {}
        for tst, mk in (("A", "moves"), ("B", "moves_bar")):
            for mwb in (False, True):
                for j, wl in enumerate(("w50", "w300")):
                    rr = [o for (m, n), o in objs.items() if m == mwb and o["cls"] == c]
                    vals = [o["N"][0] if o[mk][j] else o["B"][0] for o in rr]
                    sds = [o["N"][1] if o[mk][j] else o["B"][1] for o in rr]
                    st = boot_median(vals, sds); nm = sum(o[mk][j] for o in rr)
                    cell[(tst, mwb, wl)] = dict(stat=st, label=label(st), n_moving=nm, n=len(rr),
                                                moving=[o_n for (m, o_n), o in objs.items() if m == mwb and o["cls"] == c and o[mk][j]])
        labs = {k: v["label"] for k, v in cell.items()}
        P(f"  {c:15s} B (record): {stB['median']:+.3f} [{stB['ci95'][0]:+.3f}, {stB['ci95'][1]:+.3f}] {label(stB)} | no boost (L): "
          + "; ".join(f"test {k[0]} {'R3 124/116' if k[1] else 'R3 99.5'} {k[2]}: {v['stat']['median']:+.3f} [{v['stat']['ci95'][0]:+.3f}, "
                      f"{v['stat']['ci95'][1]:+.3f}] {v['label']} ({v['n_moving']}/{v['n']} moving)" for k, v in cell.items()))
        cls_res[c] = dict(B=dict(stat=stB, label=label(stB)), L={f"test{k[0]}_{'R3bracket' if k[1] else 'R3primary'}_{k[2]}": v for k, v in cell.items()},
                          labels_L=sorted(set(labs.values())))
    # Mach / R_A summary for the classes
    for c in CLASSES:
        rows = [o for (m, n), o in objs.items() if not m and o["cls"] == c and o.get("v_phase_mu0") is not None]
        P(f"  {c:15s} phase speed mu0 {min(o['v_phase_mu0'] for o in rows):.3g}-{max(o['v_phase_mu0'] for o in rows):.3g} m/s; "
          f"min Mach mu0 at 50 km/s {min(o['Mach_mu0'][0] for o in rows):.3g}; P9: "
          f"{'dust branch for all' if all(isinstance(o['Mach_P9'][0], str) for o in rows) else 'some finite'}; "
          f"max R_A/r_1/2 at 50 km/s {max(o['RA_pc'][0] / o['size_pc'] for o in rows):.3g}; own R_3: "
          f"{sum(o['own_R3'] for o in rows)}/{len(rows)} (baryons-only r_J: {sum(o['own_R3_bar'] for o in rows)}); inside host R_3: {sum(o['inside'] for o in rows)}/{len(rows)} "
          f"(MW bracket: {sum(objs[(True, n)]['inside'] for (m, n), o in objs.items() if not m and o['cls'] == c)})")
    RES["rows"].setdefault("dwarf_classes", {})[f] = cls_res

    # ---- row 36 objects
    P(f"[{f}] row 36 objects (LOW rule: value + 2 s < 0)")
    r36 = {}
    for n in ("NGC 147", "IC 1613"):
        for mwb in (False,):
            o = objs[(mwb, n)]
            sB = math.hypot(o["B"][1], 0.15 * o["k_i"]); sN = math.hypot(o["N"][1], 0.15)
            lowB = o["B_iso"] + 2 * o["s_i"] < 0
            lowN = o["N"][0] + 2 * sN < 0
            per = [lowN if o["moves"][j] else lowB for j in range(2)]
            perb = [lowN if o["moves_bar"][j] else lowB for j in range(2)]
            r36[n] = dict(host=o["host"], d_kpc=o["d_kpc"], inside=o["inside"], own=o["own_R3"], own_bar=o["own_R3_bar"], moves=o["moves"],
                          moves_bar=o["moves_bar"], RA_pc=o["RA_pc"], size_pc=o["size_pc"], B_iso=o["B_iso"], s_i=o["s_i"], N=o["N"][0], sN=sN,
                          LOW_record=lowB, LOW_L={"A": per, "B": perb})
            P(f"  {n}: host {o['host']} d {o['d_kpc']:.1f} kpc (host R_3 {o.get('host_R3_kpc')}), own R_3 {o['own_R3']}, R_A at 50/300 "
              f"{o['RA_pc'][0]:.0f} / {o['RA_pc'][1]:.0f} pc vs r_1/2 {o['size_pc']:.0f} pc, moves A {o['moves']} B {o['moves_bar']}; B {o['B_iso']:+.3f} "
              f"(s {o['s_i']:.3f}) LOW {lowB}; Newton {o['N'][0]:+.3f} (s {sN:.3f}) LOW {lowN}; LOW under L at 50/300: A {per} B {perb}")
    df = RB2["footings"][f]["df"]
    DFG = {"DF2": dict(Ms=2.0e8, Re=2.0, dproj=df["DF2"]["d_proj_kpc"]), "DF4": dict(Ms=1.5e8, Re=1.6, dproj=df["DF4"]["d_proj_kpc"])}
    for n, g in DFG.items():
        size = (4 / 3) * g["Re"] * KPC; rJ = df[n]["rJ_over_r12"] * (4 / 3) * g["Re"]
        lowB = df[n]["E_iso"] + 2 * df[n]["e_iso"] < 0; lowN = df[n]["E_N"] + 2 * df[n]["e_N"] < 0
        hosts = [("NGC1052", g["dproj"])] + ([("NGC1035", 21.5)] if n == "DF4" else [])
        for hst, dd in hosts:
            o = object_row(f, n, hst, dd, g["Ms"], size, rJ)
            per = {"A": [lowN if o["moves"][j] else lowB for j in range(2)], "B": [lowN if o["moves_bar"][j] else lowB for j in range(2)]}
            r36[f"{n} (host {hst})"] = dict(rJ_bar_kpc=o["rJ_bar_kpc"], own_bar=o["own_R3_bar"], moves_bar=o["moves_bar"], d_proj_kpc=dd, host_R3_kpc=o["host_R3_kpc"], inside=o["inside"], own=o["own_R3"],
                                          R3_own_kpc=o["R3_own_kpc"], rJ_kpc=rJ, moves=o["moves"], RA_pc=o["RA_pc"],
                                          size_pc=o["size_pc"], Mach_mu0=o.get("Mach_mu0"), E_B_dex=df[n]["E_iso"] / math.log(10),
                                          E_N_dex=df[n]["E_N"] / math.log(10), LOW_record=lowB, LOW_L=per)
            P(f"  {n} host {hst} d_proj {dd:.1f} kpc (host R_3 {o['host_R3_kpc']:.1f}{', NGC 1035 M_b 0.5e10 (TSD4 low end)' if hst == 'NGC1035' else ''}), "
              f"own R_3 {o['R3_own_kpc']:.2f} vs r_J {rJ:.2f} kpc -> own {o['own_R3']} (baryons-only r_J {o['rJ_bar_kpc']:.2f} -> own {o['own_R3_bar']}); Mach mu0 at 50 {o['Mach_mu0'][0]:.3g}; "
              f"R_A 50/300 {o['RA_pc'][0]:.0f} / {o['RA_pc'][1]:.0f} pc vs r_1/2 {o['size_pc']:.0f}; moves A {o['moves']} B {o['moves_bar']}; "
              f"B {df[n]['E_iso'] / math.log(10):+.3f} LOW {lowB}; Newton {df[n]['E_N'] / math.log(10):+.3f} LOW {lowN}; LOW under L {per}")
    RES["rows"].setdefault("row36", {})[f] = r36

    # ---- individual RB2 rows (information)
    for n in ("Crater II", "Antlia II", "Cassiopeia III", "Sagittarius"):
        o, ob = objs[(False, n)], objs[(True, n)]
        sN = math.hypot(o["N"][1], 0.15)
        P(f"  info {n}: host {o['host']} d {o['d_kpc']:.1f} kpc inside R_3 {o['inside']} (MW bracket {ob['inside']}), own R_3 {o['own_R3']}, "
          f"moves {o['moves']}; B prim {o['B'][0]:+.3f}, B iso {o['B_iso']:+.3f}; Newton {o['N'][0]:+.3f} (s {sN:.3f})")

    # ---- globulars (G6)
    P(f"[{f}] outer globulars (G6)")
    gcs = {}
    for mwb in (False, True):
        for n, g in GC.items():
            Mb = 1.67 * g["LV"]
            o = object_row(f, n, "MW", g["RGC"], Mb, g["rh"] * PC, rJ_iso_kpc(Mb, g["RGC"], 200.0), mwb)
            o["static_excess"] = g["s24"] / g["sN"] - 1
            gcs[f"{n}{' [MW R3 bracket]' if mwb else ''}"] = o
            if not mwb:
                P(f"  {n}: R_GC {g['RGC']} kpc inside MW R_3 {o['inside']} (bracket {HOST_R3['MW_bracket'][f]}: "
                  f"{g['RGC'] < HOST_R3['MW_bracket'][f]}); own R_3 {o['R3_own_kpc']:.3f} vs r_J {o['rJ_kpc']:.3f} kpc -> {o['own_R3']}; "
                  f"Mach mu0 {o['Mach_mu0'][0]:.3g}-{o['Mach_mu0'][1]:.3g}, P9 {o['Mach_P9'][0]}; R_A {o['RA_pc'][0]:.3g}-{o['RA_pc'][1]:.3g} pc "
                  f"vs r_h {g['rh']} pc; moves {o['moves']}; static sigma excess {o['static_excess']:+.3f} -> no boost 0")
    RES["rows"].setdefault("G6", {})[f] = gcs

    # ---- wide binaries, the LMC
    wb = {}
    for w in (229.8e3, 247.30e3):
        ws = w * (SPEED_SCALE if TWIN == "T1" else 1.0)
        Mtot = 1.5; s = 20e3 * AU
        RA = RA_m(Mtot, ws); RAc = RA if TWIN != "T2" else s
        sz = s if TWIN != "T2" else RA
        own = R3_kpc(Mtot, f) < rJ_iso_kpc(Mtot, 8.178, 229.8)
        wb[f"{w / 1e3:.1f}"] = dict(RA_AU=RA / AU, own_R3=own, R3_own_pc=R3_kpc(Mtot, f) * 1e3, rJ_pc=rJ_iso_kpc(Mtot, 8.178, 229.8) * 1e3,
                                    moves=(not own) and RAc < sz)
    P(f"[{f}] wide binaries (1.5 Msun, 20 kAU, stated): " + "; ".join(f"w {k}: R_A {v['RA_AU']:.3g} AU, own R_3 {v['own_R3']} "
                                                                     f"({v['R3_own_pc']:.1f} vs r_J {v['rJ_pc']:.2f} pc), moves {v['moves']}" for k, v in wb.items()))
    RES["rows"].setdefault("G2", {})[f] = wb
    wl = 324e3 * SPEED_SCALE
    Ml = 4.07e9; szl = 5.0 * KPC
    rJl = rJ_iso_kpc(Ml, 50.0, 220.0)
    ol = object_row(f, "LMC", "MW", 50.0, Ml, szl, rJl)
    RAl = RA_m(Ml, wl); mvl = moves(ol["inside"], ol["own_R3"], RAl, szl)
    rph, xe = host_phantom(50.0, A0[f]); v0 = phase_speed(rph, xe, szl, 0.0)
    P(f"[{f}] LMC: inside MW R_3 {ol['inside']}; own R_3 {ol['R3_own_kpc']:.1f} vs r_J {rJl:.2f} kpc -> {ol['own_R3']}; at 324 km/s "
      f"R_A {RAl / KPC:.3f} kpc vs 5 kpc, Mach mu0 {wl / v0:.3g}, P9 {'dust branch' if ol['v_phase_P9'] != ol['v_phase_P9'] else ol['v_phase_P9']}; moves {mvl}")
    RES["rows"].setdefault("row34", {})[f] = dict(inside=ol["inside"], own=ol["own_R3"], RA_kpc=RAl / KPC, Mach_mu0=wl / v0, moves=mvl)

# ================================================================== words
P("=" * 100); P("WORDS (reading K = KFR2 section 5 text; reading L = literal, KFR2 S3)")


def fragile(labels):
    return len(set(labels)) > 1


for f in FOOTS:
    W = {}
    # H1, H2, H3, H8 from the computed quantities and the record (KFR2 section 4-5; CQ2; D10; RFX1)
    sun_moves = SPEED_SCALE == 1.0 and TWIN != "T2"      # R_A 0.03 AU < 1.524 AU unless a twin moves it
    if TWIN == "T1":
        sun_moves = (2 * GMS / (229.8e3 * 0.01) ** 2) < 1.524 * AU
    W["H1 G1"] = ("STATIC BOOST USED, WORD WOULD STAND (PASSES; moving Sun Cassini <= 0.063, P9 wake 1.6e-6 / 1.9e-6 of Park)"
                  if sun_moves else "NOT EVALUABLE (R_A beyond Mars's orbit: inside R_A not decided)")
    W["H1 G3"] = ("STATIC BOOST USED, WORD WOULD STAND (PASSES; gamma - 1 = 0 at O(GM); Mars <= 0.617, rung means <= 0.078)"
                  if sun_moves else "NOT EVALUABLE (R_A beyond Mars's orbit)")
    W["H1 G9"] = "NO STATIC BOOST USED (alpha1 = alpha2 = 0 for any w; the C8 leaf-tilt line is own-frame, nothing to act on)"
    W["H1 row 2"] = W["H1 G3"]
    wbm = all(v["moves"] for v in RES["rows"]["G2"][f].values())
    W["H2 G2 / row 38 / G15"] = ("STATIC BOOST USED, WORD WOULD STAND (G2 FAILS: gamma_r = 1, V3S-MOVE; G15 label UNDECIDED untouched)"
                                 if wbm else "NOT EVALUABLE (R_A beyond the separation)")
    gcw = []
    for mwb in (False, True):
        g = RES["rows"]["G6"][f]
        mv = [any(g[f"{n}{' [MW R3 bracket]' if mwb else ''}"]["moves"]) for n in GC]
        gcw.append(mv)
    W["H3 G6"] = ("STATIC BOOST USED, WORD WOULD STAND (PASSES: Newton fits, D10 'No finite L* beats Newton'; static excess "
                  "+0.32 / +0.61 / +0.27 -> 0; the L* floor 21.68 / 22.85 pc no longer follows from G6; Pal 4 at 104.05 kpc is outside "
                  "the MW's R_3 at 99.5 and inside at 124 / 116)" if any(gcw[0]) else "NOT EVALUABLE (no cluster moves)")
    lm = RES["rows"]["row34"][f]
    W["H8 row 34 (L)"] = ("STATIC BOOST USED, WORD WOULD STAND (R2's m_L 2.5e10 carries the LMC's halo; with no boost R1 applies: "
                          "REFLEX WITHIN THE BOUND, FRAGILE, B_first 21.1 / 21.7, z 1.60 / 1.49)" if lm["moves"] else "NOT EVALUABLE (LMC does not move under the twin)")
    W["H8 row 34 (K)"] = "NOT GRADED BY THE CONVENTION (the LMC has an extended halo of its own)"
    # dwarfs: test A = the frozen Jacobi radius (RB2's primary, the law's); test B = baryons-only (DEPARTURE D1, S3's test)
    cr = RES["rows"]["dwarf_classes"][f]
    for tst in ("A", "B"):
        for c in CLASSES:
            cells = {k: v for k, v in cr[c]["L"].items() if k.startswith(f"test{tst}_")}
            labsL = [v["label"] for v in cells.values()]
            rec = cr[c]["B"]["label"]
            prim = cells[f"test{tst}_R3primary_w300"]
            nmv = prim["n_moving"]
            if all(v["n_moving"] == 0 for v in cells.values()):
                w = "NOT GRADED BY THE CONVENTION (no member moves: outside the host's R_3, an R_3 of its own, or R_A beyond the size)"
            elif prim["label"] == rec:
                w = (f"STATIC BOOST USED, WORD WOULD STAND ({rec}; {prim['stat']['median']:+.3f} [{prim['stat']['ci95'][0]:+.3f}, "
                     f"{prim['stat']['ci95'][1]:+.3f}], {nmv}/{prim['n']} members moving)")
            else:
                w = (f"STATIC BOOST USED, WORD WOULD CHANGE ({rec} -> {prim['label']}; {prim['stat']['median']:+.3f} "
                     f"[{prim['stat']['ci95'][0]:+.3f}, {prim['stat']['ci95'][1]:+.3f}], {nmv}/{prim['n']} members moving)")
            if fragile(labsL):
                w += ", FRAGILE (" + "; ".join(f"{k.split('_', 1)[1]} {v['label']} {v['stat']['median']:+.3f} [{v['stat']['ci95'][0]:+.3f}, {v['stat']['ci95'][1]:+.3f}]" for k, v in cells.items()) + ")"
            W[f"class {c} (L, test {tst})"] = w
        mwc = {k: v for k, v in cr["MW classical"]["L"].items() if k.startswith(f"test{tst}_")}
        labs37 = [v["label"] for v in mwc.values()]
        p37 = mwc[f"test{tst}_R3primary_w300"]
        detail = "; ".join(f"{k.split('_', 1)[1]} {v['label']} {v['stat']['median']:+.3f} [{v['stat']['ci95'][0]:+.3f}, "
                           f"{v['stat']['ci95'][1]:+.3f}] moving {v['moving']}" for k, v in mwc.items())
        if all(v["n_moving"] == 0 for v in mwc.values()):
            W[f"H4/H5 row 37 (L, test {tst})"] = "NOT GRADED BY THE CONVENTION (no MW classical dwarf moves; Coma UDGs: hot host)"
        elif p37["label"] == "B CONSISTENT":
            W[f"H4/H5 row 37 (L, test {tst})"] = ("STATIC BOOST USED, WORD WOULD STAND (PASSES, decided by MW classical alone, Coma UDGs NOT GRADED"
                                                + (f"), FRAGILE (would change to FAILS in some cell: {detail})" if fragile(labs37) else f": {detail})"))
        else:
            W[f"H4/H5 row 37 (L, test {tst})"] = ("STATIC BOOST USED, WORD WOULD CHANGE (PASSES -> FAILS, decided by MW classical alone, Coma UDGs NOT GRADED: "
                                                + detail + ")" + (", FRAGILE" if fragile(labs37) else ""))
        W[f"H6 row 35 (L, test {tst})"] = ("NOT EVALUABLE at the scorecard level (NO POWER rests on DSB1's blind budget, not re-run); RB2's class labels: "
                                         + "; ".join(f"{c} {cr[c]['B']['label']} {cr[c]['B']['stat']['median']:+.3f} -> "
                                                     f"{cr[c]['L'][f'test{tst}_R3primary_w300']['label']} {cr[c]['L'][f'test{tst}_R3primary_w300']['stat']['median']:+.3f}"
                                                     for c in ("MW ultra-faint", "bright M31")))
        r36 = RES["rows"]["row36"][f]
        still_low = [k for k, v in r36.items() if all(v["LOW_L"][tst]) and "NGC1035" not in k]
        changed36 = [k for k, v in r36.items() if v["LOW_record"] and not all(v["LOW_L"][tst])]
        W[f"H7 row 36 (L, test {tst})"] = (f"STATIC BOOST USED, WORD WOULD STAND (FAILS: still LOW {still_low}; no longer LOW at some speed or host: {changed36})"
                                         if still_low else f"STATIC BOOST USED, WORD WOULD CHANGE (FAILS -> no LOW row left: {changed36})")
    W["H4/H5 row 37 (K)"] = "NOT GRADED BY THE CONVENTION (satellite galaxies with an extended halo; Coma's host is hot)"
    W["H6 row 35 (K)"] = "NOT GRADED BY THE CONVENTION (satellite galaxies with an extended halo)"
    W["H7 row 36 (K)"] = "NOT GRADED BY THE CONVENTION (dwarf galaxies with an extended halo; IC 1613 has no host)"
    W["H9 rows 30, 27, 28"] = "NO STATIC BOOST USED (satellites and halo stars are tracers of the host's field; their own field does not enter)"
    W["H10 G10a SPARC / G10c LSB, HUDs / G10d ellipticals (L)"] = "NOT EVALUABLE (the record holds no host list for these galaxies)"
    W["H10 G10 (K)"] = "NOT GRADED BY THE CONVENTION (galaxies with extended haloes)"
    W["H10 G11a / G11b KiDS stacks (L)"] = "NOT EVALUABLE (the satellite share per stack and each host's R_3 are not in the deciding number)"
    W["H10 G11c KiDS isolated lenses"] = "NO STATIC BOOST USED (isolated by selection: no host)"
    W["H10 G13 / RB1 cluster members, the Bullet"] = "NOT GRADED BY THE CONVENTION (hot hosts, rule 5: no slow-system R_3)"
    W["H11 G12"] = "NO STATIC BOOST USED (the host's own field; the clock standing in the host is the convention's premise)"
    WORDS[f] = W
    P(f"\n[{f}]")
    for k, v in W.items():
        P(f"  {k}: {v}")
RES["words"] = WORDS
RES["runtime_s"] = time.time() - T0
RES["peak_rss_gb"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024 ** 3
P(f"\nruntime {RES['runtime_s']:.1f} s, peak RSS {RES['peak_rss_gb']:.3f} GB")
tag = f"_TWIN_{TWIN}" if TWIN else ""
json.dump(RES, open(os.path.join(HERE, f"hsg1{tag}.json"), "w"), indent=1, default=str)
open(os.path.join(HERE, f"hsg1{tag}.out"), "w").write("\n".join(OUT) + "\n")
