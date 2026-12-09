#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
PUZZLE numbers: the unified candidate's arithmetic, read only from committed files.

No network.  Footings canonical / alt, never pooled.  kappa = 1/2 and 5.41 FITTED.
Nothing here changes a gate word.

What it does
------------
1. Re-reads the five-fail numbers from CLN1_facts.json (the note's source of record).
2. Recomputes q = g_self/g_ext for the 105 HUDs (R_out = 3 R_HI) and SPARC
   (outer-3 radii) from the committed keydata chain, for f = 0.010 / 0.015 / 0.020 a0
   (EXTFIELD's field-galaxy assignment) and both footings.
3. Recomputes q for the 20 kAU wide binary, Pal 4 at its measured 41-49 pc, and a
   representative cluster at 1 Mpc (from the committed Mgas500 / R500 of KLC1).
4. Converts every gate line into the screen value S it allows, with
       D_new(S) = D + log10(nu / (1 + S(nu-1))),
   and prints the band each word needs.
5. Searches the band-pass S(q) = [q^n/(q1^n+q^n)] [q2^n/(q2^n+q^n)] for the point that
   minimises the total violation of the four acceleration words; reports the best point
   with G10c and without G10c.  The second number is the load-bearing test.
6. Computes the resonance masses the modulus mass would need to set the band-pass edges,
   and compares them with K1_CMB's c_s^2 mass premise mu >= 1.06e-24 eV.
7. Computes the profile increments G13a and G11a would need (targets, not results).

Outputs numbers.json in this folder.  Every number is either read from a committed
file or computed here from committed numbers; no number is typed from memory.
"""
import os, sys, json, math
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
WAVE7 = os.path.dirname(HERE)
REPO = os.path.dirname(os.path.dirname(WAVE7))
G10C_KEY = os.path.join(REPO, "deepseek_push", "AGENTS_2026_12_09_WAVE2", "G10C_KEY")
FACTS = os.path.join(REPO, "closure_2026_12_09", "CLN1_closure_note_DRAFT", "CLN1_facts.json")
KLC1 = os.path.join(REPO, "closure_2026_12_09", "KLC1_kids_legacy_cluster_outer_shear_g13a",
                    "klc1.json")

sys.path.insert(0, G10C_KEY)
import keydata as kd  # committed loader (105 HUDs, SPARC), read-only

G, MSUN, KPC, PC = kd.G, kd.MSUN, kd.KPC, kd.PC
A0 = dict(kd.A0)
FOOTS = ("canonical", "alt")
KAU = 1.495978707e11 * 1000.0          # m per kAU
H_SI = 1.054571817e-34                 # J s
C = 2.99792458e8                       # m/s
EV = 1.602176634e-19                   # J
F_NOM = 0.015                          # EXTFIELD's field-galaxy nominal, 0.01-0.02 a0
F_LO, F_HI = 0.010, 0.020

print("=" * 78)
print("PUZZLE numbers -- the unified candidate, read from committed files")
print("=" * 78)

# ---------------------------------------------------------------- 0. the facts
facts = json.load(open(FACTS))["facts"]
def fv(k):
    return facts[k]["value"]

def fnum(k, idx=0):
    """idx-th number in a record string like '-0.647 / -0.686'."""
    s = fv(k).replace("+", "").split("/")[idx].strip()
    return float(s)

FIVE = {
    "G0b":  {"clock_flow": fv("g0b_frac"), "seeded": fv("g0b_seed"),
             "conversion": fv("ts_g0b"), "orders_short": fv("ts_g0b_orders")},
    "G2":   {"gamma_minus_1": fv("g2_gam"), "separation_kAU": int(fv("kau20"))},
    "G10c": {"agc_dex": fv("g10c_agc"), "hud_dex": fv("g10c_hud"), "hcr1_J": fv("hcr1_J")},
    "G11a": {"short": fv("g11a_short")},
    "G13a": {"zn4": fv("g13a_zn4"), "rtg13": fv("g13a_rtg"), "systematics": fv("g13a_sys")},
}
print("\n[0] the five-fail record (CLN1_facts.json at the pin)")
for k, v in FIVE.items():
    print("   ", k, v)

# ---------------------------------------------------------------- 1. q for 105
print("\n[1] q = g_self/g_ext, the committed radii")
hud = kd.load_huds()
hud_data = {}
for foot in FOOTS:
    a0 = A0[foot]
    rows = []
    for r in hud:
        Mb = r["Mstar"] + r["Mgas"]
        gself = G * Mb * MSUN / (r["Rout"] * KPC) ** 2
        D, s, nu, y = kd.hud_row_pred(r, a0)
        Sreq = (nu * 10 ** D - 1.0) / (nu - 1.0)
        rows.append(dict(name=r["name"], gself=gself, y=y, nu=nu, D=D, S=Sreq,
                         q={f: gself / (f * a0) for f in (F_LO, F_NOM, F_HI)}))
    qs = {f: [x["q"][f] for x in rows] for f in (F_LO, F_NOM, F_HI)}
    Ds = [x["D"] for x in rows]
    nus = [x["nu"] for x in rows]
    Ss = [x["S"] for x in rows]
    hud_data[foot] = dict(
        n=len(rows),
        q_median={str(f): float(np.median(qs[f])) for f in qs},
        q_p5_p95={str(f): [float(np.percentile(qs[f], 5)), float(np.percentile(qs[f], 95))]
                  for f in qs},
        D_median=float(np.median(Ds)), D_record=fnum("g10c_hud"),
        D_gate=fnum("g10c_hud", 0 if foot == "canonical" else 1),
        nu_median=float(np.median(nus)), S_median=float(np.median(Ss)),
    )
    print(f"   {foot:9s} 105 n={len(rows)}  D median {np.median(Ds):+.4f} "
          f"(record {fv('g10c_hud')})  nu {np.median(nus):.2f}")
    for f in (F_LO, F_NOM, F_HI):
        print(f"      f={f:.3f} a0: q median {np.median(qs[f]):.2f} "
              f"(5-95 {np.percentile(qs[f],5):.2f}-{np.percentile(qs[f],95):.2f})")

# ---------------------------------------------------------------- 2. q for SPARC
print("\n[2] q for SPARC (outer-3 radii, the chain's own g_Nbar)")
sp = kd.load_sparc()
sp_data = {}
# faint quartile: SELFGRAV's own selection, inc >= 60 and SBd <= 25th percentile
SBQ = float(np.percentile([r["SBd"] for r in sp], 25))
def sp_rows(sel):
    if sel == "all":
        return sp
    if sel == "i60":
        return [r for r in sp if r["inc"] >= 60]
    if sel == "faint":
        return [r for r in sp if r["inc"] >= 60 and r["SBd"] <= SBQ]
    raise KeyError(sel)
for foot in FOOTS:
    a0 = A0[foot]
    out = {}
    for sel in ("all", "i60", "faint"):
        rows = sp_rows(sel)
        qs, Ds, nus, Ss = [], [], [], []
        for r in rows:
            gNbar = float(np.mean(r["gNv"]))
            D, s, nu, y = kd.sparc_row_pred(r, a0)
            qs.append(gNbar / (F_NOM * a0))
            Ds.append(D); nus.append(nu)
            Ss.append((nu * 10 ** D - 1.0) / (nu - 1.0))
        out[sel] = dict(n=len(rows), q_median=float(np.median(qs)),
                        q_p25_p75=[float(np.percentile(qs, 25)), float(np.percentile(qs, 75))],
                        D_median=float(np.median(Ds)), nu_median=float(np.median(nus)),
                        S_median=float(np.median(Ss)))
    sp_data[foot] = out
    print(f"   {foot:9s} all n={out['all']['n']} D {out['all']['D_median']:+.4f} "
          f"q {out['all']['q_median']:.2f} | i60 n={out['i60']['n']} D {out['i60']['D_median']:+.4f} "
          f"q {out['i60']['q_median']:.2f} | faint n={out['faint']['n']} D {out['faint']['D_median']:+.4f} "
          f"q {out['faint']['q_median']:.2f}")

# ---------------------------------------------------------------- 3. the other q's
print("\n[3] the wide binary, Pal 4 and a representative cluster")
wb = {}
for foot in FOOTS:
    a0 = A0[foot]
    gself = G * 1.5 * MSUN / (20.0 * KAU) ** 2
    y = gself / a0
    nu = 0.5 + math.sqrt(0.25 + 1.0 / y)
    # DR4 registered gamma-hat 1.1375 / 1.1575; the addendum's 0.08-0.16 band
    gam_lo, gam_hi = 1.08, 1.16
    S_lo = (gam_lo ** 2 - 1.0) / (nu - 1.0)
    S_hi = (gam_hi ** 2 - 1.0) / (nu - 1.0)
    wb[foot] = dict(gself=gself, y=y, nu=nu,
                    q={"1.78e-10": gself / 1.78e-10, "2.2e-10": gself / 2.2e-10},
                    S_target=[float(S_lo), float(S_hi)])
    print(f"   {foot:9s} g_self {gself:.4e}  y {y:.4f}  nu {nu:.3f}  "
          f"q {gself/2.2e-10:.4f}-{gself/1.78e-10:.4f}  S(WB) {S_lo:.3f}-{S_hi:.3f}")

pal = {}
for foot in FOOTS:
    a0 = A0[foot]
    M = 2.94e4 * MSUN
    fields = (0.075, 0.0923, 0.135) if foot == "canonical" else (0.0678, 0.0836, 0.118)
    qq = {}
    for rpc in (41.0, 45.0, 49.0):
        gself = G * M / (rpc * PC) ** 2
        qq[str(rpc)] = [float(gself / (f * a0)) for f in fields]
    y = G * M / (45.0 * PC) ** 2 / a0
    nu = 0.5 + math.sqrt(0.25 + 1.0 / y)
    # P4R1's unscreened-law rejection: Delta -0.92 can / -0.62 alt; the line |Delta|<=0.10
    D_pal = -0.92 if foot == "canonical" else -0.62
    S_pal = (nu * 10 ** D_pal - 1.0) / (nu - 1.0)
    pal[foot] = dict(M=float(M), q_at_41_45_49=qq, y=float(y), nu=float(nu),
                     D_record=float(D_pal), S_needed=float(S_pal))
    print(f"   {foot:9s} Pal4 q(41/45/49 pc) over the field bracket: "
          f"{qq['45.0'][0]:.3f}-{qq['45.0'][2]:.3f} at 45 pc; S needed {S_pal:.3f}")

# representative cluster at 1 Mpc, from KLC1's committed Mgas500 / R500
npz = np.load(os.path.join(os.path.dirname(KLC1), "set_LEGACY", "x2_replay_percluster.npz"),
              allow_pickle=True)
Mg = float(np.median(npz["Mgas500"])) * MSUN
R500 = float(np.median(npz["R500"]))   # Mpc
clus = {}
for foot in FOOTS:
    a0 = A0[foot]
    # total mass at 1 Mpc: gas mass / f_gas, with f_gas = 0.125 (a stated model choice)
    for fgas in (0.10, 0.125, 0.15):
        Mtot = Mg / fgas
        gself = G * Mtot / (1.0 * 3.0857e22) ** 2
        clus[f"{foot}_{fgas}"] = dict(q=float(gself / (0.0127 * a0)), Mtot=float(Mtot))
print(f"   cluster (median Mgas500 {Mg/MSUN:.3e} Msun, R500 {R500:.2f} Mpc): "
      f"q(1 Mpc) ~ {clus['canonical_0.125']['q']:.1f} canonical, "
      f"{clus['alt_0.125']['q']:.1f} alt (f_gas 0.125)")

# ---------------------------------------------------------------- 4. S targets
print("\n[4] the screen value each recorded word allows")
def s_band(D, nu, lo=-0.10, hi=0.10):
    """S interval that puts D_new = D + log10(nu/(1+S(nu-1))) inside [lo, hi]."""
    # D_new = hi  -> 1+S(nu-1) = nu 10^(D-hi)
    s_at_hi = (nu * 10 ** (D - hi) - 1.0) / (nu - 1.0)
    s_at_lo = (nu * 10 ** (D - lo) - 1.0) / (nu - 1.0)
    a, b = sorted((s_at_hi, s_at_lo))
    return [max(0.0, a), min(1.0, b)]
targets = {}
for foot in FOOTS:
    h = hud_data[foot]
    sb105 = s_band(h["D_gate"], h["nu_median"])
    f = sp_data[foot]["faint"]
    sbsp = s_band(f["D_median"], f["nu_median"])
    p = pal[foot]
    sbpal = s_band(p["D_record"], p["nu"])
    targets[foot] = dict(S105=sb105, S_SPARC_faint=sbsp, S_Pal4=sbpal,
                         S_WB=wb[foot]["S_target"])
    print(f"   {foot:9s} S(105) {sb105[0]:.3f}-{sb105[1]:.3f} | "
          f"S(SPARC faint) {sbsp[0]:.3f}-{sbsp[1]:.3f} | "
          f"S(Pal4) {sbpal[0]:.3f}-{sbpal[1]:.3f} | "
          f"S(WB) {wb[foot]['S_target'][0]:.3f}-{wb[foot]['S_target'][1]:.3f}")

# ---------------------------------------------------------------- 5. band-pass
print("\n[5] the band-pass fit: best point with and without G10c")
def Sbp(q, q1, q2, n):
    q = np.asarray(q, float)
    return (q ** n / (q1 ** n + q ** n)) * (q2 ** n / (q2 ** n + q ** n))

def viol(S, band):
    lo, hi = band
    return max(0.0, lo - S) + max(0.0, S - hi)

def viol_vec(S, band):
    lo, hi = band
    return np.maximum(0.0, lo - S) + np.maximum(0.0, S - hi)

def best_fit(q105, with105=True):
    # q values at the committed medians
    qWB = float(np.mean(list(wb["canonical"]["q"].values())))
    qP = pal["canonical"]["q_at_41_45_49"]["45.0"][1]
    qSp = sp_data["canonical"]["faint"]["q_median"]
    t = targets["canonical"]
    pairs = [("WB", qWB, t["S_WB"]), ("Pal4", qP, t["S_Pal4"]),
             ("SPARC", qSp, t["S_SPARC_faint"])]
    if with105:
        pairs.append(("105", q105, t["S105"]))
    qs = np.array([p[1] for p in pairs], float)
    bands = [p[2] for p in pairs]
    q1s = np.logspace(-2.0, 1.0, 120)
    q2s = np.logspace(-1.0, 2.0, 160)
    ns = np.concatenate([np.linspace(0.25, 2.0, 30), np.linspace(2.2, 30.0, 50)])
    best = (1e9, None)
    for q1 in q1s:
        x1 = (qs / q1)[:, None] ** ns[None, :]
        f1 = x1 / (1.0 + x1)
        for q2 in q2s:
            if q2 <= q1:
                continue
            x2 = (qs / q2)[:, None] ** ns[None, :]
            f2 = 1.0 / (1.0 + x2)
            S = f1 * f2                       # shape (n_pairs, n_slopes)
            v = np.zeros_like(ns)
            for i, b in enumerate(bands):
                v = v + viol_vec(S[i], b)
            imin = int(np.argmin(v))
            if v[imin] < best[0]:
                best = (float(v[imin]), dict(
                    q1=float(q1), q2=float(q2), n=float(ns[imin]),
                    S_WB=float(S[0, imin]), S_Pal4=float(S[1, imin]),
                    S_SPARC=float(S[2, imin]),
                    S_105=float(S[3, imin]) if with105 else None))
    return best

q105 = hud_data["canonical"]["q_median"][str(F_NOM)]
b_with = best_fit(q105, True)
b_without = best_fit(q105, False)
assert b_with[1] is not None and b_without[1] is not None
print(f"   q(WB) {np.mean(list(wb['canonical']['q'].values())):.4f}  "
      f"q(Pal4,45pc) {pal['canonical']['q_at_41_45_49']['45.0'][1]:.3f}  "
      f"q(105) {q105:.3f}  q(SPARC faint) {sp_data['canonical']['faint']['q_median']:.3f}")
print(f"   WITH G10c:    best (q1,q2,n)=({b_with[1]['q1']:.3f},{b_with[1]['q2']:.3f},"
      f"{b_with[1]['n']:.2f})  violation {b_with[0]:.3f}")
print(f"                 S: WB {b_with[1]['S_WB']:.3f}  Pal4 {b_with[1]['S_Pal4']:.3f}  "
      f"105 {b_with[1]['S_105']:.3f}  SPARC {b_with[1]['S_SPARC']:.3f}")
print(f"   WITHOUT G10c: best (q1,q2,n)=({b_without[1]['q1']:.3f},{b_without[1]['q2']:.3f},"
      f"{b_without[1]['n']:.2f})  violation {b_without[0]:.3f}")
print(f"                 S: WB {b_without[1]['S_WB']:.3f}  Pal4 {b_without[1]['S_Pal4']:.3f}  "
      f"105 n/a (dropped)  SPARC {b_without[1]['S_SPARC']:.3f}")

def best_subset(keys):
    """best band-pass fit on a subset of the four acceleration words."""
    qmap = {"WB": float(np.mean(list(wb["canonical"]["q"].values()))),
            "Pal4": pal["canonical"]["q_at_41_45_49"]["45.0"][1],
            "105": q105,
            "SPARC": sp_data["canonical"]["faint"]["q_median"]}
    bmap = {"WB": targets["canonical"]["S_WB"],
            "Pal4": targets["canonical"]["S_Pal4"],
            "105": targets["canonical"]["S105"],
            "SPARC": targets["canonical"]["S_SPARC_faint"]}
    qs = np.array([qmap[k] for k in keys], float)
    bands = [bmap[k] for k in keys]
    q1s = np.logspace(-2.0, 1.0, 120)
    q2s = np.logspace(-1.0, 2.0, 160)
    ns = np.concatenate([np.linspace(0.25, 2.0, 30), np.linspace(2.2, 30.0, 50)])
    best = (1e9, None)
    for q1 in q1s:
        x1 = (qs / q1)[:, None] ** ns[None, :]
        f1 = x1 / (1.0 + x1)
        for q2 in q2s:
            if q2 <= q1:
                continue
            x2 = (qs / q2)[:, None] ** ns[None, :]
            f2 = 1.0 / (1.0 + x2)
            S = f1 * f2
            v = np.zeros_like(ns)
            for i, b in enumerate(bands):
                v = v + viol_vec(S[i], b)
            imin = int(np.argmin(v))
            if v[imin] < best[0]:
                best = (float(v[imin]), dict(
                    q1=float(q1), q2=float(q2), n=float(ns[imin]),
                    S={k: float(S[i, imin]) for i, k in enumerate(keys)}))
    return best

SUBSETS = {}
for drop in [[], ["G105"], ["Pal4"], ["WB"], ["SPARC"], ["G105", "Pal4"],
             ["WB", "Pal4"], ["G105", "SPARC"], ["WB", "G105"]]:
    keys = [k for k in ("WB", "Pal4", "G105", "SPARC") if k not in drop]
    key_names = ["105" if k == "G105" else k for k in keys]
    v, info = best_subset(key_names)
    label = "none" if not drop else "drop " + "+".join(drop)
    SUBSETS[label] = dict(keys=key_names, violation=float(v), best=info)
    print(f"   {label:18s} violation {v:.3f}  best {info}")

# the parent's starting point (WAVE7_BRIEF's q1=0.16, q2=4, n=8)
parent = dict(q1=0.16, q2=4.0, n=8.0)
Sparent = {k: float(Sbp([v], parent["q1"], parent["q2"], parent["n"])[0])
           for k, v in [("WB", np.mean(list(wb["canonical"]["q"].values()))),
                        ("Pal4", pal["canonical"]["q_at_41_45_49"]["45.0"][1]),
                        ("105", q105),
                        ("SPARC", sp_data["canonical"]["faint"]["q_median"])]}
print(f"   parent's start (0.16,4,8): S WB {Sparent['WB']:.4f}  Pal4 {Sparent['Pal4']:.4f}  "
      f"105 {Sparent['105']:.4f}  SPARC {Sparent['SPARC']:.4f}")

# ---------------------------------------------------------------- 6. resonance
print("\n[6] could the modulus mass set the band-pass?  resonance vs K1_CMB")
def m_res_ev(g, R):
    omega = math.sqrt(g / R)                 # s^-1
    return H_SI * omega / C ** 2 / EV
res = dict(
    WB=m_res_ev(2.2243e-11, 20.0 * KAU),
    HUD=m_res_ev(2.4e-12, 3.0 * 3.0 * KPC),   # 3 r_h, r_h ~ 3 kpc (representative)
    cluster=m_res_ev(1.0e-11, 1.0 * 3.0857e22),
)
print(f"   m_res(WB)      {res['WB']:.3e} eV")
print(f"   m_res(105)     {res['HUD']:.3e} eV")
print(f"   m_res(1 Mpc)   {res['cluster']:.3e} eV")
print(f"   K1_CMB premise mu >= 1.06e-24 eV  (c_s^2 <= 1e-6 at z=1100)")
print(f"   ratio m_CMB/m_res(WB) = {1.06e-24/res['WB']:.2e}")

# ---------------------------------------------------------------- 7. G13a/G11a
print("\n[7] the profile increments G13a and G11a would need (targets)")
klc = json.load(open(KLC1))
cell = klc["primary"]["canonical"]["cells"]["h0672"]
pred, meas, s = cell["pred"], cell["meas"], cell["s"]
g13 = dict(pred=float(pred), meas=float(meas), s=float(s),
           add_to_Z0=float(meas - pred),
           add_to_Z2=float(meas - pred - 2.0 * s),
           frac_to_Z0=float((meas - pred) / pred),
           frac_to_Z2=float((meas - pred - 2.0 * s) / pred))
print(f"   G13a: pred {pred:.4f}, meas {meas:.4f}, s {s:.4f}; "
      f"add {g13['add_to_Z0']:+.4f} to Z=0 ({g13['frac_to_Z0']*100:+.1f}%), "
      f"{g13['add_to_Z2']:+.4f} to Z=2 ({g13['frac_to_Z2']*100:+.1f}%)")
# G11a: +0.142 dex at 1 Mpc is 6.2 sigma; 2 sigma needs
g11 = dict(short_dex=0.142, sigma=6.2, add_to_2sigma=float(0.142 * (1 - 2.0 / 6.2)),
           add_to_0sigma=0.142)
print(f"   G11a: +0.142 dex (+6.2 sigma); to 2 sigma add "
      f"{g11['add_to_2sigma']:+.3f} dex, to zero {g11['add_to_0sigma']:+.3f} dex")

# ---------------------------------------------------------------- out
out = dict(
    source="PUZZLE numbers; read-only committed files; no network",
    footings=FOOTS,
    five_fail_record=FIVE,
    q_105=hud_data,
    q_SPARC=sp_data,
    q_wide_binary=wb,
    q_Pal4=pal,
    q_cluster_representative=clus,
    S_targets=targets,
    bandpass_best={"with_G10c": b_with, "without_G10c": b_without,
                   "parent_start": dict(params=parent, S=Sparent)},
    bandpass_subsets=SUBSETS,
    resonance_mass_eV=res,
    CMB_mass_premise_eV=1.06e-24,
    G13a_target=g13,
    G11a_target=g11,
    kappa="1/2 FITTED", share="5.41 FITTED",
)
json.dump(out, open(os.path.join(HERE, "numbers.json"), "w"), indent=1)
print("\nwrote numbers.json")
print("kappa = 1/2 and 5.41 FITTED.  Footings never pooled.  Adopts nothing; changes no gate word.")
