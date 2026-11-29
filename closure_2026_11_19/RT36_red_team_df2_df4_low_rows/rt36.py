#!/usr/bin/env python3
"""RT36 (criteria FROZEN_CRITERIA.md, written before this script): red team of the data behind scorecard row 36.

    python3 -I rt36.py   -> rt36.out, rt36.json

Post hoc red-team readings, not grades of form B. The law and estimator are re-implemented from RB2's df_E
(closure_2026_11_09/RB2_form_b_hosted_rows/rb2.py): Plummer, r_1/2 = (4/3) R_e, sigma^2 = r_1/2 g(r_1/2-ish) / 3,
g = nu(gN/a0) gN with nu(y) = 1/2 + sqrt(1/4 + 1/y).  Literature inputs are PROVISIONAL web look-ups (sources in RESULT.md).
kappa = 1/2 FITTED; not theory closed. Cold dark energy is a gravitating field component, never a particle."""
import json, math, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE))
OUT = []
def P(s=""):
    print(s); OUT.append(str(s))
G, MSUN, KPC = 6.674e-11, 1.989e30, 3.0857e19
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
LN10 = math.log(10)
REV = 1.30477

def nu(y): return 0.5 + np.sqrt(0.25 + 1.0 / np.asarray(y, float))
def gl(y): y = np.asarray(y, float); return 0.5 * y + np.sqrt(0.25 * y * y + y)
def gNp(r, y): return y * r / (1.0 + r * r) ** 1.5

def solve_rJ(h, K, lo=-12.0, hi=12.0, it=90):
    for _ in range(it):
        mid = 0.5 * (lo + hi)
        if h(10 ** mid) > K: lo = mid
        else: hi = mid
    return 10 ** (0.5 * (lo + hi))

def gB(r, y, rJ):
    """RB2's form-B field: isolated law inside r_J, baryons + phantom kept inside r_J outside it (a0 = 1, aP = 1)."""
    if not np.isfinite(rJ) or rJ >= r: return float(gl(gNp(r, y)))
    return float(gNp(r, y) + (gl(gNp(rJ, y)) - gNp(rJ, y)) * rJ ** 2 / r ** 2)

def sig_pred(Ms, Re_kpc, a0, mode="iso", rJ_over_aP=np.inf, e_act=0.0):
    """predicted sigma (km/s). mode iso / B (cut at r_J) / N (Newton) / efe (1D external-field approx, actual field e_act a0)."""
    r12 = (4.0 / 3.0) * Re_kpc * KPC; aP = r12 / REV
    y = G * Ms * MSUN / (aP ** 2 * a0)
    gn = float(gNp(REV, y))
    if mode == "iso": g = float(gl(gn))
    elif mode == "N": g = gn
    elif mode == "B": g = gB(REV, y, rJ_over_aP)
    elif mode == "efe":
        if e_act <= 0: g = float(gl(gn))
        else:
            eN = solve_e_N(e_act)
            g = float(nu(gn + eN) * (gn + eN) - nu(eN) * eN)
    return math.sqrt(r12 * g * a0 / 3.0) / 1e3, y

def solve_e_N(e_act):
    """actual-field reading (EFC1 / owner 11-12): e_N solves nu(e_N) e_N = e_act."""
    lo, hi = -14.0, 4.0
    for _ in range(100):
        m = 0.5 * (lo + hi)
        if float(gl(10 ** m)) < e_act: lo = m
        else: hi = m
    return 10 ** (0.5 * (lo + hi))

def resid(sobs, ep, em, sp):
    """residual in dex in g (2 log10 sigma_obs/sigma_pred) and its 1-sigma (the side toward the prediction)."""
    R = 2 * math.log10(sobs / sp); e = ep if sobs < sp else em
    return R, 2 * e / sobs / LN10

# ------------------------------------------------------------------ objects (baseline = RB2 / RB2R inputs)
OBJ = {
 "DF2": dict(Ms=2.0e8, Re=2.0, D=20.0, sig=(8.5, 2.3, 3.1), ups0=2.0),
 "DF4": dict(Ms=1.5e8, Re=1.6, D=20.0, sig=(6.3, 2.5, 1.6), ups0=2.0),
 # LVD rows: NGC 147 rhalf 6.7' e 0.46 at m-M 24.33; logMs 8.86 (Upsilon_V 2); sigma 16 +- 1 (McConnachie 2012 / Geha 2010)
 "NGC 147": dict(Ms=10 ** 8.86, Re=6.7 * math.sqrt(1 - 0.46) / 60 * math.pi / 180 * 10 ** (24.33 / 5 + 1) / 1e3, D=None, sig=(16.0, 2.0, 2.0), ups0=2.0),  # error widened to RB2R s = 0.109 dex (distance, radius MC)
 # IC 1613 rhalf 7.57' e 0.20 at m-M 24.32; logMs 8.28; sigma 10.8 +1.0 -0.9 (Kirby 2014); HI flux 484 Jy km/s
 "IC 1613": dict(Ms=10 ** 8.28, Re=7.57 * math.sqrt(1 - 0.20) / 60 * math.pi / 180 * 10 ** (24.32 / 5 + 1) / 1e3, D=None, sig=(10.8, 1.4, 1.4), ups0=2.0),  # error widened to RB2R s = 0.113 dex
}
D_IC = 10 ** (24.32 / 5 + 1) / 1e6   # Mpc
MHI_IC = 2.356e5 * D_IC ** 2 * 484.0
MGAS_IC = 1.33 * MHI_IC

def row(name, a0, sig=None, D=None, ups=None, gas=0.0, vrot2=0.0, sp_override=None):
    o = OBJ[name]; s, ep, em = sig or o["sig"]
    Ms, Re = o["Ms"], o["Re"]
    if D is not None: Ms *= (D / o["D"]) ** 2; Re *= D / o["D"]
    if ups is not None: Ms *= ups / o["ups0"]
    Ms += gas
    seff = math.sqrt(s * s + vrot2); f = seff / s
    sp, y = sig_pred(Ms, Re, a0) if sp_override is None else (sp_override, None)
    R, e = resid(seff, ep * f, em * f, sp)
    return dict(R=R, s=e, R2s=R + 2 * e, sp=sp, y=y)

RES = {"criteria": "FROZEN_CRITERIA.md", "footings": {}}
for foot, a0 in A0.items():
    P(f"\n================ [{foot}] a0 {a0:.4e}")
    F = {}
    for nm in OBJ:
        b = row(nm, a0)
        P(f"\n--- {nm}: baseline residual {b['R']:+.3f} dex (s {b['s']:.3f}; R+2s {b['R2s']:+.3f}); sigma_pred {b['sp']:.2f} km/s; y(r_1/2) {b['y']:.4f}")
        eff = {}
        def add(key, label, r, kind):
            eff[key] = dict(label=label, R=r["R"], s=r["s"], R2s=r["R2s"], delta=r["R"] - b["R"], kind=kind)
            P(f"   {key:28s} {kind:8s} delta {r['R'] - b['R']:+.3f}  -> R {r['R']:+.3f}, R+2s {r['R2s']:+.3f}   [{label}]")
        if nm == "DF2":
            add("E1_MUSE_stars", "Emsellem 2019 MUSE stars 10.8 +3.2 -4.0", row(nm, a0, sig=(10.8, 3.2, 4.0)), "alt")
            add("E1_GC_PN_2019", "Emsellem 2019 GCs+PNe 10.6 +3.9 -2.3", row(nm, a0, sig=(10.6, 3.9, 2.3)), "alt")
            add("E1_KCWI_stars", "Danieli 2019 KCWI stars 8.4 +- 2.1", row(nm, a0, sig=(8.4, 2.1, 2.1)), "alt")
            add("E1_F25_16GC", "Fahrion 2025 16 GCs 14.86 +3.89 -2.83", row(nm, a0, sig=(14.86, 3.89, 2.83)), "edge")
            add("E1_F25_15GC", "Fahrion 2025 15 GCs (one interloper) 8.63 +2.88 -2.14", row(nm, a0, sig=(8.63, 2.88, 2.14)), "alt")
            add("E3_TRGB_21.7", "TRGB 21.7 Mpc (Shen 2021 corrected in Shen 2023)", row(nm, a0, D=21.7), "central")
            add("E3_TRGB_lo_20.5", "TRGB -1 sigma 20.5 Mpc", row(nm, a0, D=20.5), "edge")
            add("E3_13Mpc", "Trujillo 2019 13 Mpc (excluded by TRGB)", row(nm, a0, D=13.0), "excluded")
            add("E3_16.2_dyn", "Fahrion 2025 16.2 Mpc (from GC dynamics; circular)", row(nm, a0, D=16.2), "circular")
            add("E4_ups1.8", "Upsilon_V 1.8 (old metal-poor SSP)", row(nm, a0, ups=1.8), "central")
            add("E4_ups1.2", "Upsilon_V 1.2", row(nm, a0, ups=1.2), "edge")
            add("E5_vrot5", "stellar rotation 5 km/s, sigma_eff^2 = sigma^2 + v^2", row(nm, a0, vrot2=25.0), "edge")
        if nm == "DF4":
            add("E1_KCWI_stars", "Shen 2023 KCWI stars 8.0 +2.3 -1.9", row(nm, a0, sig=(8.0, 2.3, 1.9)), "alt")
            add("E1_GC7", "van Dokkum 2019 7 GCs 4.2 +4.4 -2.2", row(nm, a0, sig=(4.2, 4.4, 2.2)), "alt")
            add("E3_TRGB_hi_21.6", "TRGB 20.0 +- 1.6 (Danieli 2020): +1 sigma", row(nm, a0, D=21.6), "edge")
            add("E3_TRGB_lo_18.4", "TRGB -1 sigma 18.4 Mpc", row(nm, a0, D=18.4), "edge")
            add("E3_13.5Mpc", "13.5 Mpc (excluded by TRGB)", row(nm, a0, D=13.5), "excluded")
            add("E4_ups1.8", "Upsilon_V 1.8", row(nm, a0, ups=1.8), "central")
            add("E4_ups1.2", "Upsilon_V 1.2", row(nm, a0, ups=1.2), "edge")
        if nm == "NGC 147":
            for k, f_, lab, kind in ((0.5, 0.6, "central", "central"), (1.0, 1.0, "edge", "edge"), (1/3, 0.4, "low", "low")):
                v = 17.0 * f_
                add(f"E5_rot_{lab}", f"Geha 2010 v_max 17: sigma_eff^2 = 16^2 + {k:.2f} ({v:.1f})^2", row(nm, a0, vrot2=k * v * v), kind)
            add("E4_ups1.8", "Upsilon_V 1.8", row(nm, a0, ups=1.8), "central")
            add("E4_ups1.2", "Upsilon_V 1.2", row(nm, a0, ups=1.2), "edge")
            add("C_central", "rotation central + Upsilon 1.8", row(nm, a0, ups=1.8, vrot2=0.5 * (0.6 * 17) ** 2), "combo-c")
            add("C_max", "rotation edge + Upsilon 1.2", row(nm, a0, ups=1.2, vrot2=17.0 ** 2), "combo-max")
        if nm == "IC 1613":
            s0 = 10.8
            add("E4_ups0.8", "Upsilon_V 0.8 (star-forming dIrr)", row(nm, a0, ups=0.8), "central")
            add("E4_ups0.5", "Upsilon_V 0.5", row(nm, a0, ups=0.5), "edge")
            add("E4_gas_0.35", f"gas inside r_1/2: 0.35 x {MGAS_IC:.2e}", row(nm, a0, gas=0.35 * MGAS_IC), "central")
            add("E5_rot_c", "Wheeler 2017 v/sigma 0.48, sigma_eff^2 = sigma^2 + v^2/2", row(nm, a0, vrot2=0.5 * (0.48 * s0) ** 2), "central")
            add("E5_rot_e", "v/sigma 0.87, sigma_eff^2 = sigma^2 + v^2", row(nm, a0, vrot2=(0.87 * s0) ** 2), "edge")
            add("C_central", "Upsilon 0.8 + gas 0.35 + rotation central", row(nm, a0, ups=0.8, gas=0.35 * MGAS_IC, vrot2=0.5 * (0.48 * s0) ** 2), "combo-c")
            add("C_max", "Upsilon 0.5 + gas 0.15 + rotation edge", row(nm, a0, ups=0.5, gas=0.15 * MGAS_IC, vrot2=(0.87 * s0) ** 2), "combo-max")
        F[nm] = dict(baseline=b, effects=eff)

    # ---------------- DF2 / DF4 combos, tracer radius and small-N
    o2 = OBJ["DF2"]
    Mb = o2["Ms"] * (21.7 / 20) ** 2 * 1.8 / 2
    Vf = (G * Mb * MSUN * a0) ** 0.25 / 1e3
    P(f"\n--- DF2 tracer radius (E6): deep-regime tracer sigma = V_f / sqrt(gamma), V_f {Vf:.1f} km/s (21.7 Mpc, Upsilon 1.8)")
    e6 = {}
    for gam in (3.0, 3.5, 4.0, 5.0):
        st = Vf / math.sqrt(gam); sp_est = row("DF2", a0, D=21.7, ups=1.8)["sp"]
        e6[gam] = 2 * math.log10(sp_est / st)
        P(f"   gamma {gam}: law tracer sigma {st:.2f} vs Plummer estimator {sp_est:.2f}: delta {e6[gam]:+.3f} dex")
    F["DF2"]["E6"] = e6
    c2c = row("DF2", a0, sig=(10.8, 3.2, 4.0), D=21.7, ups=1.8)
    c2m = row("DF2", a0, sig=(14.86, 3.89, 2.83), D=20.5, ups=1.2, vrot2=25.0)
    c2m_tr = dict(c2m); c2m_tr["R"] += e6[5.0]; c2m_tr["R2s"] += e6[5.0]
    P(f"   DF2 central combo (MUSE stars 10.8, TRGB 21.7, Upsilon 1.8): R {c2c['R']:+.3f}, R+2s {c2c['R2s']:+.3f}; closes {(c2c['R'] - F['DF2']['baseline']['R']) / -F['DF2']['baseline']['R']:.2f} of gap")
    P(f"   DF2 max combo (16 GCs 14.86, 20.5 Mpc, Upsilon 1.2, rotation 5): R {c2m['R']:+.3f}, R+2s {c2m['R2s']:+.3f}; + tracer gamma 5: R {c2m_tr['R']:+.3f}, R+2s {c2m_tr['R2s']:+.3f}")
    c4c = row("DF4", a0, ups=1.8)
    c4m = row("DF4", a0, sig=(8.0, 2.3, 1.9), D=18.4, ups=1.2)
    P(f"   DF4 central combo (fiducial 6.3, 20 Mpc, Upsilon 1.8): R {c4c['R']:+.3f}, R+2s {c4c['R2s']:+.3f}; closes {(c4c['R'] - F['DF4']['baseline']['R']) / -F['DF4']['baseline']['R']:.2f} of gap")
    P(f"   DF4 max combo (stars only 8.0, 18.4 Mpc, Upsilon 1.2): R {c4m['R']:+.3f}, R+2s {c4m['R2s']:+.3f}")
    F["DF2"]["combo_central"] = c2c; F["DF2"]["combo_max"] = c2m; F["DF2"]["combo_max_tracer5"] = c2m_tr
    F["DF4"]["combo_central"] = c4c; F["DF4"]["combo_max"] = c4m

    # small-N: ML dispersion of N tracers with the law's sigma as truth
    rng = np.random.default_rng(20261119)
    smallN = {}
    for nm, N, errs, sobs in (("DF2", 10, np.array([3, 4, 5, 5, 6, 6, 7, 8, 9, 10.0]), 8.5),
                              ("DF4", 7, np.array([4, 5, 6, 7, 8, 9, 10.0]), 4.2)):
        strue = F[nm]["baseline"]["sp"]; grid = np.linspace(0.01, 60, 1200); nmc = 20000
        v = rng.standard_normal((nmc, N)) * np.sqrt(strue ** 2 + errs ** 2)
        v = v - v.mean(1, keepdims=True)
        tot = grid[:, None, None] ** 2 + errs[None, None, :] ** 2
        # profile-free ML (mean removed): maximise sum log N(v | 0, sqrt(s^2+e^2)) over the grid, in chunks
        ml = np.empty(nmc)
        for i0 in range(0, nmc, 2000):
            vv = v[i0:i0 + 2000][None, :, :]
            ll = -0.5 * np.sum(vv ** 2 / tot + np.log(tot), axis=2)
            ml[i0:i0 + 2000] = grid[np.argmax(ll, axis=0)]
        p = float(np.mean(ml <= sobs)); med = float(np.median(ml))
        # same-machinery bias at a truth equal to the observed value
        v2 = rng.standard_normal((nmc, N)) * np.sqrt(sobs ** 2 + errs ** 2); v2 -= v2.mean(1, keepdims=True)
        ml2 = np.empty(nmc)
        for i0 in range(0, nmc, 2000):
            vv = v2[i0:i0 + 2000][None, :, :]
            ll = -0.5 * np.sum(vv ** 2 / tot + np.log(tot), axis=2)
            ml2[i0:i0 + 2000] = grid[np.argmax(ll, axis=0)]
        bias = 2 * math.log10(float(np.median(ml2)) / sobs)
        smallN[nm] = dict(N=N, sigma_true_law=strue, P_ml_le_obs=p, median_ml=med, median_bias_dex_at_obs=bias)
        P(f"   small-N {nm}: N {N}, truth = law {strue:.2f} km/s: P(ML sigma <= {sobs}) = {p:.4f}; median ML {med:.2f}; "
          f"median bias at truth {sobs}: {bias:+.3f} dex")
    RES.setdefault("smallN", {})[foot] = smallN

    # ---------------- tides: host distance needed for r_J = r_1/2 (and the remnant's prediction)
    P("\n--- tides (form B, k = 3): 3D host distance at which r_J = r_1/2 and 0.5 r_1/2; remnant residuals")
    tid = {}
    hosts = {"DF2": [("NGC 1052", 1e11, 79.3)],
             "DF4": [("NGC 1052", 1e11, 165.3), ("NGC 1035 (0.5e10)", 0.5e10, None), ("NGC 1035 (1e10)", 1e10, None), ("NGC 1035 (3e10)", 3e10, None)]}
    ra4, de4, ra35, de35 = map(math.radians, (39.8128, -8.1160, 39.8713, -8.1328))
    cc = math.sin(de4) * math.sin(de35) + math.cos(de4) * math.cos(de35) * math.cos(ra4 - ra35)
    d1035 = 20000 * math.acos(min(1, cc))
    for nm in ("DF2", "DF4"):
        o = OBJ[nm]; r12 = (4 / 3) * o["Re"] * KPC; aP = r12 / REV
        y = G * o["Ms"] * MSUN / (aP ** 2 * a0)
        for hn, Mh, dproj in hosts[nm]:
            dproj = dproj or d1035
            def rJ_at(dk):
                d = dk * KPC; gh = float(gl(G * Mh * MSUN / d ** 2 / a0)); K = 3 * gh / d * aP
                return solve_rJ(lambda r: float(gl(gNp(r, y))) / r, K) / REV
            out = dict(d_proj=dproj, rJ_over_r12_at_dproj=rJ_at(dproj))
            for tgt in (1.0, 0.5):
                lo, hi = math.log10(0.5), math.log10(2000)
                for _ in range(80):
                    m = 0.5 * (lo + hi)
                    if rJ_at(10 ** m) > tgt: hi = m
                    else: lo = m
                out[f"d_for_rJ_{tgt}"] = 10 ** hi
            for f_ in (1.0, 0.5, 0.25):
                spB, _ = sig_pred(o["Ms"], o["Re"], a0, mode="B", rJ_over_aP=f_ * REV)
                rr = resid(*o["sig"], spB); out[f"remnant_R_rJ_{f_}r12"] = rr
            spN, _ = sig_pred(o["Ms"], o["Re"], a0, mode="N"); out["newton_R"] = resid(*o["sig"], spN)
            tid[f"{nm} / {hn}"] = out
            P(f"   {nm} / {hn}: d_proj {dproj:.1f} kpc, r_J/r12 there {out['rJ_over_r12_at_dproj']:.2f}; r_J = r12 needs d <= {out['d_for_rJ_1.0']:.1f} kpc, "
              f"0.5 r12 needs d <= {out['d_for_rJ_0.5']:.1f}; remnant R (r_J = r12 / 0.5 / 0.25): "
              + " / ".join(f"{out[f'remnant_R_rJ_{f_}r12'][0]:+.3f}" for f_ in (1.0, 0.5, 0.25)) + f"; Newton {out['newton_R'][0]:+.3f} (s {out['newton_R'][1]:.3f})")
    RES.setdefault("tides", {})[foot] = tid

    # ---------------- external field: what each row-36 object needs vs what row 35 sees
    P("\n--- external field (1D approximation, actual-field reading): field needed to bring R + 2s to 0")
    need = {}
    for nm in OBJ:
        o = OBJ[nm]; s, ep, em = o["sig"]
        def R2s_at(e):
            sp, _ = sig_pred(o["Ms"], o["Re"], a0, mode="efe", e_act=e); r = resid(s, ep, em, sp); return r[0] + 2 * r[1]
        if R2s_at(1e3) < 0: ne = float("inf")
        else:
            lo, hi = -6.0, 3.0
            for _ in range(80):
                m = 0.5 * (lo + hi)
                if R2s_at(10 ** m) >= 0: hi = m
                else: lo = m
            ne = 10 ** hi
        need[nm] = ne
    # fields present
    def law_field(Mh, dk):  # actual field of a host of baryons Mh at dk kpc, a0 units
        return float(gl(G * Mh * MSUN / (dk * KPC) ** 2 / a0))
    have = {"DF2": law_field(1e11, 79.3), "DF4": max(law_field(1e11, 165.3), law_field(1e10, d1035)),
            "NGC 147": (230e3) ** 2 / (100.4 * KPC) / a0, "IC 1613": (230e3) ** 2 / (510.7 * KPC) / a0 + 0.02}
    for nm in OBJ:
        o = OBJ[nm]; sp, y = sig_pred(o["Ms"], o["Re"], a0); gint = float(gl(gNp(REV, y)))
        need[nm] = dict(e_needed=need[nm], e_have_max=have[nm], g_int=gint)
        P(f"   {nm}: needs e_act >= {need[nm]['e_needed']:.3g} a0; present at projected distance <= {have[nm]:.3g} a0; g_int {gint:.3f} a0; "
          f"e/g_int needed {need[nm]['e_needed'] / gint:.3g}")
    sp2, _ = sig_pred(OBJ["DF2"]["Ms"], OBJ["DF2"]["Re"], a0, mode="efe", e_act=have["DF2"])
    sp4, _ = sig_pred(OBJ["DF4"]["Ms"], OBJ["DF4"]["Re"], a0, mode="efe", e_act=have["DF4"])
    P(f"   EFE at the fields present: DF2 sigma_pred {sp2:.2f} (R {resid(*OBJ['DF2']['sig'], sp2)[0]:+.3f}); DF4 {sp4:.2f} (R {resid(*OBJ['DF4']['sig'], sp4)[0]:+.3f})")
    RES.setdefault("efe_need", {})[foot] = need

    # row 35 (and other) classes from RB2's per-system table: their fields and internal fields
    rb2 = json.load(open(os.path.join(REPO, "closure_2026_11_09", "RB2_form_b_hosted_rows", "rb2.json")))
    per = rb2["footings"][foot]["per_system"]
    tab = {}
    for r in per:
        cls = r["cls"]
        if cls not in ("MW ultra-faint", "bright M31", "MW classical", "M31 dE", "LG field"): continue
        Ms = 10 ** r["logMstar"]; Re = r["rh_pc"] / 1e3
        sp, y = sig_pred(Ms, Re, a0); gint = float(gl(gNp(REV, y)))
        vc = 200e3 if r["host"] == "MW" else 230e3
        gext = (vc ** 2 / (r["d_kpc"] * KPC) / a0) if r["host"] in ("MW", "M31") else 0.02
        tab.setdefault(cls, []).append(dict(name=r["name"], gext=gext, gint=gint, ratio=gext / gint, D=r["Delta"]["iso"]))
    P("\n--- separation test: e_ext, g_int and e_ext/g_int (a0 units, current distance) by class")
    sep = {}
    r36 = {nm: dict(gext=have[nm], gint=need[nm]["g_int"], ratio=have[nm] / need[nm]["g_int"]) for nm in OBJ}
    for var in ("gext", "gint", "ratio"):
        vals36 = [r36[n][var] for n in r36]
        for cls in ("MW ultra-faint", "bright M31"):
            v = [t[var] for t in tab[cls]]
            q = np.percentile(v, [0, 16, 50, 84, 100])
            n_between = sum(min(vals36) <= x <= max(vals36) for x in v)
            sep[f"{var}|{cls}"] = dict(range36=[min(vals36), max(vals36)], cls_pct=q.tolist(), n_cls_inside_36_range=n_between, n_cls=len(v))
            P(f"   {var:6s} row 36 range [{min(vals36):.3g}, {max(vals36):.3g}] | {cls}: min {q[0]:.3g}, p16 {q[1]:.3g}, median {q[2]:.3g}, p84 {q[3]:.3g}, max {q[4]:.3g}; "
              f"{n_between} of {len(v)} inside row 36's range")
    # one-sided rules: field on when var > t (or < t): count misclassified
    P("   best single-threshold rule per variable (on = row 36 all on, row 35 all off); misclassified row-35 rows:")
    allr35 = tab["MW ultra-faint"] + tab["bright M31"]
    for var in ("gext", "gint", "ratio"):
        v36 = [r36[n][var] for n in r36]; v35 = [t[var] for t in allr35]
        mis_hi = sum(x >= min(v36) for x in v35)   # rule: on when var >= min(row 36)
        mis_lo = sum(x <= max(v36) for x in v35)   # rule: on when var <= max(row 36)
        sep[f"rule|{var}"] = dict(on_if_ge_min36_mis=mis_hi, on_if_le_max36_mis=mis_lo, n35=len(v35))
        P(f"     {var}: 'on if >= {min(v36):.3g}' turns on {mis_hi} of {len(v35)} row-35 rows; 'on if <= {max(v36):.3g}' turns on {mis_lo} of {len(v35)}")
    # the M31 split: NGC 147 (low) vs bright M31 (high) under the same host
    P(f"   same host M31: NGC 147 R {F['NGC 147']['baseline']['R']:+.3f} vs bright M31 median Delta_iso {np.median([t['D'] for t in tab['bright M31']]) / LN10 if False else np.median([t['D'] for t in tab['bright M31']]):+.3f}")
    RES.setdefault("separation", {})[foot] = sep
    RES["footings"][foot] = F

json.dump(RES, open(os.path.join(HERE, "rt36.json"), "w"), indent=1, default=lambda x: float(x) if isinstance(x, (np.floating,)) else str(x))
open(os.path.join(HERE, "rt36.out"), "w").write("\n".join(OUT) + "\n")
