#!/usr/bin/env python3
"""DR4EA1 power (DRAFT, NOT IN FORCE). Numpy only (plus the frozen pipeline imported read-only for its DR4 error table, its
mass-magnitude relation and its declared boost shape, exactly as DR4CS1's cs1_power.py does). Fixed seeds. No network.
Reads ONLY the 250 pc catalogue's non-velocity columns (sep_kAU, M1_msun, M2_msun, d_pc); v_perp_kms is never read.
  python3 -I -B ea1_power.py      (writes ea1_power.out / ea1_power.json beside this file)

What it does, per catalogue star (R replicas):
 1. Draws an inner companion from a stated literature distribution (PROVISIONAL, from memory; see COMP below), keeping only
    companions with a < 0.2 x the pair's projected separation (hierarchical stability, rough).
 2. Simulates its 66-month epoch astrometry (ea1_engine.py), giving the bias of the 5-parameter proper motion, RUWE, and the
    detector statistics D1-D3; and the mass the photometry would assign (combined light) against the true mass.
 3. Applies the registered cuts as best they can be modelled (RUWE < 1.4, ipd_frac_multi_peak <= 2, cut 12 multiple-star
    tables, cut 13 30 kAU neighbour search) and then the proposed detector at several false-alarm rates (field-calibrated).
 4. Builds each pair's observed scaled velocity vtilde = |v_Newton,true + dv1 - dv2| / v_circ(estimated masses), and the
    companion-induced r_b (DP8's statistic: median ratio - 1 in the seven separation bins, n-weighted mean) and a gamma proxy.
 5. Scales the statistical errors exactly as cs1_power.py (sigma_fit 0.0475 at 2,476 low-acceleration pairs; weighted r_b error
    0.0092 at 7,416 pairs) and prints separations Newton vs 1.10 and vs 1.137, with and without the residual-companion term.
"""
import json, math, os, socket, sys
sys.dont_write_bytecode = True
import numpy as np
np.seterr(all="ignore")


def _no_net(*a, **k):
    raise RuntimeError("network access forbidden (DR4EA1)")


socket.socket.connect = socket.socket.connect_ex = socket.create_connection = socket.getaddrinfo = _no_net
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE); import ea1_engine as E; sys.path.pop(0)
sys.path.insert(0, os.path.join(REPO, "prep_2026/gaia_dr4_prep")); import wide_binary_pipeline as wbp; sys.path.pop(0)
CAT = os.path.join(REPO, "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/wide_binaries_dr4.csv")
OUT = []


def P(s=""):
    print(s, flush=True); OUT.append(s)


# ------------------------------------------------------------------ stated inputs (all PROVISIONAL literature values, from memory)
COMP = dict(
    mf_lo=(0.40, 0.27),     # multiplicity fraction at 0.40 Msun: M dwarfs, Winters et al. 2019 (26.8 +- 1.4 %)
    mf_hi=(1.00, 0.46),     # at 1.0 Msun: solar-type, Raghavan et al. 2010 (44-46 %); linear in mass between, clipped
    fgk_logP=(5.03, 2.28),  # Raghavan et al. 2010: log10 P[d] normal, mean 5.03, sigma 2.28 (M1 >= 0.6)
    m_loga=(1.0, 1.2),      # M dwarfs: log10 a[AU] normal, mean 1.0, sigma 1.2 (Janson et al. 2012; Winters et al. 2019; M1 < 0.6)
    q=(0.05, 1.0),          # mass ratio flat (Raghavan et al. 2010: roughly flat above q 0.2; extended to brown dwarfs)
    e_max=0.8,              # e uniform 0-0.8 for P > 12 d, circular below (Raghavan et al. 2010: roughly flat)
    a_stab=0.2,             # inner a < 0.2 x projected outer separation (hierarchical stability, rough)
)
CUTS = dict(ipd=(0.15, 1.2, 4.0),          # ipd_frac_multi_peak > 2 if 0.15 <= rho <= 1.2 arcsec and Delta G <= 4 (PROVISIONAL)
            resolved=((0.7, 3.0), (1.5, 6.0), (3.0, 99.0)),   # cut 13: resolved if rho >= x and Delta G <= y, and G2 < 20
            nss_acc=30.0,                   # cut 12 acceleration / jerk: D1 or D2 > 30 (about 5 sigma, 2 dof)
            nss_orb_sig=10.0,               # cut 12 orbit: D3 > nu + 10 sqrt(2 nu) and P < 1.5 T
            sb1=(12.0, 3.0, 3.0))           # cut 12 spectroscopic: G < 12, P < 3 yr, K1 > 3 km/s
FARS = (0.003, 0.01, 0.03, 0.10)
FAR_PRIMARY = 0.03
R = 8
EDGES = [2, 3, 5, 7, 10, 15, 20, 30]

# ------------------------------------------------------------------ catalogue (non-velocity columns only)
cat = np.genfromtxt(CAT, delimiter=",", names=True, usecols=(0, 2, 3, 4))
assert "v_perp_kms" not in cat.dtype.names
NP = len(cat)
P(f"DR4EA1 power (DRAFT, NOT IN FORCE). Catalogue {os.path.relpath(CAT, REPO)}: {NP} pairs; columns read {cat.dtype.names}")
s_kau = cat["sep_kAU"]; M1c, M2c, dc = cat["M1_msun"], cat["M2_msun"], cat["d_pc"]
gN = wbp.G * (M1c + M2c) * wbp.MSUN / (s_kau * 1e3 * wbp.AU) ** 2
lowacc = gN / wbp.A0_CAN < 2.37            # DR4BT1's lowest-acceleration third edge (canonical)
P(f"low-acceleration pairs (gN < 2.37 a0, canonical): {lowacc.sum()} (registered anchor 2,476)")

mgrid = np.logspace(np.log10(0.08), np.log10(5.0), 3000)


def LG(m):
    m = np.asarray(m, float)
    return np.where(m >= 0.08, 10 ** (-0.4 * wbp.MG_of_mass(np.maximum(m, 0.08))), 0.0)


Lgrid = LG(mgrid)
o = np.argsort(Lgrid)


def mass_of_L(L):
    return np.interp(L, Lgrid[o], mgrid[o])


def sig_mu(G):
    return wbp.sigma_pm(G, True) * E.FAC_REAL * E.FAC_INFL


pat = E.make_patterns(256, seed=20261203)


def draw_companions(M1, smax_au, rng, scale):
    n = len(M1)
    mf = np.clip(np.interp(M1, [COMP["mf_lo"][0], COMP["mf_hi"][0]], [COMP["mf_lo"][1], COMP["mf_hi"][1]]) * scale, 0, 1)
    has = rng.uniform(0, 1, n) < mf
    q = rng.uniform(*COMP["q"], n); m2 = q * M1
    fgk = M1 >= 0.6
    logP = rng.normal(*COMP["fgk_logP"], n)
    a_fgk = ((10 ** logP / 365.25) ** 2 * (M1 + m2)) ** (1 / 3)
    a_m = 10 ** rng.normal(*COMP["m_loga"], n)
    a = np.where(fgk, a_fgk, a_m)
    Pyr = np.sqrt(a ** 3 / (M1 + m2))
    has &= (Pyr * 365.25 > 1.0) & (a < COMP["a_stab"] * smax_au)
    e = np.where(Pyr * 365.25 > 12, rng.uniform(0, COMP["e_max"], n), 0.0)
    return dict(has=has, m2=m2, a=a, P=Pyr, e=e, inc=np.arccos(rng.uniform(-1, 1, n)), Om=rng.uniform(0, 2 * np.pi, n),
                om=rng.uniform(0, 2 * np.pi, n), M0=rng.uniform(0, 2 * np.pi, n))


def simulate_stars(M1, d, s_au, rng, scale, field=False):
    """per-star companions, epoch statistics, registered single-star cuts and mass estimate."""
    n = len(M1)
    G1 = wbp.MG_of_mass(M1) + 5 * np.log10(d / 10)
    c = draw_companions(M1, s_au, rng, scale)
    h = c["has"]
    L1 = LG(M1); L2 = np.where(h, LG(c["m2"]), 0.0)
    B = c["m2"] / (M1 + c["m2"]); beta = np.where(h, L2 / (L1 + L2), 0.0)
    idx = rng.integers(0, 256, n)
    st = {k: np.zeros(n) for k in ("dmu_x", "dmu_y", "lam1", "lam2", "lam3")}
    st["D1"] = rng.chisquare(2, n); st["D2"] = rng.chisquare(2, n); st["D3"] = rng.chisquare(E.N_TR - 9, n)
    st["ruwe"] = np.sqrt(rng.chisquare(535, n) / 535)
    rho = np.zeros(n)
    hi = np.where(h)[0]
    for ch in np.array_split(hi, max(1, len(hi) // 20000)):
        if len(ch) == 0: continue
        x, y = E.kepler_offsets(c["P"][ch], c["e"][ch], c["a"][ch], c["inc"][ch], c["Om"][ch], c["om"][ch], c["M0"][ch], pat["t"][idx[ch]])
        rho[ch] = np.hypot(x[:, E.N_TR // 2], y[:, E.N_TR // 2]) / d[ch]
        fac = (-(B[ch] - beta[ch]) * 1000.0 / d[ch])[:, None]
        sh = E.star_stats(pat, idx[ch], sig_mu(G1[ch]), fac * x, fac * y, rng)
        for k in st: st[k][ch] = sh[k]
    dG = np.where(h & (L2 > 0), -2.5 * np.log10(np.maximum(L2, 1e-300) / L1), 99.0)
    ipd = h & (rho >= CUTS["ipd"][0]) & (rho <= CUTS["ipd"][1]) & (dG <= CUTS["ipd"][2])
    res = np.zeros(n, bool)
    for r0, dg0 in CUTS["resolved"]:
        res |= h & (rho >= r0) & (dG <= dg0) & (G1 + dG < 20)
    nu = E.N_TR - 9
    nss = (st["D1"] > CUTS["nss_acc"]) | (st["D2"] > CUTS["nss_acc"]) | \
          ((st["D3"] > nu + CUTS["nss_orb_sig"] * math.sqrt(2 * nu)) & (c["P"] < 1.5 * E.T_YR) & h)
    K1 = 29.78 * np.sqrt((M1 + c["m2"]) / np.maximum(c["a"], 1e-6)) * B * np.sin(c["inc"])
    nss |= h & (G1 < CUTS["sb1"][0]) & (c["P"] < CUTS["sb1"][1]) & (K1 > CUTS["sb1"][2])
    ruwe_bad = st["ruwe"] >= 1.4
    M_est = np.where(h, mass_of_L(L1 + L2), M1); M_true = M1 + np.where(h, c["m2"], 0.0)
    dv_x = E.KMS_PER_MASYR_KPC * st["dmu_x"] * d / 1000; dv_y = E.KMS_PER_MASYR_KPC * st["dmu_y"] * d / 1000
    return dict(G=G1, has=h, a=np.where(h, c["a"], np.nan), m2=c["m2"], P=c["P"], ruwe=st["ruwe"], ruwe_bad=ruwe_bad, ipd=ipd,
                resolved=res, nss=nss, reg_fail=ruwe_bad | ipd | res | nss, D1=st["D1"], D2=st["D2"], D3=st["D3"],
                M_est=M_est, M_true=M_true, dv_x=dv_x, dv_y=dv_y)


def newton_vt(n, rng):
    """Newtonian projected scaled velocity for random thermal orbits: v_p / sqrt(G M / s_p) (dimensionless)."""
    e = np.sqrt(rng.uniform(0, 1, n)); Ma = rng.uniform(0, 2 * np.pi, n); Ea = Ma.copy()
    for _ in range(60):
        Ea -= (Ea - e * np.sin(Ea) - Ma) / (1 - e * np.cos(Ea))
    b = np.sqrt(1 - e ** 2)
    xo, yo = np.cos(Ea) - e, b * np.sin(Ea); Ed = 1 / (1 - e * np.cos(Ea))
    vxo, vyo = -np.sin(Ea) * Ed, b * np.cos(Ea) * Ed
    Om, w = rng.uniform(0, 2 * np.pi, n), rng.uniform(0, 2 * np.pi, n); ci = rng.uniform(-1, 1, n); si = np.sqrt(1 - ci ** 2)
    Px = np.cos(Om) * np.cos(w) - np.sin(Om) * np.sin(w) * ci; Py = np.sin(Om) * np.cos(w) + np.cos(Om) * np.sin(w) * ci
    Qx = -np.cos(Om) * np.sin(w) - np.sin(Om) * np.cos(w) * ci; Qy = -np.sin(Om) * np.sin(w) + np.cos(Om) * np.cos(w) * ci
    X, Y = Px * xo + Qx * yo, Py * xo + Qy * yo; VX, VY = Px * vxo + Qx * vyo, Py * vxo + Qy * vyo
    sp = np.hypot(X, Y)
    return np.hypot(VX, VY) * np.sqrt(sp), np.arctan2(VY, VX)


def rb_stat(vt_obs, vt_ref, s, mask):
    """DP8-style: per bin median(obs)/median(ref) - 1 over the same pairs; n-weighted mean over the seven bins."""
    rs, ns = [], []
    for lo, hi in zip(EDGES[:-1], EDGES[1:]):
        m = mask & (s >= lo) & (s < hi)
        if m.sum() < 30: continue
        rs.append(np.median(vt_obs[m]) / np.median(vt_ref[m]) - 1); ns.append(m.sum())
    return float(np.average(rs, weights=ns))


def run_sample(label, d_of_pair, keep_pair, seed, scale):
    rng = np.random.default_rng(seed)
    idx = np.repeat(np.arange(NP), R)
    d = d_of_pair[idx]; s = s_kau[idx]; s_au = s * 1e3
    keep = keep_pair[idx]
    A = simulate_stars(M1c[idx], d, s_au, rng, scale)
    B_ = simulate_stars(M2c[idx], d, s_au, rng, scale)
    # field (calibration of the detector's scale): stars of the same masses and distances with unconstrained companions,
    # passing RUWE < 1.4 and the IPD cut by themselves (DR4CS1's field definition)
    F = simulate_stars(np.concatenate([M1c[idx], M2c[idx]])[:60000], np.concatenate([d, d])[:60000], np.full(60000, 5e4), rng, scale)
    fmask = ~(F["ruwe_bad"] | F["ipd"])
    vt0, phi = newton_vt(len(idx), rng)
    Mt_true = A["M_true"] + B_["M_true"]; Mt_est = A["M_est"] + B_["M_est"]
    vc_est = np.sqrt(wbp.G * Mt_est * wbp.MSUN / (s_au * wbp.AU)) / 1e3
    vtrue = vt0 * np.sqrt(wbp.G * Mt_true * wbp.MSUN / (s_au * wbp.AU)) / 1e3
    vx = vtrue * np.cos(phi) + A["dv_x"] - B_["dv_x"]; vy = vtrue * np.sin(phi) + A["dv_y"] - B_["dv_y"]
    vt_obs = np.hypot(vx, vy) / vc_est
    vt_massonly = vt0 * np.sqrt(Mt_true / Mt_est)
    reg = keep & ~(A["reg_fail"] | B_["reg_fail"])
    low = lowacc[idx]
    yv = (wbp.G * (M1c[idx] + M2c[idx]) * wbp.MSUN / (s_au * wbp.AU) ** 2) / wbp.A0_CAN
    boost = wbp.gamma_of_y(yv, 1.137, wbp.y_extN(wbp.A0_CAN))
    rb1137_low = rb_stat(vt0 * boost, vt0, s, reg & low)
    gam = lambda rb_low: 0.137 * rb_low / rb1137_low
    out = dict(label=label, scale=scale, n_pairs_model=int(keep.sum()), frac_reg_pass=float(reg.sum() / keep.sum()),
               frac_star_has=float(np.concatenate([A["has"][keep], B_["has"][keep]]).mean()),
               frac_pair_has_after_reg=float((A["has"] | B_["has"])[reg].mean()))
    out["rb_comp_reg"] = rb_stat(vt_obs, vt0, s, reg); out["rb_mass_only_reg"] = rb_stat(vt_massonly, vt0, s, reg)
    out["rb_comp_reg_low"] = rb_stat(vt_obs, vt0, s, reg & low); out["dgamma_reg"] = gam(out["rb_comp_reg_low"])
    out["rb1137_low"] = rb1137_low
    rmax = np.maximum(A["ruwe"], B_["ruwe"])
    t1, t2 = np.quantile(rmax[reg], [1 / 3, 2 / 3])
    out["rb_comp_ruwe_bottom"] = rb_stat(vt_obs, vt0, s, reg & (rmax <= t1)); out["rb_comp_ruwe_top"] = rb_stat(vt_obs, vt0, s, reg & (rmax > t2))
    out["far"] = {}
    for far in FARS:
        det = E.Detector(far); k = det.calibrate({kk: F[kk][fmask] for kk in ("D1", "D2", "D3")})
        fa, fb = det.flag(A), det.flag(B_)
        ok = reg & ~fa & ~fb
        fl_field = float(det.flag({kk: F[kk][fmask] for kk in ("D1", "D2", "D3")}).mean())
        r = dict(k=k, frac_field_flagged=fl_field, frac_pairs_pass=float(ok.sum() / reg.sum()),
                 frac_low_pass=float((ok & low).sum() / (reg & low).sum()),
                 rb_comp=rb_stat(vt_obs, vt0, s, ok), rb_comp_low=rb_stat(vt_obs, vt0, s, ok & low),
                 rb_mass_only=rb_stat(vt_massonly, vt0, s, ok),
                 frac_pair_has=float((A["has"] | B_["has"])[ok].mean()))
        r["dgamma"] = gam(r["rb_comp_low"]); r["removed"] = 1 - r["rb_comp"] / out["rb_comp_reg"] if out["rb_comp_reg"] > 0 else float("nan")
        # where the residual sits: companions surviving, by separation (either star; the larger |dv| one)
        dvA = np.hypot(A["dv_x"], A["dv_y"]); dvB = np.hypot(B_["dv_x"], B_["dv_y"])
        aw = np.where(dvA >= dvB, A["a"], B_["a"])
        bands = {}
        for lo, hi in ((0, 1), (1, 30), (30, 300), (300, 1e9)):
            mm = ok & (A["has"] | B_["has"]) & (aw >= lo) & (aw < hi)
            bands[f"{lo}-{hi if hi < 1e8 else 'inf'} AU"] = float(mm.sum() / ok.sum())
        r["surviving_companion_pairs_by_a"] = bands
        # what the screen removes, by band (of registered survivors with a companion)
        rem = {}
        for lo, hi in ((0, 1), (1, 30), (30, 300), (300, 1e9)):
            mm = reg & (A["has"] | B_["has"]) & (aw >= lo) & (aw < hi)
            rem[f"{lo}-{hi if hi < 1e8 else 'inf'} AU"] = float((mm & (fa | fb)).sum() / max(mm.sum(), 1))
        r["flagged_fraction_by_a"] = rem
        out["far"][str(far)] = r
    return out


# 250 pc sample: pairs at their own distance
D250 = dc.copy(); K250 = np.ones(NP, bool)
# shell 250-500 pc: each pair moved to a distance drawn uniformly in volume; kept if both G < 17 and parallax S/N >= 40
rs = np.random.default_rng(424242)
Dsh = (rs.uniform(250 ** 3, 500 ** 3, NP)) ** (1 / 3)
G1s = wbp.MG_of_mass(M1c) + 5 * np.log10(Dsh / 10); G2s = wbp.MG_of_mass(M2c) + 5 * np.log10(Dsh / 10)
Ksh = (G1s < 17) & (G2s < 17) & (1000 / Dsh / wbp.sigma_plx(G1s, True) >= 40) & (1000 / Dsh / wbp.sigma_plx(G2s, True) >= 40)
P(f"shell model: {Ksh.sum()} of {NP} catalogue pairs survive G < 17 and parallax S/N >= 40 at a volume-uniform 250-500 pc distance "
  f"(no 1/Vmax weighting: the real shell is heavier, median M_tot 1.68 against 1.25; cs1_power.out)")
RES = dict(comp=COMP, cuts=CUTS, fars=FARS, far_primary=FAR_PRIMARY, R=R, runs=[])
for scale in (1.0, 0.5, 1.5):
    for lab, Dp, Kp, sd in (("250pc", D250, K250, 11), ("shell", Dsh, Ksh, 12)):
        r = run_sample(lab, Dp, Kp, sd + int(scale * 100), scale)
        RES["runs"].append(r)
        P(f"\n[{lab}, multiplicity x {scale}] model pairs {r['n_pairs_model']}; fraction of model pairs passing the modelled registered cuts "
          f"{r['frac_reg_pass']:.3f}; stars with an inner companion {r['frac_star_has']:.3f}; survivors with >= 1 companion {r['frac_pair_has_after_reg']:.3f}")
        P(f"  companion-induced r_b on registered survivors {r['rb_comp_reg']:+.4f} (mass-deficit part alone {r['rb_mass_only_reg']:+.4f}); "
          f"low-acc third {r['rb_comp_reg_low']:+.4f}; gamma proxy {r['dgamma_reg']:+.4f} (declared shape 1.137 gives low-acc r_b {r['rb1137_low']:+.4f})")
        P(f"  information (not tuned): companion r_b by RUWE_max third, bottom {r['rb_comp_ruwe_bottom']:+.4f}, top {r['rb_comp_ruwe_top']:+.4f} "
          f"(DR4BT1/DR4HC1 measured minus Newton + noise: bottom +0.010, top +0.110; all pairs +0.041)")
        P(f"  {'FAR':>6s} {'k1,k2,k3':>17s} {'field flagged':>13s} {'pairs pass':>10s} {'low pass':>8s} {'r_b comp':>9s} {'mass part':>9s} {'gamma':>7s} {'removed':>8s}  surviving companion pairs by a (0-1/1-30/30-300/>300 AU)  flagged by a")
        for far, x in r["far"].items():
            b = x["surviving_companion_pairs_by_a"]; fl = x["flagged_fraction_by_a"]
            P(f"  {float(far):6.3f} {','.join(f'{v:.2f}' for v in x['k']):>17s} {x['frac_field_flagged']:13.3f} {x['frac_pairs_pass']:10.3f} "
              f"{x['frac_low_pass']:8.3f} {x['rb_comp']:+9.4f} {x['rb_mass_only']:+9.4f} {x['dgamma']:+7.4f} {x['removed']:8.2f}  "
              + "/".join(f"{v:.3f}" for v in b.values()) + "  " + "/".join(f"{v:.2f}" for v in fl.values()))


# ------------------------------------------------------------------ velocity-free check of the companion rate (information, not tuned)
# Registered cut flow (G8_primary_build.json, counts only): 13,141 pairs after the separation cut -> 9,963 after RUWE -> 9,822 after
# ipd -> 9,816 mass -> 9,543 RV screen -> 8,951 NSS -> 8,932 triple search: companion-related cuts removed 32.0 % (some RUWE losses are
# blends and chance pairs, so the companion share is lower). Model fraction removed by the modelled cuts, per multiplicity scale:
P("\nVelocity-free check (information): companion-related registered cuts removed 32.0 % of pairs in the real build (13,141 -> 8,932,")
P("G8 cut flow, counts only; part of the RUWE loss is blends / chance pairs). Model removal of 250 pc pairs: " +
  ", ".join(f"x {r['scale']}: {1 - r['frac_reg_pass']:.3f}" for r in RES["runs"] if r["label"] == "250pc"))
P("Velocity check, information only, NOT used to tune anything: the model's companion r_b in the cleanest RUWE third is " +
  ", ".join(f"x {r['scale']}: {r['rb_comp_ruwe_bottom']:+.3f}" for r in RES["runs"] if r["label"] == "250pc") +
  "; measured (post hoc, DR4BT1) +0.010 +- 0.015 minus Newton + noise in that third.")

# ------------------------------------------------------------------ error table (anchors exactly as cs1_power.py)
P("\nError and separation table, canonical anchors (alt similar). sigma_fit = 0.0475 sqrt(2476 / N_low); sigma_rb = 0.0092 sqrt(7416 / N);")
P("sys floor 0.020 on gamma (frozen allowance (a)); r_b Newton + noise +0.004; declared-shape r_b for 1.10 / 1.137: 250 pc +0.040 / +0.054,")
P("shell 250-500 +0.033 / +0.045 (cs1_power.out). 'resid' = companion-induced shift left after the screen (multiplicity x 1.0 model);")
P("'with' = (H - Newton - resid) / sqrt(sigma^2 + (resid / 2)^2), the DR4CS1 convention (contamination on the Newton side, half of it as error).")
P(f"{'sample':>14s} {'screen':>10s} {'N':>6s} {'N_low':>6s} {'s_fit':>6s} {'s_tot':>6s} {'res_g':>7s} {'z1.10':>6s} {'w/res':>6s} {'z1.137':>6s} {'w/res':>6s} "
  f"{'s_rb':>7s} {'res_rb':>7s} {'z1.10':>6s} {'w/res':>6s} {'z1.137':>6s} {'w/res':>6s}")
TAB = []
for scale in (1.0, 0.5, 1.5):
  base = {r["label"]: r for r in RES["runs"] if r["scale"] == scale}
  P(f"-- multiplicity x {scale}" + ("" if scale == 1.0 else " (registered and primary-FAR rows only)"))
  for samp, N0, Nl0, rb110, rb1137 in (("250pc 7416", 7416, 2476, 0.040, 0.054), ("shell 18000", 18000, 18000 * 4544 / 18202, 0.033, 0.045),
                                       ("shell 12000", 12000, 12000 * 4544 / 18202, 0.033, 0.045)):
    r = base["250pc" if samp.startswith("250") else "shell"]
    rows = [("registered", 1.0, 1.0, r["rb_comp_reg"], r["dgamma_reg"])]
    for far in (FARS if scale == 1.0 else (FAR_PRIMARY,)):
        x = r["far"][str(far)]; rows.append((f"EA {far:g}", x["frac_pairs_pass"], x["frac_low_pass"], x["rb_comp"], x["dgamma"]))
    rows.append(("perfect", 1.0 - (1 - r["far"][str(FAR_PRIMARY)]["frac_pairs_pass"]), 1.0 - (1 - r["far"][str(FAR_PRIMARY)]["frac_low_pass"]), 0.0, 0.0))
    for name, fp, fl, rres, gres in rows:
        N, Nl = N0 * fp, Nl0 * fl
        sf = 0.0475 * math.sqrt(2476 / Nl); st = math.hypot(sf, 0.020); srb = 0.0092 * math.sqrt(7416 / N)
        zg = lambda H: (H - 1) / st
        zgw = lambda H: (H - 1 - gres) / math.sqrt(st ** 2 + (gres / 2) ** 2)
        zr = lambda H: (H - 0.004) / srb
        zrw = lambda H: (H - 0.004 - rres) / math.sqrt(srb ** 2 + (rres / 2) ** 2)
        row = dict(sample=samp, screen=name, N=N, N_low=Nl, sigma_fit=sf, sigma_tot=st, resid_gamma=gres, z_g110=zg(1.10), z_g110_w=zgw(1.10),
                   z_g1137=zg(1.137), z_g1137_w=zgw(1.137), sigma_rb=srb, resid_rb=rres, z_rb110=zr(rb110), z_rb110_w=zrw(rb110),
                   z_rb1137=zr(rb1137), z_rb1137_w=zrw(rb1137), scale=scale)
        TAB.append(row)
        P(f"{samp:>14s} {name:>10s} {N:6.0f} {Nl:6.0f} {sf:6.3f} {st:6.3f} {gres:+7.3f} {zg(1.10):6.1f} {zgw(1.10):6.1f} {zg(1.137):6.1f} {zgw(1.137):6.1f} "
          f"{srb:7.4f} {rres:+7.4f} {zr(rb110):6.1f} {zrw(rb110):6.1f} {zr(rb1137):6.1f} {zrw(rb1137):6.1f}")
RES["error_table"] = TAB
P("\nNo pair velocity was read. Companion statistics, cut thresholds and the epoch model are PROVISIONAL planning inputs; the")
P("companion-induced excess scales with the multiplicity inputs (x 0.5 and x 1.5 rows above). Information for the owner only.")
json.dump(RES, open(os.path.join(HERE, "ea1_power.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "ea1_power.out"), "w").write("\n".join(OUT) + "\n")
