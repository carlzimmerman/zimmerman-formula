#!/usr/bin/env python3
"""ESH1 grade (FROZEN_CRITERIA.md): form B (record's predictor via OCS1's ocs1_formb.py, read only), Newton-on-baryons, LCDM-WL
(paper NFW masses + 2h) and LCDM-cat (catalogue M500, Diemer19 c, + 2h), forward-modelled per cluster into the stacked reduced-shear
Delta Sigma_+ of Okabe et al. 2025 (eRASS1 x HSC-SSP S19A), H-Z (three z bins) and H-A (all 63). Writes esh1_results[_MUTATE*].json, esh1[...].out.
    python3 -I esh1_grade.py                # central run + brackets + checks
    python3 -I esh1_grade.py --mutate-r     # MUTATE 1: data radii read as h=1 Mpc (r / 0.7)
    python3 -I esh1_grade.py --mutate-gas   # MUTATE 2: MGAS500 permuted among the 63 clusters (seed 7)
kappa = 1/2 and X FITTED; cold dark energy is a gravitating field component, never a particle; not theory closed."""
import os, sys, json, math, importlib.util
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); OCS = os.path.join(os.path.dirname(HERE), "OCS1_independent_outer_cluster_shear")
spec = importlib.util.spec_from_file_location("ocs1_formb", os.path.join(OCS, "ocs1_formb.py")); F = importlib.util.module_from_spec(spec); spec.loader.exec_module(F)
from colossus.cosmology import cosmology
from colossus.halo import concentration, profile_nfw, mass_defs
from colossus.lss import bias as hbias
MUTR = "--mutate-r" in sys.argv; MUTG = "--mutate-gas" in sys.argv; TAG = "_MUTATE_R" if MUTR else "_MUTATE_GAS" if MUTG else ""
LOG = []; CHK = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
def check(n, ok, t): CHK.append((n, bool(ok))); P(f"{n} {'PASS' if ok else 'FAIL'}: {t}")
# ---------------- reference cosmology of the paper and the catalogue: flat, Omega_m 0.3, h 0.7
cosmo = cosmology.setCosmology("esh1ref", dict(flat=True, H0=70.0, Om0=0.3, Ob0=0.048, sigma8=0.81, ns=0.96))
G = 6.674e-11; C = 2.998e8; MSUN = 1.989e30; MPC = 3.0857e22; PC = 3.0857e16
def DA(z): return cosmo.angularDiameterDistance(z) / 0.7      # Mpc
def DA12(z1, z2): return cosmo.comovingDistance(z1, z2, transverse=True) / 0.7 / (1 + z2)
def sigcr_inv(zl, zs):  # pc^2 / M_sun
    if zs <= zl: return 0.0
    return 4 * math.pi * G / C ** 2 * DA(zl) * DA12(zl, zs) / DA(zs) * MPC * (MSUN / PC ** 2)
ZS = np.linspace(0.01, 4.0, 400); NZ_ = ZS ** 2 * np.exp(-(ZS / 0.6) ** 1.5)
def lens_w(zl):
    m = ZS > zl + 0.2; nb = np.trapz(NZ_ * m, ZS); sc = np.array([sigcr_inv(zl, z) for z in ZS[m]])
    Lz = np.trapz(NZ_[m] * sc, ZS[m]) / nb
    return dict(nbg=nb, Lz=Lz, W=nb * Lz ** 2 / DA(zl) ** 2, wlens=nb * Lz / DA(zl) ** 2)
# ---------------- data
DX = json.load(open(os.path.join(HERE, "esh1_extracted.json"))); CL = json.load(open(os.path.join(HERE, "esh1_clusters.json")))["clusters"]
def dset(name):
    rows = DX[name]; r = np.array([t["r"] for t in rows]); d = np.array([t["ds"] for t in rows]); s = np.array([0.5 * (t["sig_up"] + t["sig_dn"]) if not t.get("clipped_low") else t["sig_up"] for t in rows])
    if MUTR: r = r / 0.7
    return r, d, s
NOGAS = [c["name"] for c in CL if c["flag"] == "assoc" and c["MGAS500"] <= 0]   # A1: no catalogue gas mass -> out of every model stack
A63 = [c for c in CL if c["flag"] == "assoc"]
ZB = {"H_z1": [c for c in A63 if 0.1 < c["z"] <= 0.2], "H_z2": [c for c in A63 if 0.2 < c["z"] <= 0.4], "H_z3": [c for c in A63 if c["z"] > 0.4]}
assert [len(v) for v in ZB.values()] == [26, 20, 17]
if MUTG:
    AG = [c for c in A63 if c["name"] not in NOGAS]
    perm = np.random.default_rng(7).permutation(len(AG)); mg = [AG[i]["MGAS500"] for i in perm]; r5 = [AG[i]["R500_kpc"] for i in perm]
    for c, a, b in zip(AG, mg, r5): c["MGAS500"] = a; c["R500_kpc"] = b
for c in CL: c.update(lens_w(c["z"]))
# ---------------- form B (record's predictor; same body as F.formb_profile, with footing argument, Sigma and the baryon-only Newton line)
NS, NZ, RM, MSUN_, KG = F.NS, F.NZ, F.RM, F.MSUN, F.KG_PC2
def formb_full(Mg500_msun, R500_mpc, z, fstar, rule=False, foot="canonical"):
    NS["FSTAR_INJ"] = fstar
    Mb, Mbt = NS["_gc2_ext"](Mg500_msun, R500_mpc, z, Mg500_msun * MSUN_ * (1 + fstar) * 3.0)
    rta = NS["r_ta_com"](Mbt) / (1 + z); pp = dict(Mb=Mb, rta=rta, Mfair=NS["NAT_RRAT"] * Mbt, R500=R500_mpc)
    if rule: f = F.cold_fn(pp, z, True)
    else: f = NZ["zn1_fn"](foot, "A_c2b_refit", pp, z)
    out = {}
    for lab, M in (("B", Mb + f(RM)), ("N", Mb)):
        rho = np.gradient(M, RM) / (4 * np.pi * RM ** 2); Sig = NS["project_floor"](rho)
        out[lab] = (NS["dsig_from_sig"](Sig) / KG, Sig / KG)
    return NS["RF"].copy(), out
def interp_log(Rp, y, R): return np.exp(np.interp(np.log(R), np.log(Rp), np.log(np.maximum(y, 1e-30))))
GASD = {"0": 0.0, "+": 0.04, "-": -0.04}
_FB = {}
def formb_cl(c, fs, h, rule=False, foot="canonical", gas="0"):
    key = (c["name"], fs, h, rule, foot, gas, c["MGAS500"])
    if key not in _FB:
        z = c["cat_z"]; q = F.qd(z, h); mg = c["MGAS500"] * 1e11 * 10 ** (0.005 + GASD[gas]) * q ** 2.5
        Rp, o = formb_full(mg, c["R500_kpc"] / 1e3 * q, z, fs, rule, foot); _FB[key] = (Rp, o, q)
    return _FB[key]
def model_formb(c, r, fs, h, lab="B", rule=False, foot="canonical", gas="0", rs=True):
    Rp, o, q = formb_cl(c, fs, h, rule, foot, gas); ds, sg = o[lab]
    DS = q * interp_log(Rp, ds, q * r); SG = q * interp_log(Rp, sg, q * r)
    return DS / (1 - c["Lz"] * SG) if rs else DS
# ---------------- LCDM (NFW + linear 2h) in the reference cosmology
_LIN = {}
def ds_lin(R, z):
    """linear matter Delta Sigma per unit bias, physical M_sun/pc^2 at physical R [Mpc] (OCS1's construction, reference cosmology)."""
    h = cosmo.h; zk = round(z, 3)
    if zk not in _LIN:
        Rc = np.logspace(-2, 2, 160); pi = np.r_[0, np.logspace(-3, np.log10(150.0), 600)]
        rr = np.sqrt(Rc[:, None] ** 2 + pi[None, :] ** 2); xi = cosmo.correlationFunction(rr.ravel(), zk).reshape(rr.shape)
        Sig = 2 * cosmo.rho_m(0) * 1e9 * np.trapz(xi, pi, axis=1)
        cum = np.r_[0.5 * Sig[0] * Rc[0] ** 2, 0.5 * Sig[0] * Rc[0] ** 2 + np.cumsum(0.5 * (Sig[1:] * Rc[1:] + Sig[:-1] * Rc[:-1]) * np.diff(Rc))]
        _LIN[zk] = (Rc, (2 * cum / Rc ** 2 - Sig) * h * (1 + zk) ** 2 / 1e12)
    Rc, ds = _LIN[zk]; return np.interp(np.log(np.asarray(R) * (1 + zk) * h), np.log(Rc), ds)
def nfw_model(M_msun, c, z, mdef, r, rs=True, Lz=0.0, twoh=True):
    h = cosmo.h; Mh = M_msun * h; pr = profile_nfw.NFWProfile(M=Mh, c=c, z=z, mdef=mdef)
    Rk = np.asarray(r) * 1e3 * h; ds = pr.deltaSigma(Rk) * h * 1e-6; sg = pr.surfaceDensity(Rk) * h * 1e-6
    if twoh:
        M200m, _, _ = mass_defs.changeMassDefinition(Mh, c, z, mdef, "200m"); b = hbias.haloBias(M200m, z, "200m", model="tinker10")
        ds = ds + b * ds_lin(r, z)
    return ds / (1 - Lz * sg) if rs else ds
def model_lcdm_wl(c, r, rs=True): return nfw_model(c["M200WL"] * 1e14, c["c200WL"], c["z"], "200c", r, rs, c["Lz"])
def model_lcdm_cat(c, r, rs=True):
    M = c["M500cat"] * 1e13; cc = concentration.concentration(M * cosmo.h, "500c", c["cat_z"], model="diemer19")
    return nfw_model(M, cc, c["cat_z"], "500c", r, rs, c["Lz"])
# ---------------- stacking and statistics
def stack(cls, r, fn, wmode="lens", drop=(), keep_nogas=False):
    use = [c for c in cls if c["name"] not in drop and (keep_nogas or c["name"] not in NOGAS)]; W = np.array([c["W"] if wmode == "lens" else 1.0 for c in use])
    return sum(w * fn(c, r) for w, c in zip(W, use)) / W.sum()
def stat(R, d, s, p, lo, hi):
    m = (R >= lo) & (R <= hi); w = 1 / s[m] ** 2
    dm = (w * d[m]).sum() / w.sum(); pm = (w * p[m]).sum() / w.sum(); L = math.log10(dm / pm)
    sL = math.sqrt(1 / w.sum()) / dm / math.log(10); Z = float((w * (d[m] - p[m])).sum() / math.sqrt(w.sum()))
    return dict(L=L, sL=sL, Z=Z, n=int(m.sum()), d=dm, p=pm, pts=R[m].round(3).tolist())
def grade(R, d, s, p):
    o = stat(R, d, s, p, 1.9, 3.05); a = stat(R, d, s, p, 0.5, 1.4); A = o["L"] - a["L"]; sA = math.hypot(o["sL"], a["sL"])
    return dict(out=o, anc=a, A=A, sA=sA, ZA=A / sA, INJ=0.16 / sA)
def word(x, y, sx):   # (value, Z, sigma) -> word
    if sx > 0.12: return "NO VERDICT (no power)"
    if abs(y) <= 2: return "PASSES"
    if y > 2 and x >= 0.12: return "STILL FAILS"
    if y < -2 and x <= -0.12: return "FAILS LOW"
    return "NO VERDICT (over 2, offset < 0.12 dex)"
def comb(gs, key):
    if key == "A": v = np.array([g["A"] for g in gs]); s = np.array([g["sA"] for g in gs])
    else: v = np.array([g["out"]["L"] for g in gs]); s = np.array([g["out"]["sL"] for g in gs])
    w = 1 / s ** 2; m = float((w * v).sum() / w.sum()); sm = float(1 / math.sqrt(w.sum())); return dict(v=m, s=sm, Z=m / sm)
RES = dict(tag=TAG, checks={}, sets={})
P(f"ESH1 grade{(' ' + TAG) if TAG else ''}: eRASS1 x HSC-SSP S19A (Okabe et al. 2025); form B via the record's predictor (OCS1 route); kappa = 1/2 and X FITTED; cold dark energy, never a particle; not theory closed")
# ---------------- checks (central run only)
if not TAG:
    c0 = ZB["H_z2"][0]; z = c0["cat_z"]; q = F.qd(z, 0.672); mg = c0["MGAS500"] * 1e11 * 10 ** 0.005 * q ** 2.5
    R1, ds1, _ = F.formb_profile(mg, c0["R500_kpc"] / 1e3 * q, z, 0.034, False); R2, o2 = formb_full(mg, c0["R500_kpc"] / 1e3 * q, z, 0.034, False)
    mk = np.isfinite(ds1) & (ds1 != 0); ka3 = float(np.max(np.abs(o2["B"][0][mk] / ds1[mk] - 1))); RES["checks"]["KA3_exact_equal"] = bool(np.array_equal(o2["B"][0], ds1, equal_nan=True))
    check("KA3", ka3 <= 1e-9, f"wrapper vs OCS1 formb_profile on {c0['name']}: max rel |d| {ka3:.1e}; OCS1 K1 stored M3 2.06-3 Mpc pred {json.load(open(os.path.join(OCS, 'ocs1_k1.json')))['ZN4|0.034']['pred'][7]:.2f} (record 0.578 x 37.4 = 21.6)")
    _, oa = formb_full(mg, c0["R500_kpc"] / 1e3 * q, z, 0.034, False, "alt"); dft = float(np.max(np.abs(oa["B"][0][mk] / o2["B"][0][mk] - 1)))
    RES["checks"]["footing_alt_vs_canonical_maxrel"] = dft
    P(f"FOOTINGS: alt (a0 1.132e-10) vs canonical (a0 9.3603e-11) form B profile, max rel |d| {dft:.1e} -> {'one profile serves both' if dft < 1e-6 else 'footings DIFFER: both graded'}")
    m72 = [c for c in CL if c["flag"] in ("assoc", "poorfit") and c["M500WL"] is not None]
    zw = sum(c["wlens"] * c["z"] for c in m72) / sum(c["wlens"] for c in m72); zw63 = sum(c["wlens"] * c["z"] for c in A63) / sum(c["wlens"] for c in A63)
    pf = [c for c in CL if c["flag"] == "poorfit"]; zpf = sum(c["wlens"] * c["z"] for c in pf) / sum(c["wlens"] for c in pf)
    check("KW", abs(zw - 0.21) <= 0.04, f"lensing-weighted mean z of {len(m72)} measured clusters {zw:.3f} (paper 0.21); 63 assoc {zw63:.3f}; 12 poor-fit {zpf:.3f} (paper 0.19)")
    RES["checks"].update(KA3=ka3, KW=dict(z72=zw, z63=zw63, zpoor=zpf))
    # KA2: the paper's single-NFW curve on fig. 12 (green line; c200 = 1.16, lensing-weighted z 0.19): shape reproduced with M200 fitted
    cv = [c for c in DX["fig12_curves"] if c["color"] == [0.0, 0.5, 0.0]][0]["pts"]
    xa = np.polyfit([108.0, 447.03, 608.79], np.log10([0.1, 1.0, 3.0]), 1); ya = np.polyfit([612.0, 432.0, 252.0, 72.0], [-3.0, -2.0, -1.0, 0.0], 1)
    rc = 10 ** np.polyval(xa, [p_[0] for p_ in cv]); dc = 10 ** np.polyval(ya, [p_[1] for p_ in cv]) * 1e3
    ok = (rc >= 0.1) & (rc <= 3.0); rc, dc = rc[ok], dc[ok]; L19 = lens_w(0.19)["Lz"]
    best = None
    for lm in np.linspace(12.5, 15.0, 501):
        res = np.log10(dc) - np.log10(nfw_model(10 ** lm, 1.16, 0.19, "200c", rc, True, L19, twoh=False)); off = res.mean(); rms = float(np.sqrt(((res - off) ** 2).mean()))
        if best is None or rms < best[1]: best = (lm, rms, float(off))
    check("KA2", best[1] <= 0.01, f"fig. 12 single-NFW curve ({len(rc)} vertices, r {rc.min():.2f}-{rc.max():.2f}): c200 1.16 fixed, best log M200 {best[0]:.3f} (h70^-1 M_sun), shape rms {best[1]:.4f} dex, level offset {best[2]:+.4f} dex")
    RES["checks"]["KA2"] = dict(logM200=best[0], rms=best[1], off=best[2])
FOOT_SAME = RES["checks"].get("footing_alt_vs_canonical_maxrel", 0.0) < 1e-6

FOOTS = ["canonical"] + ([] if FOOT_SAME else ["alt"])
FS = (0.034, 0.0615); HS = (0.672, 0.686)
SETS = {"H_z1": ZB["H_z1"], "H_z2": ZB["H_z2"], "H_z3": ZB["H_z3"], "H_all63": A63}
DROP = ("J094844.3+020019",)
for sname, cls in SETS.items():
    R, d, s = dset(sname); S = dict(R=R.tolist(), d=d.tolist(), s=s.tolist(), n=len(cls), M3_like=sum(c["tercile_like"] == 2 for c in cls),
                                     zmed=float(np.median([c["z"] for c in cls])), cells={}, brackets={}, lcdm={}, newton={})
    for foot in FOOTS:
        for fs in FS:
            for h in HS:
                k = f"{foot}|{fs}|{h}"
                S["cells"][k] = grade(R, d, s, stack(cls, R, lambda c, r: model_formb(c, r, fs, h, "B", foot=foot)))
                S["newton"][k] = grade(R, d, s, stack(cls, R, lambda c, r: model_formb(c, r, fs, h, "N", foot=foot)))
                if not TAG:
                    br = {"equal_w": stack(cls, R, lambda c, r: model_formb(c, r, fs, h, "B", foot=foot), "equal"),
                          "OTA1_rule": stack(cls, R, lambda c, r: model_formb(c, r, fs, h, "B", rule=True)),
                          "no_reduced_shear": stack(cls, R, lambda c, r: model_formb(c, r, fs, h, "B", foot=foot, rs=False)),
                          "drop_dz_cluster": stack(cls, R, lambda c, r: model_formb(c, r, fs, h, "B", foot=foot), drop=DROP),
                          "gas_plus0.04": stack(cls, R, lambda c, r: model_formb(c, r, fs, h, "B", foot=foot, gas="+")),
                          "gas_minus0.04": stack(cls, R, lambda c, r: model_formb(c, r, fs, h, "B", foot=foot, gas="-"))}
                    S["brackets"][k] = {b: grade(R, d, s, p) for b, p in br.items()}
    S["lcdm"]["WL_paper"] = grade(R, d, s, stack(cls, R, model_lcdm_wl)); S["lcdm"]["cat_M500"] = grade(R, d, s, stack(cls, R, model_lcdm_cat))
    gk = grade(R, d, s, stack(cls, R, model_lcdm_wl, keep_nogas=True)); S["A1_nogas_shift"] = dict(dA=gk["A"] - S["lcdm"]["WL_paper"]["A"], dL=gk["out"]["L"] - S["lcdm"]["WL_paper"]["out"]["L"])
    if not TAG:
        for k in S["brackets"]: S["brackets"][k]["A1_nogas"] = dict(S["cells"][k], A=S["cells"][k]["A"] - S["A1_nogas_shift"]["dA"], ZA=(S["cells"][k]["A"] - S["A1_nogas_shift"]["dA"]) / S["cells"][k]["sA"])
    RES["sets"][sname] = S
# ---------------- read-out
def cellwords(cells, key):
    ws = {k: (word(g["A"], g["ZA"], g["sA"]) if key == "A" else word(g["out"]["L"], g["out"]["Z"], g["out"]["sL"])) for k, g in cells.items()}
    v = set(ws.values()); return (v.pop() if len(v) == 1 else "NO VERDICT (cells disagree)"), ws
for sname, S in RES["sets"].items():
    P(f"\n   A1: LCDM-WL with the no-gas cluster kept: dA {S['A1_nogas_shift']['dA']:+.4f}, dL_out {S['A1_nogas_shift']['dL']:+.4f}")
    P(f"\n== {sname}: {S['n']} clusters (M3-like {S['M3_like']}), median z {S['zmed']:.3f}; outer pts {S['cells'][next(iter(S['cells']))]['out']['pts']}, anchor pts {S['cells'][next(iter(S['cells']))]['anc']['pts']}")
    for k, g in S["cells"].items():
        P(f"  form B {k}: L_out {g['out']['L']:+.3f} +- {g['out']['sL']:.3f} (Z {g['out']['Z']:+.2f}); L_anc {g['anc']['L']:+.3f} +- {g['anc']['sL']:.3f}; A {g['A']:+.3f} +- {g['sA']:.3f} (Z_A {g['ZA']:+.2f}; INJ {g['INJ']:.1f}) | data {g['out']['d']:.1f} pred {g['out']['p']:.1f}")
    for key in ("A", "L"):
        w, ws = cellwords(S["cells"], key); fr = {}
        if not TAG:
            for k, br in S["brackets"].items():
                for b, g in br.items():
                    wb = word(g["A"], g["ZA"], g["sA"]) if key == "A" else word(g["out"]["L"], g["out"]["Z"], g["out"]["sL"])
                    if wb != ws[k]: fr[f"{k}|{b}"] = wb
        S[f"word_{key}"] = w; S[f"fragile_{key}"] = fr
        P(f"  WORD form B {'SHAPE (A)' if key == 'A' else 'LEVEL (L_out)'}: {w}{' [FRAGILE: ' + '; '.join(f'{a} -> {b}' for a, b in list(fr.items())[:6]) + (' ...' if len(fr) > 6 else '') + ']' if fr else ''}")
    if not TAG:
        k0 = f"canonical|0.034|0.672"
        for b, g in S["brackets"][k0].items(): P(f"    bracket {b:18s} (cell {k0}): A {g['A']:+.3f} (Z_A {g['ZA']:+.2f}); L_out {g['out']['L']:+.3f} (Z {g['out']['Z']:+.2f})")
    for k, g in S["newton"].items():
        if k.endswith("0.034|0.672"): P(f"  Newton-on-baryons {k}: L_out {g['out']['L']:+.3f} (Z {g['out']['Z']:+.2f}); L_anc {g['anc']['L']:+.3f}; A {g['A']:+.3f} (Z_A {g['ZA']:+.2f})")
    S["word_newton_A"], _ = cellwords(S["newton"], "A"); S["word_newton_L"], _ = cellwords(S["newton"], "L")
    P(f"  WORD Newton-on-baryons: shape {S['word_newton_A']}; level {S['word_newton_L']}")
    for lab, g in S["lcdm"].items():
        g["word_A"] = word(g["A"], g["ZA"], g["sA"]); g["word_L"] = word(g["out"]["L"], g["out"]["Z"], g["out"]["sL"])
        P(f"  LCDM {lab}: L_out {g['out']['L']:+.3f} (Z {g['out']['Z']:+.2f}); L_anc {g['anc']['L']:+.3f} (Z {g['anc']['Z']:+.2f}); A {g['A']:+.3f} (Z_A {g['ZA']:+.2f}); words shape {g['word_A']}, level {g['word_L']}")
# H-Z combined
HZ = {}
for k in RES["sets"]["H_z1"]["cells"]:
    gs = [RES["sets"][n]["cells"][k] for n in ("H_z1", "H_z2", "H_z3")]; HZ[k] = dict(A=comb(gs, "A"), L=comb(gs, "L"))
HZn = {k: dict(A=comb([RES["sets"][n]["newton"][k] for n in ("H_z1", "H_z2", "H_z3")], "A"), L=comb([RES["sets"][n]["newton"][k] for n in ("H_z1", "H_z2", "H_z3")], "L")) for k in HZ}
HZl = {lab: dict(A=comb([RES["sets"][n]["lcdm"][lab] for n in ("H_z1", "H_z2", "H_z3")], "A"), L=comb([RES["sets"][n]["lcdm"][lab] for n in ("H_z1", "H_z2", "H_z3")], "L")) for lab in ("WL_paper", "cat_M500")}
def wd(x): return word(x["v"], x["Z"], x["s"])
P("\n== H-Z combined (three z bins, inverse variance):")
for k, v in HZ.items(): P(f"  form B {k}: A {v['A']['v']:+.3f} +- {v['A']['s']:.3f} (Z {v['A']['Z']:+.2f}) -> {wd(v['A'])}; L_out {v['L']['v']:+.3f} +- {v['L']['s']:.3f} (Z {v['L']['Z']:+.2f}) -> {wd(v['L'])}")
wa = {wd(v["A"]) for v in HZ.values()}; wl = {wd(v["L"]) for v in HZ.values()}
HZw = dict(A=wa.pop() if len(wa) == 1 else "NO VERDICT (cells disagree)", L=wl.pop() if len(wl) == 1 else "NO VERDICT (cells disagree)")
if not TAG:   # FRAGILE on the combined: any bracket that flips the combined word in any cell
    frc = {}
    for key in ("A", "L"):
        for k in HZ:
            for b in RES["sets"]["H_z1"]["brackets"][k]:
                gs = [RES["sets"][n]["brackets"][k][b] for n in ("H_z1", "H_z2", "H_z3")]; w_ = wd(comb(gs, key))
                if w_ != wd(HZ[k][key]): frc[f"{key}|{k}|{b}"] = w_
    HZw["fragile"] = frc
P(f"  WORD form B H-Z combined: SHAPE {HZw['A']}; LEVEL {HZw['L']}" + (f" [FRAGILE: {HZw.get('fragile')}]" if HZw.get("fragile") else ""))
for k, v in HZn.items():
    if k.endswith("0.034|0.672"): P(f"  Newton-on-baryons {k}: A {v['A']['v']:+.3f} (Z {v['A']['Z']:+.2f}) -> {wd(v['A'])}; L_out {v['L']['v']:+.3f} (Z {v['L']['Z']:+.2f}) -> {wd(v['L'])}")
for lab, v in HZl.items(): P(f"  LCDM {lab}: A {v['A']['v']:+.3f} (Z {v['A']['Z']:+.2f}) -> {wd(v['A'])}; L_out {v['L']['v']:+.3f} (Z {v['L']['Z']:+.2f}) -> {wd(v['L'])}")
RES["HZ_combined"] = dict(formB=HZ, words=HZw, newton=HZn, lcdm=HZl)
if not TAG:   # A2 (post hoc, AMENDMENTS.md): 75-cluster stack incl. the 12 poor-fit clusters; reported only
    PF = [c for c in CL if c["flag"] == "poorfit"]
    for c in PF:
        if not c.get("in_primary") or c.get("MGAS500", -1) <= 0: NOGAS.append(c["name"])
    BINS = {"H_z1": ZB["H_z1"], "H_z2": ZB["H_z2"], "H_z3": ZB["H_z3"], "H_poor": PF}
    Rr = dset("H_z1")[0]; num = 0; den = 0; var = 0   # per-stack harmonic-mean radii differ by < 4 %; the H_z1 radii are used
    for b, cls in BINS.items():
        Rb, db, sb = dset(b); assert np.allclose(Rb, Rr, rtol=0.04); Wb = sum(c["W"] for c in cls); num = num + Wb * db; var = var + (Wb * sb) ** 2; den += Wb
    d75, s75 = num / den, np.sqrt(var) / den; C75 = [c for cls in BINS.values() for c in cls]
    RES["A2"] = {}
    for fs in FS:
        for h in HS:
            g = grade(Rr, d75, s75, stack(C75, Rr, lambda c, r: model_formb(c, r, fs, h, "B"))); RES["A2"][f"formB|{fs}|{h}"] = g
            P(f"A2 (post hoc, 75 clusters incl. poor-fit) form B {fs}|{h}: L_out {g['out']['L']:+.3f} +- {g['out']['sL']:.3f} (Z {g['out']['Z']:+.2f}) -> {word(g['out']['L'], g['out']['Z'], g['out']['sL'])}; A {g['A']:+.3f} +- {g['sA']:.3f} (Z_A {g['ZA']:+.2f}) -> {word(g['A'], g['ZA'], g['sA'])}")
    g = grade(Rr, d75, s75, stack(C75, Rr, model_lcdm_cat)); RES["A2"]["lcdm_cat"] = g
    P(f"A2 LCDM-cat: L_out {g['out']['L']:+.3f} (Z {g['out']['Z']:+.2f}); A {g['A']:+.3f} (Z_A {g['ZA']:+.2f}); model clusters {len([c for c in C75 if c['name'] not in NOGAS])} of {len(C75)}")
    ka1 = RES["sets"]["H_all63"]["lcdm"]["WL_paper"]["anc"]["L"]
    check("KA1", abs(ka1) <= 0.10, f"LCDM-WL (paper NFW masses + 2h) on H-A anchor band: L_anc {ka1:+.3f} dex")
    RES["checks"]["KA1"] = ka1
RES["checks"]["list"] = CHK
json.dump(RES, open(os.path.join(HERE, f"esh1_results{TAG}.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, f"esh1{TAG}.out"), "w").write("\n".join(LOG) + "\n")
