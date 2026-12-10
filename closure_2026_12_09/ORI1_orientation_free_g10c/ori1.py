#!/usr/bin/env python3
"""ORI1: is G10c's HUD deficit gravity, or deprojection and mass model?  Spec: FROZEN_CRITERIA.md (origin fd167565a6).
T1 orientation-free population test, T2 enclosed mass (one disc recipe for every sample), T3 axis-ratio trend.
kappa = 1/2 and 5.41 FITTED.  Footings never pooled.  Adopts nothing; changes no gate word.  No network.

  nice -n 15 python3 -B ori1.py            -> ori1.out, ori1.json
  nice -n 15 python3 -B ori1.py --mutate   -> ori1_MUTATE.out, ori1_MUTATE.json  (a0 x10 in every law call)
"""
import os, sys, json, math, csv, io, contextlib
import numpy as np
from scipy import stats, special
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
MUT = "--mutate" in sys.argv
sys.path.insert(0, os.path.join(REPO, "closure_2026_12_09", "LAW2_first_principles_search"))
_cwd = os.getcwd(); os.chdir(os.path.join(REPO, "closure_2026_12_09", "LAW2_first_principles_search"))
with contextlib.redirect_stdout(io.StringIO()):
    import law2_core as C                                   # LCU1 machinery + LAW2 rows (read-only)
os.chdir(_cwd)
H = C.HC.H                                                  # HIW1 module (forward model of the HI profile)
LC = C.LC
G, MSUN, KPC = 6.674e-11, 1.989e30, 3.0857e19
A0 = {f: v * (10.0 if MUT else 1.0) for f, v in {"canonical": 9.3603e-11, "alt": 1.1312e-10}.items()}
KCEN = 0.926; Q0 = 0.30; INST = 11.0 / 2.3548; SEED = 20261209
DATA = os.path.join(REPO, "real_research", "data"); RAW10 = os.path.join(REPO, "closure_2026_12_09", "RAW10_g10c_raw_hi")
OUT = []; RES = dict(lane="ORI1", mutate=MUT, departures=[])
def P(s=""):
    print(s, flush=True); OUT.append(str(s))
def nu(y): y = np.maximum(np.asarray(y, float), 1e-30); return 0.5 + np.sqrt(0.25 + 1.0 / y)
def gl(gN, a0): return gN * nu(gN / a0)
def incl(q, q0=Q0):
    q = np.asarray(q, float); c2 = (q ** 2 - q0 ** 2) / (1 - q0 ** 2)
    return np.maximum(np.degrees(np.arccos(np.sqrt(np.clip(c2, 0, 1)))), 10.0)
def qof(ci, q0=Q0): return np.sqrt(ci * ci * (1 - q0 * q0) + q0 * q0)

# ================================================================== inputs
def vtab(p):
    hdr = None; rows = []
    for l in open(p):
        if l.startswith("#") or not l.strip(): continue
        q = [x.strip() for x in l.rstrip("\n").split("\t")]
        if hdr is None: hdr = q; continue
        if q[0] and set(q[0]) <= set("-"): continue
        if len(q) == len(hdr): rows.append(dict(zip(hdr, q)))
    return rows
LEIS = {"AGC " + r["AGC"]: r for r in vtab(os.path.join(DATA, "alfalfa_huds_leisman2017.tsv")) if r["AGC"].isdigit()}
DUR = {"AGC " + r["AGC"]: r for r in vtab(os.path.join(DATA, "alfalfa_sdss_durbala2020_t1.tsv")) if r["AGC"].strip().isdigit()}
def dur_ba(nm):
    v = DUR.get(nm, {}).get("b/a", ""); return float(v) if v else None
SPC = {}
for l in open(os.path.join(DATA, "SPARC_Lelli2016c.mrt")):
    p = l.split()
    if len(p) >= 19 and p[1].isdigit() and len(p[0]) > 2:
        try: SPC[p[0]] = dict(D=float(p[2]), inc=float(p[5]), L=float(p[7]), Rdisk=float(p[11]), MHI=float(p[13]), RHI=float(p[14]), Q=int(p[17]))
        except ValueError: pass

HUD, S14 = [], []
for x in csv.DictReader(open(os.path.join(RAW10, "raw10_table.csv"))):
    D, S, Mb = float(x["D"]), float(x["S"]), float(x["Mb"])
    Mgas = 1.33 * 2.356e5 * D * D * S; Ms = max(Mb - Mgas, 0.0)
    ah = float(x["a_h_arcsec"]) / 206265 * D * 1e3
    r = dict(name=x["name"], W=float(x["W50"]), q=float(x["q"]), sq=float(x["sq"]), D=D, Mb=Mb, Ms=Ms, Mgas=Mgas, ah=ah,
             R=float(x["R_kpc"]), Dc={"canonical": float(x["Delta_can"]), "alt": float(x["Delta_alt"])})
    if x["kind"] == "hud":
        L = LEIS[x["name"]]
        r.update(mu0=float(L["mug0"]), emu=float(L["e_mug0"]), rh=float(L["rh"]), erh=float(L["e_rh"]),
                 eW=float(L["e_W50"]) / float(L["W50"]), ba=dur_ba(x["name"]))
        HUD.append(r)
    else:
        s = SPC[x["name"]]; f = s["D"] / D          # SPARC's own distance (frozen central for S14)
        r.update(eW=0.05, Dsp=s["D"], Mb_sp=Mb * f * f, Ms_sp=Ms * f * f, Mgas_sp=Mgas * f * f, R_sp=r["R"] * f, ah_sp=ah * f)
        S14.append(r)
O2 = C.build()
FR = []
for o in O2:
    if o["group"] != "FRIDA": continue
    L = LEIS[o["name"]]
    FR.append(dict(name=o["name"], W=float(L["W50"]), eW=float(L["e_W50"]) / float(L["W50"]), Mb=o["Mb"], Ms=o["Ms"], Mgas=o["Mgas"],
                   R=o["R_kpc"], rh=float(L["rh"]), ah=float(L["rh"]), mu0=float(L["mug0"]), emu=float(L["e_mug0"]), erh=float(L["e_rh"]),
                   ba=dur_ba(o["name"]), iHI=o["inc"], gobs=o["gobs"], Dc=o["D"]))
AGC = [o for o in O2 if o["group"] == "AGC114905"][0]
P(f"ORI1{' MUTATE (a0 x10)' if MUT else ''}. kappa = 1/2 and 5.41 FITTED; footings never pooled. Spec FROZEN_CRITERIA.md (origin fd167565a6).")
P(f"Rows: HUD {len(HUD)}, FRIDA {len(FR)}, S14 {len(S14)}, SPARC mrt {len(SPC)}")

# ================================================================== K0
def delta_raw(rows, a0, q0=Q0, gbar=None):
    W = np.array([r["W"] for r in rows]); q = np.array([r["q"] for r in rows]); R = np.array([r["R"] for r in rows]) * KPC
    V = KCEN * W / (2 * np.sin(np.radians(incl(q, q0)))) * 1e3; go = V * V / R
    gN = G * np.array([r["Mb"] for r in rows]) * MSUN / R ** 2 if gbar is None else np.asarray(gbar)
    return np.log10(go / gl(gN, a0))
K0 = {}
for f, a0 in A0.items():
    d = delta_raw(HUD, a0); K0[f] = float(np.median(d))
tgt = {"canonical": -0.507, "alt": -0.545}
k0ok = MUT or all(abs(K0[f] - tgt[f]) <= 0.002 for f in A0)
hiw = [float(x["D_B_can_central"]) for x in csv.DictReader(open(os.path.join(REPO, "closure_2026_11_19", "HIW1_udg_hi_width_red_team", "hiw1_table.csv"))) if x["set"] == "HUD"]
k0b = float(np.median(hiw))
P(f"\nK0 RAW10 rows recomputed: canonical {K0['canonical']:+.4f} / alt {K0['alt']:+.4f} (RAW10 -0.507 / -0.545) -> {'PASS' if k0ok else 'FAIL'}")
P(f"K0b HIW1 random-orientation central from its own table (not re-run; its run takes ~25 min): {k0b:+.4f} vs -0.647 -> {'PASS' if abs(k0b + 0.647) <= 0.01 else 'FAIL'}")
RES["K0"] = dict(raw10=K0, ok=bool(k0ok), hiw1_table_median=k0b)

# ================================================================== T1 forward model
CIG = (np.arange(200) + 0.5) / 200                          # cos i grid (isotropic = uniform)
SING = np.sqrt(1 - CIG ** 2)
TCACHE = {}
def wtab(rt, adc=True):
    k = (rt, adc)
    if k not in TCACHE:
        with contextlib.redirect_stdout(io.StringIO()):
            TCACHE[k] = H.table(rt, adc)
    return TCACHE[k]
def model_u(r, V, sig, rt, xR50, sel, q0sel=Q0, ba_mu=False):
    """returns (u grid on CIG, weights) for object r with law speed V (km/s) at R_meas."""
    if rt is None: Vf = V; T = wtab(1e-3)
    else: Vf = V / (1 - math.exp(-xR50 / rt)); T = wtab(rt)
    Wi = Vf * H.interp_T(T, CIG, sig / Vf)
    w = np.maximum(Wi, 1e-3) ** (-0.75)
    if sel.get("iso_cut"):                                   # SPARC: i >= 30 deg
        w = w * (CIG <= math.cos(math.radians(30.0)))
    if sel.get("optical") and r.get("mu0") is not None:
        qo = r.get("ba") if ba_mu else r.get("q")
        if not qo: qo = r.get("q") or r.get("ba")
        if qo:
            qi = qof(CIG, q0sel)
            mu_face = r["mu0"] - 2.5 * math.log10(max(qo, 0.05))
            s = stats.norm.cdf((mu_face + 2.5 * np.log10(qi) - 24.0) / max(r["emu"], 0.05))
            if sel.get("circ"):
                a = r["rh"] / math.sqrt(max(qo, 0.05))
                s = s * stats.norm.cdf((a * np.sqrt(qi) - 1.5) / max(r["erh"], 0.05))
            if s.sum() > 1e-6: w = w * s
    return Wi / (2 * V), w / w.sum()
def zval(u_obs, ug, w, e):
    """PIT of u_obs under the mixture of the grid with lognormal-ish measurement noise e (relative)."""
    return float(np.sum(w * stats.norm.cdf((u_obs - ug) / np.maximum(ug * e, 1e-4))))

def vlaw(r, a0, key="Mb", Rkey="R", gbar=None):
    R = r[Rkey] * KPC; gN = G * r[key] * MSUN / R ** 2 if gbar is None else gbar
    return math.sqrt(float(gl(gN, a0)) * R) / 1e3

LOGS = np.linspace(-1.2, 0.6, 181)                          # log10 s grid (V_law -> s V_law)
def zgrid(rows, Vs, Wobs, sig_of, cfg):
    Z = np.empty((len(rows), len(LOGS)))
    for j, (r, V, W) in enumerate(zip(rows, Vs, Wobs)):
        for k, ls in enumerate(LOGS):
            Vk = V * 10 ** ls
            ug, w = model_u(r, Vk, sig_of(r), cfg.get("rt"), cfg.get("xR50", {}).get(r["name"], 1.0), cfg["sel"], cfg.get("q0sel", Q0), cfg.get("ba_mu", False))
            Z[j, k] = zval(W / (2 * Vk), ug, w, r["eW"])
    return Z
def solve_s(Zm):
    """Delta_T1 = 2 log s where median z(s) = 0.5 (z falls as s rises)."""
    mz = np.median(Zm, axis=0)
    if mz[0] < 0.5: return float(2 * LOGS[0])
    if mz[-1] > 0.5: return float(2 * LOGS[-1])
    k = np.where(mz < 0.5)[0][0]
    t = (mz[k - 1] - 0.5) / (mz[k - 1] - mz[k])
    return float(2 * (LOGS[k - 1] + t * (LOGS[k] - LOGS[k - 1])))
def t1(rows, Vs, Wobs, sig_of, cfg, nb=2000):
    Z = zgrid(rows, Vs, Wobs, sig_of, cfg)
    d = solve_s(Z)
    rng = np.random.default_rng(SEED); n = len(rows)
    bs = [solve_s(Z[rng.integers(0, n, n)]) for _ in range(nb)]
    k1 = int(np.argmin(np.abs(LOGS))); z1 = Z[:, k1]
    kh = int(np.argmin(np.abs(LOGS - d / 2))); zh = Z[:, kh]
    ks1 = stats.kstest(z1, "uniform"); ksh = stats.kstest(zh, "uniform")
    ad = stats.anderson_ksamp([zh, np.linspace(0.0005, 0.9995, 2000)]) if n > 5 else None
    return dict(delta=d, ci=[float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))], n=n,
                median_z_at_law=float(np.median(z1)), ks_p_at_law=float(ks1.pvalue), ks_p_at_fit=float(ksh.pvalue),
                ad_p_at_fit=float(ad.pvalue) if ad is not None else None, z_fit=zh.tolist())

def sig_raw(st): return lambda r: math.sqrt(st * st + INST * INST)
def sig_cor(st): return lambda r: st

# HI R50 by Wang+2016 x FRIDA R50/R_HI (HIW1's recipe)
def r50hi(Mgas): return 0.5 * 10 ** (0.506 * math.log10(Mgas / 1.33) - 3.293) * H.RATIO_R50_RHI
XR50 = {r["name"]: r["R"] / r50hi(r["Mgas"]) for r in HUD + FR}
XR50.update({r["name"]: r["R_sp"] / r50hi(r["Mgas_sp"]) for r in S14})

# ================================================================== T2 disc solver
def ring_g(R, a, m, z):
    """in-plane radial pull (SI, >0 inward) at radius R (m) of rings radius a (m), mass m (kg), seen at height z (m)."""
    def phi(Rx):
        den = (Rx + a) ** 2 + z * z; k2 = 4 * a * Rx / den
        return -G * m * 2 / math.pi * special.ellipk(k2) / np.sqrt(den)
    h = 1e-4 * R
    return float(np.sum((phi(R + h) - phi(R - h)) / (2 * h)))
def disc_g(R_kpc, Sigma_fn, rmax_kpc, z_kpc, n=3000):
    a = (np.arange(n) + 0.5) * rmax_kpc / n; da = rmax_kpc / n
    m = Sigma_fn(a) * 2 * math.pi * a * da                    # Msun if Sigma in Msun/kpc^2
    return ring_g(R_kpc * KPC, a * KPC, m * MSUN, z_kpc * KPC)
def exp_disc_g(R, M, h, zf):
    S0 = M / (2 * math.pi * h * h)
    return disc_g(R, lambda a: S0 * np.exp(-a / h), 15 * h, zf * h)
def gas_g(R, Mgas, R50, shape="frida", RHI=None):
    if shape == "frida":
        x = H.XG; s = H.PMED
        f = lambda a: Mgas / (2 * math.pi * R50 ** 2) * np.interp(a / R50, x, s, right=0.0)
        return disc_g(R, f, 2.7 * R50, 0.05 * R50)
    # exponential with Sigma(R_HI) = 1 Msun/pc^2 = 1e6 Msun/kpc^2
    fh = lambda h: Mgas / (2 * math.pi * h * h) * math.exp(-RHI / h) - 1e6
    hg = brentq(fh, 0.02 * RHI, 0.5 * RHI) if fh(0.5 * RHI) > 0 else 0.5 * RHI
    return exp_disc_g(R, Mgas, hg, 0.05 * 1.678)
def wang_RHI(Mgas): return 0.5 * 10 ** (0.506 * math.log10(Mgas / 1.33) - 3.293)
def gbar_recipe(R, Ms, Mgas, ah, zst=0.30, gas="frida", RHI=None):
    g = 0.0
    if Ms > 0: g += exp_disc_g(R, Ms, ah / 1.678, zst)
    if Mgas > 0:
        if gas == "frida": g += gas_g(R, Mgas, wang_RHI(Mgas) * H.RATIO_R50_RHI)
        else: g += gas_g(R, Mgas, None, "exp", RHI if RHI else wang_RHI(Mgas))
    return g

# K2: Freeman thin exponential disc
def freeman_v2(R, M, h):
    y = R / (2 * h); S0 = M * MSUN / (2 * math.pi * (h * KPC) ** 2)
    return 4 * math.pi * G * S0 * h * KPC * y * y * (special.i0(y) * special.k0(y) - special.i1(y) * special.k1(y))
k2e = []
for x in (1, 2, 3, 4, 5, 6):
    gnum = exp_disc_g(x * 2.0, 1e9, 2.0, 0.005)
    k2e.append(gnum * x * 2.0 * KPC / freeman_v2(x * 2.0, 1e9, 2.0) - 1)
k2ok = max(abs(e) for e in k2e) <= 0.01
P(f"\nK2 disc solver vs Freeman (thin, z 0.005 h) at 1-6 h: V^2 ratio - 1 = " + ", ".join(f"{e:+.4f}" for e in k2e) + f" -> {'PASS' if k2ok else 'FAIL'}")
RES["K2"] = dict(err=k2e, ok=bool(k2ok))

# ================================================================== T1 runs
CFG_C = dict(sel=dict(optical=True), rt=None, xR50=XR50)
T1 = {}
def run_t1(lbl, rows, foot, cfg, sig_of, Wkey="W", vkw=None, Vs=None, nb=2000):
    a0 = A0[foot]
    if Vs is None: Vs = [vlaw(r, a0, **(vkw or {})) for r in rows]
    Wobs = [r[Wkey] for r in rows]
    res = t1(rows, Vs, Wobs, sig_of, cfg, nb=nb)
    T1.setdefault(lbl, {})[foot] = res
    P(f"  [{foot}] {lbl:52s} Delta_T1 {res['delta']:+.3f} [{res['ci'][0]:+.3f}, {res['ci'][1]:+.3f}]  med z at law {res['median_z_at_law']:.2f}  KS p law {res['ks_p_at_law']:.1e}  KS/AD p at fit {res['ks_p_at_fit']:.2f}/{res['ad_p_at_fit'] if res['ad_p_at_fit'] is None else round(res['ad_p_at_fit'],3)}")
    return res

# Leisman W50 for HUDs (channel-corrected, no instrument term)
for r in HUD: r["WL"] = float(LEIS[r["name"]]["W50"])
# K1 planted catalogue (aligned, selection on): W50 drawn from the central model at V = V_law, 5 % W50 noise
def plant(rows, foot, aligned=True, seed=SEED + 1, sig=6.0, raw=True, s_true=1.0):
    rng = np.random.default_rng(seed); out = []
    for r in rows:
        V = vlaw(r, A0[foot]) * s_true
        sg = math.sqrt(sig * sig + INST * INST) if raw else sig
        ug, w = model_u(r, V, sg, None, 1.0, dict(optical=True))
        j = rng.choice(len(CIG), p=w); Wt = 2 * V * ug[j] * (1 + 0.05 * rng.standard_normal())
        if aligned: ci_opt = CIG[j]
        else:
            _, wo = model_u(r, V, sg, None, 1.0, dict(optical=True)); wf = np.maximum(ug, 1e-3) ** -0.75; wf /= wf.sum()
            # optical tilt drawn from the optical selection alone; HI tilt from the flux weight alone
            wopt = wo / wf; wopt /= wopt.sum(); ci_opt = CIG[rng.choice(len(CIG), p=wopt)]
            ug2, w2 = model_u(r, V, sg, None, 1.0, dict(optical=False)); j2 = rng.choice(len(CIG), p=w2)
            Wt = 2 * V * ug2[j2] * (1 + 0.05 * rng.standard_normal())
        qn = float(np.clip(qof(ci_opt) + r["sq"] * rng.standard_normal(), 0.05, 1.0))
        x = dict(r); x.update(W=Wt, q=qn, eW=0.05)
        if r.get("mu0") is not None and r.get("q"):          # D5: the planted SB follows the planted tilt
            x["mu0"] = r["mu0"] - 2.5 * math.log10(max(r["q"], 0.05)) + 2.5 * math.log10(float(qof(ci_opt)))
        out.append(x)
    return out

P("\nK1 planted law-obeying catalogue (91 HUD rows, V = V_law, aligned, selection on, sigma_t 6 + instrument, 5 % W50 noise):")
K1 = {}
for f in A0:
    pl = plant(HUD, f)
    res = t1(pl, [vlaw(r, A0[f]) for r in pl], [r["W"] for r in pl], sig_raw(6.0), CFG_C, nb=500)
    ok = abs(res["delta"]) <= 0.03 and res["ks_p_at_law"] > 0.05
    K1[f] = dict(delta=res["delta"], ci=res["ci"], ks_p=res["ks_p_at_law"], ok=bool(ok))
    P(f"  [{f}] planted Delta_T1 {res['delta']:+.3f} [{res['ci'][0]:+.3f}, {res['ci'][1]:+.3f}], KS p at law {res['ks_p_at_law']:.2f} -> {'PASS' if ok else 'FAIL'}")
k1ok = MUT or all(K1[f]["ok"] for f in A0)
RES["K1"] = dict(rows=K1, ok=bool(k1ok))

P("\nT1 orientation-free population test (Delta_T1 = 2 log s, s scales V_law until median PIT z = 0.5):")
VARS = [("central: aligned, mu0 sel, r_e major, our W50+inst, sig 6, flat", CFG_C, sig_raw(6.0), "W"),
        ("sig_t 5", CFG_C, sig_raw(5.0), "W"), ("sig_t 8", CFG_C, sig_raw(8.0), "W"), ("sig_t 10", CFG_C, sig_raw(10.0), "W"),
        ("r_e circularised", dict(sel=dict(optical=True, circ=True), rt=None), sig_raw(6.0), "W"),
        ("HI independent of optical (flux weight only)", dict(sel=dict(optical=False), rt=None), sig_raw(6.0), "W"),
        ("no selection at all", dict(sel=dict(optical=False, noflux=True), rt=None), sig_raw(6.0), "W"),
        ("Leisman W50, no instrument", CFG_C, sig_cor(6.0), "WL"),
        ("rising curve rt 0.5 R50", dict(sel=dict(optical=True), rt=0.5, xR50=XR50), sig_raw(6.0), "W"),
        ("q0 0.2 in selection", dict(sel=dict(optical=True), rt=None, q0sel=0.2), sig_raw(6.0), "W"),
        ("q0 0.5 in selection", dict(sel=dict(optical=True), rt=None, q0sel=0.5), sig_raw(6.0), "W"),
        ("Durbala b/a for mu0_face", dict(sel=dict(optical=True), rt=None, ba_mu=True), sig_raw(6.0), "W")]
_mu = model_u
def model_u(r, V, sig, rt, xR50, sel, q0sel=Q0, ba_mu=False):      # 'noflux' switch for the no-selection bracket
    ug, w = _mu(r, V, sig, rt, xR50, sel, q0sel, ba_mu)
    if sel.get("noflux"):
        Wi = ug * 2 * V; w = w / np.maximum(Wi, 1e-3) ** (-0.75); w = w / w.sum()
    return ug, w
for f in A0:
    for lbl, cfg, sg, wk in VARS:
        run_t1("HUD " + lbl, HUD, f, cfg, sg, Wkey=wk, nb=2000 if lbl.startswith("central") else 600)
# FRIDA (Leisman W50, no instrument), S14 (our W50 + instrument; SPARC D central; our D bracket)
for f in A0:
    run_t1("FRIDA central (Leisman W50, sig 6)", FR, f, CFG_C, sig_cor(6.0))
    run_t1("FRIDA HI independent", FR, f, dict(sel=dict(optical=False), rt=None), sig_cor(6.0))
    cfgS = dict(sel=dict(iso_cut=True), rt=None)
    run_t1("S14 central (SPARC D, i >= 30, flux weight)", S14, f, cfgS, sig_raw(6.0), vkw=dict(key="Mb_sp", Rkey="R_sp"))
    run_t1("S14 our D", S14, f, cfgS, sig_raw(6.0))

# S175 method control: u = V_last sin i / V_law(R_last, rotmod g_bar); cos i uniform on i >= 30
def sparc_rows():
    rows = []
    for nm, s in SPC.items():
        if s["Q"] > 2 or s["inc"] < 30: continue
        p = os.path.join(DATA, "sparc_data", nm + "_rotmod.dat")
        if not os.path.exists(p): continue
        a = np.atleast_2d(np.loadtxt(p, comments="#"))
        rows.append(dict(name=nm, a=a, s=s))
    return rows
SR = sparc_rows()
P(f"\nS175 method control (Q <= 2, i >= 30: n {len(SR)}):")
S175T1 = {}
for f, a0 in A0.items():
    zs = []; Vlaw = []; uo = []
    for x in SR:
        R, Vo, eV, Vg, Vd, Vb = x["a"][-1, :6]
        gb = (Vg * abs(Vg) + 0.5 * Vd * Vd + 0.7 * Vb * Vb) * 1e6 / (R * KPC)
        Vl = math.sqrt(float(gl(gb, a0)) * R * KPC) / 1e3
        Vlaw.append(Vl); uo.append((Vo * math.sin(math.radians(x["s"]["inc"])), max(eV / Vo, 0.03)))
    sel = CIG <= math.cos(math.radians(30.0)); w = sel / sel.sum()
    Z = np.empty((len(SR), len(LOGS)))
    for j, (Vl, (vp, e)) in enumerate(zip(Vlaw, uo)):
        for k, ls in enumerate(LOGS):
            Z[j, k] = zval(vp / (Vl * 10 ** ls), SING, w, e)
    d = solve_s(Z); rng = np.random.default_rng(SEED)
    bs = [solve_s(Z[rng.integers(0, len(SR), len(SR))]) for _ in range(1000)]
    ok = abs(d) <= 0.10
    S175T1[f] = dict(delta=d, ci=[float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))], ok=bool(ok), n=len(SR))
    P(f"  [{f}] S175 Delta_T1 {d:+.3f} [{S175T1[f]['ci'][0]:+.3f}, {S175T1[f]['ci'][1]:+.3f}] -> {'PASS' if ok else 'FAIL'} (|Delta_T1| <= 0.10)")
RES["S175_T1"] = S175T1

# ================================================================== T2
P("\nT2 enclosed mass: thin gas disc (FRIDA median profile, Wang R50) + thick stellar exponential (z 0.30 h), at R_meas:")
def t2_rows(rows, Mskey="Ms", Mgkey="Mgas", Rkey="R", ahkey="ah", **kw):
    return [gbar_recipe(r[Rkey], r[Mskey], r[Mgkey], r[ahkey], **kw) for r in rows]
T2 = {}
GB = {}
GB["HUD central"] = t2_rows(HUD)
GB["HUD gas exponential Sigma(R_HI)=1"] = t2_rows(HUD, gas="exp")
GB["HUD stars z 0.15 h"] = t2_rows(HUD, zst=0.15)
GB["HUD stars z 0.5 h"] = t2_rows(HUD, zst=0.5)
pm = np.array([G * r["Mb"] * MSUN / (r["R"] * KPC) ** 2 for r in HUD])
for lbl, gb in GB.items():
    gb = np.array(gb)
    for f, a0 in A0.items():
        d = delta_raw(HUD, a0, gbar=gb); T2.setdefault(lbl, {})[f] = dict(median=float(np.median(d)), per=d.tolist())
    P(f"  {lbl:40s} g_bar(disc)/g_bar(point) median {np.median(gb / pm):.3f}; Delta median can {T2[lbl]['canonical']['median']:+.3f} / alt {T2[lbl]['alt']['median']:+.3f}")
# HUD bootstrap of the central T2
def boot_med(v, nb=2000):
    v = np.asarray(v); rng = np.random.default_rng(SEED); m = [np.median(v[rng.integers(0, len(v), len(v))]) for _ in range(nb)]
    return [float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))]
for f in A0: T2["HUD central"][f]["ci"] = boot_med(T2["HUD central"][f]["per"])
# FRIDA: Wang recipe and FRIDA's own measured profile
gbF = np.array(t2_rows(FR, ahkey="rh"))
gbFown = []
for r in FR:
    nm = r["name"]; Rr, Sg = H.SIG[nm]; R50 = H.T2[nm][7]
    Mg = r["Mgas"]; norm = H.TRAPZ(Sg * Rr, Rr) * 2 * math.pi
    fn = lambda a, Rr=Rr, Sg=Sg, norm=norm, Mg=Mg: Mg / norm * np.interp(a, Rr, Sg, right=0.0)
    gbFown.append(exp_disc_g(r["R"], r["Ms"], r["rh"] / 1.678, 0.30) + disc_g(r["R"], fn, Rr[-1] * 1.02, 0.05 * R50))
pmF = np.array([G * r["Mb"] * MSUN / (r["R"] * KPC) ** 2 for r in FR])
for lbl, gb in (("FRIDA central (Wang)", gbF), ("FRIDA own Sigma_HI profile", np.array(gbFown))):
    for f, a0 in A0.items():
        go = np.array([r["gobs"] for r in FR])
        d = np.log10(go / gl(gb, a0)); T2.setdefault(lbl, {})[f] = dict(median=float(np.median(d)), per=d.tolist())
    P(f"  {lbl:40s} g_bar(disc)/g_bar(point) median {np.median(gb / pmF):.3f}; Delta median can {T2[lbl]['canonical']['median']:+.3f} / alt {T2[lbl]['alt']['median']:+.3f}"
      f"  (point mass {np.median([r['Dc']['canonical'] for r in FR]):+.3f} / {np.median([r['Dc']['alt'] for r in FR]):+.3f})")
# S14 (SPARC D central, our D bracket)
for lbl, kw in (("S14 central (SPARC D)", dict(Mskey="Ms_sp", Mgkey="Mgas_sp", Rkey="R_sp", ahkey="ah_sp")), ("S14 our D", {})):
    gb = np.array(t2_rows(S14, **kw))
    Rk = kw.get("Rkey", "R"); Mk = "Mb_sp" if kw else "Mb"
    pmS = np.array([G * r[Mk] * MSUN / (r[Rk] * KPC) ** 2 for r in S14])
    for f, a0 in A0.items():
        W = np.array([r["W"] for r in S14]); q = np.array([r["q"] for r in S14]); R = np.array([r[Rk] for r in S14]) * KPC
        V = KCEN * W / (2 * np.sin(np.radians(incl(q)))) * 1e3; go = V * V / R
        d = np.log10(go / gl(gb, a0)); d0 = np.log10(go / gl(pmS, a0))
        T2.setdefault(lbl, {})[f] = dict(median=float(np.median(d)), point=float(np.median(d0)))
    P(f"  {lbl:40s} g_bar(disc)/g_bar(point) median {np.median(gb / pmS):.3f}; Delta median can {T2[lbl]['canonical']['median']:+.3f} (point {T2[lbl]['canonical']['point']:+.3f}) / alt {T2[lbl]['alt']['median']:+.3f} (point {T2[lbl]['alt']['point']:+.3f})")
# AGC 114905 (Leisman-recipe baryons, RAW_CUBE g_obs)
h = C._all_huds()["AGC 114905"]
gbA = gbar_recipe(AGC["R_kpc"], h["Mstar"], h["Mgas"], h["rh"])
T2["AGC 114905"] = {f: dict(point=AGC["D"][f] if not MUT else float(np.log10(AGC["gobs"] / gl(AGC["gbar"], a0))),
                            disc=float(np.log10(AGC["gobs"] / gl(gbA, a0)))) for f, a0 in A0.items()}
P(f"  AGC 114905: g_bar(disc)/g_bar(point) {gbA / AGC['gbar']:.3f}; Delta can {T2['AGC 114905']['canonical']['point']:+.3f} -> {T2['AGC 114905']['canonical']['disc']:+.3f}; alt {T2['AGC 114905']['alt']['point']:+.3f} -> {T2['AGC 114905']['alt']['disc']:+.3f}")

# S175 like for like: recipe g_bar vs rotmod g_bar at every radius
P("\nT2 SPARC like for like (S175, all points; recipe from M_star = 0.5 L36, 1.33 M_HI, Rdisk, Wang R_HI):")
S175T2 = {}
for f, a0 in A0.items():
    rr = {"rotmod": [], "recipe": [], "recipe measured R_HI exp": [], "point mass at R": []}
    for x in SR:
        s = x["s"]; Ms = 0.5 * s["L"] * 1e9; Mg = 1.33 * s["MHI"] * 1e9
        for row in x["a"]:
            R, Vo, eV, Vg, Vd, Vb = row[:6]
            if R <= 0 or Vo <= 0: continue
            go = Vo * Vo * 1e6 / (R * KPC)
            gr = (Vg * abs(Vg) + 0.5 * Vd * Vd + 0.7 * Vb * Vb) * 1e6 / (R * KPC)
            rr["rotmod"].append(math.log10(go / gl(max(gr, 1e-16), a0)))
            g1 = gbar_recipe(R, Ms, Mg, 1.678 * s["Rdisk"]) if Mg > 0 else exp_disc_g(R, Ms, s["Rdisk"], 0.30)
            rr["recipe"].append(math.log10(go / gl(g1, a0)))
            if s["RHI"] > 0 and Mg > 0:
                g2 = exp_disc_g(R, Ms, s["Rdisk"], 0.30) + gas_g(R, Mg, None, "exp", s["RHI"])
                rr["recipe measured R_HI exp"].append(math.log10(go / gl(g2, a0)))
            gp = G * (Ms + Mg) * MSUN / (R * KPC) ** 2
            rr["point mass at R"].append(math.log10(go / gl(gp, a0)))
    base = float(np.std(rr["rotmod"])); line = max(0.066, base * 0.066 / 0.0563); med0 = float(np.median(rr["rotmod"]))
    S175T2[f] = {}
    for k, v in rr.items():
        v = np.array(v); rms = float(np.sqrt(np.mean((v - np.mean(v)) ** 2))); md = float(np.median(v))
        within = rms <= line and abs(md - med0) <= 0.05
        S175T2[f][k] = dict(rms=rms, median=md, n=len(v), within=bool(within))
        P(f"  [{f}] {k:28s} n {len(v):5d}  rms {rms:.4f}  median {md:+.3f}  (line {line:.4f}, rotmod median {med0:+.3f}) -> {'WITHIN' if within else 'OUTSIDE'}")
RES["S175_T2"] = S175T2

# ================================================================== T1 + T2 combined
P("\nT1 + T2 (orientation-free with the disc g_bar):")
for f, a0 in A0.items():
    Vs = [vlaw(r, a0, gbar=g) for r, g in zip(HUD, GB["HUD central"])]
    run_t1("HUD T1+T2 central", HUD, f, CFG_C, sig_raw(6.0), Vs=Vs)
    VsF = [vlaw(r, a0, gbar=g) for r, g in zip(FR, gbF)]
    run_t1("FRIDA T1+T2", FR, f, CFG_C, sig_cor(6.0), Vs=VsF, nb=1000)
    gbS = t2_rows(S14, Mskey="Ms_sp", Mgkey="Mgas_sp", Rkey="R_sp", ahkey="ah_sp")
    VsS = [vlaw(r, a0, Rkey="R_sp", gbar=g) for r, g in zip(S14, gbS)]
    run_t1("S14 T1+T2 (SPARC D)", S14, f, dict(sel=dict(iso_cut=True), rt=None), sig_raw(6.0), Vs=VsS, nb=1000)

# ================================================================== T3
P("\nT3 axis-ratio trend (Spearman rho(Delta, q); binned medians q <0.45 / 0.45-0.60 / 0.60-0.75 / 0.75-0.90 / >=0.90):")
qv = np.array([r["q"] for r in HUD]); BINS = [0, 0.45, 0.60, 0.75, 0.90, 1.01]
def binmed(d):
    return [(float(np.median(d[(qv >= lo) & (qv < hi)])) if ((qv >= lo) & (qv < hi)).sum() else float("nan"), int(((qv >= lo) & (qv < hi)).sum())) for lo, hi in zip(BINS[:-1], BINS[1:])]
T3 = {}
for f, a0 in A0.items():
    for mm, gb in (("point", None), ("T2 disc", np.array(GB["HUD central"]))):
        for q0 in (0.30, 0.40, 0.50, 0.60):
            d = delta_raw(HUD, a0, q0=q0, gbar=gb); rho, p = stats.spearmanr(d, qv)
            rem = abs(rho) < 0.15 and p > 0.05
            T3[f"{f}|{mm}|{q0}"] = dict(rho=float(rho), p=float(p), removed=bool(rem), median=float(np.median(d)), bins=binmed(d))
            P(f"  [{f}] {mm:7s} q0 {q0:.2f}: rho {rho:+.3f} (p {p:.1e}) -> {'REMOVED' if rem else 'TREND STAYS'}; median {np.median(d):+.3f}; bins " +
              " / ".join(f"{m:+.2f} (n {n})" for m, n in binmed(d)))
# extension: rho(u, q) observed vs aligned / independent simulations
P("\nT3 extension: rho(u, q), u = W50 / 2 V_law (no inclination used); aligned vs independent HI-optical simulations (200 each):")
EXT = {}
for f, a0 in A0.items():
    Vl = np.array([vlaw(r, a0) for r in HUD]); u = np.array([r["W"] for r in HUD]) / (2 * Vl)
    ro = float(stats.spearmanr(u, qv)[0])
    sfit = 10 ** (T1["HUD central: aligned, mu0 sel, r_e major, our W50+inst, sig 6, flat"][f]["delta"] / 2)
    sims = {}
    for al in (True, False):
        rs = []; rq = []
        for k in range(200):
            pl = plant(HUD, f, aligned=al, seed=SEED + 100 + k, s_true=sfit)
            uu = np.array([r["W"] for r in pl]) / (2 * Vl); qq = np.array([r["q"] for r in pl])
            rs.append(stats.spearmanr(uu, qq)[0])
            dd = delta_raw(pl, a0); rq.append(stats.spearmanr(dd, qq)[0])
        sims["aligned" if al else "independent"] = dict(rho_u=[float(np.percentile(rs, 2.5)), float(np.median(rs)), float(np.percentile(rs, 97.5))],
                                                        rho_delta=[float(np.percentile(rq, 2.5)), float(np.median(rq)), float(np.percentile(rq, 97.5))])
    rd = T3[f"{f}|point|0.3"]["rho"]
    EXT[f] = dict(rho_u_obs=ro, rho_delta_obs=rd, sims=sims,
                  in_aligned=bool(sims["aligned"]["rho_u"][0] <= ro <= sims["aligned"]["rho_u"][2]),
                  in_independent=bool(sims["independent"]["rho_u"][0] <= ro <= sims["independent"]["rho_u"][2]))
    P(f"  [{f}] observed rho(u, q) {ro:+.3f}; aligned 95 % [{sims['aligned']['rho_u'][0]:+.3f}, {sims['aligned']['rho_u'][2]:+.3f}] (median {sims['aligned']['rho_u'][1]:+.3f});"
      f" independent [{sims['independent']['rho_u'][0]:+.3f}, {sims['independent']['rho_u'][2]:+.3f}] (median {sims['independent']['rho_u'][1]:+.3f})"
      f" -> inside aligned: {EXT[f]['in_aligned']}, inside independent: {EXT[f]['in_independent']}")
    P(f"  [{f}] observed rho(Delta, q) {rd:+.3f}; aligned sims [{sims['aligned']['rho_delta'][0]:+.3f}, {sims['aligned']['rho_delta'][2]:+.3f}];"
      f" independent sims [{sims['independent']['rho_delta'][0]:+.3f}, {sims['independent']['rho_delta'][2]:+.3f}]")
RES["T3_ext"] = EXT
# FRIDA: Delta(i_HI) vs Durbala b/a; i_opt(b/a) vs i_HI
fb = [(r["ba"], r["iHI"], r["Dc"]["canonical"]) for r in FR if r["ba"]]
if len(fb) >= 4:
    ba, ih, dc = map(np.array, zip(*fb)); iop = incl(ba)
    P(f"\nFRIDA (n {len(fb)} with Durbala b/a): rho(Delta(i_HI), b/a) {stats.spearmanr(dc, ba)[0]:+.2f} (p {stats.spearmanr(dc, ba)[1]:.2f});"
      f" rho(i_opt(b/a, q0 0.3), i_HI) {stats.spearmanr(iop, ih)[0]:+.2f} (p {stats.spearmanr(iop, ih)[1]:.2f}); median i_opt - i_HI {np.median(iop - ih):+.1f} deg")
    P("  per galaxy (b/a, i_opt, i_HI): " + "; ".join(f"{r['name']} {r['ba']:.2f} {float(incl(r['ba'])):.0f} {r['iHI']:.0f}" for r in FR if r["ba"]))
    RES["T3_frida"] = dict(n=len(fb), rho_delta_ba=float(stats.spearmanr(dc, ba)[0]), rho_iopt_ihi=float(stats.spearmanr(iop, ih)[0]),
                           med_iopt_minus_ihi=float(np.median(iop - ih)))
iso_med = 60.0
P(f"FRIDA i_HI median {np.median([r['iHI'] for r in FR]):.0f} deg (isotropic median 60; n {len(FR)})")

# ================================================================== LCDM like for like
P("\nLCDM on the same rows (LCU1 machinery, read-only): point mass (LAW2) -> T2 disc g_bar; T1 orientation-free with V_LCDM:")
def lobj(r, gb, gobs):
    HS = {o["name"]: o["s"] for o in LC["HOBJ"]}
    return dict(name=r["name"], R=np.array([r["R"]]), gbar=np.array([gb]), gobs=np.array([gobs]), lMs=math.log10(max(r["Ms"], 1e3)),
                lMHI=math.log10(max(r["Mgas"] / 1.33, 1e3)), lMb=math.log10(r["Mb"]), rh=max(r.get("rh", r["ah"]), 0.05), s=HS.get(r["name"], 0.20))
LCD = {}
goH = [float(10 ** d) * float(gl(G * r["Mb"] * MSUN / (r["R"] * KPC) ** 2, A0["canonical"])) for r, d in zip(HUD, delta_raw(HUD, A0["canonical"]))]
for combo in [(a, b) for a in ("R1", "R2", "R3", "R4") for b in ("NFW", "DC14")]:
    rel, prof = combo; row = {}
    for lbl, gbs in (("point", [G * r["Mb"] * MSUN / (r["R"] * KPC) ** 2 for r in HUD]), ("disc", GB["HUD central"])):
        objs = [lobj(r, g, go) for r, g, go in zip(HUD, gbs, goH)]
        with contextlib.redirect_stdout(io.StringIO()):
            res, dr, ref = LC["run_lcdm"](objs, rel, prof, {}, 11)
        row[lbl] = float(res["median"]); row[lbl + "_ref"] = ref
    # T1 with V_LCDM (point-mass baryons), central configuration
    Vs = [math.sqrt(10 ** lg * r["R"] * KPC) / 1e3 for r, lg in zip(HUD, row["point_ref"])]
    tt = t1(HUD, Vs, [r["W"] for r in HUD], sig_raw(6.0), CFG_C, nb=400)
    LCD[f"{rel}+{prof}"] = dict(point=row["point"], disc=row["disc"], T1=tt["delta"], T1_ci=tt["ci"])
    P(f"  {rel}+{prof}: HUD point {row['point']:+.3f} -> disc {row['disc']:+.3f}; orientation-free Delta_T1 {tt['delta']:+.3f} [{tt['ci'][0]:+.3f}, {tt['ci'][1]:+.3f}]")
RES["LCDM"] = LCD

# ================================================================== words
CEN = "HUD central: aligned, mu0 sel, r_e major, our W50+inst, sig 6, flat"
rec = {}
for lbl, v in T1.items():
    if lbl.startswith("HUD"): rec["T1 " + lbl[4:]] = {f: v[f]["delta"] for f in A0}
for lbl in ("HUD central", "HUD gas exponential Sigma(R_HI)=1", "HUD stars z 0.15 h", "HUD stars z 0.5 h"):
    rec["T2 " + lbl[4:]] = {f: T2[lbl][f]["median"] for f in A0}
for f in A0:
    for q0 in (0.4, 0.5, 0.6):
        rec.setdefault(f"T3 q0 {q0}", {})[f] = T3[f"{f}|point|{q0}"]["median"]
s14ok = {f: abs(T1["S14 central (SPARC D, i >= 30, flux weight)"][f]["delta"]) <= 0.10 for f in A0}
s175ok = {f: S175T2[f]["recipe"]["within"] for f in A0}
best = max(rec.items(), key=lambda kv: min(kv[1][f] - K0[f] for f in A0))
moves = {k: min(v[f] - K0[f] for f in A0) for k, v in rec.items()}
crosses = [k for k, v in rec.items() if all(v[f] >= -0.10 for f in A0)]
def cond_ok(k):
    if "T1+T2" in k: return all(s14ok.values()) and all(s175ok.values())
    if k.startswith("T1"): return all(s14ok.values())
    if k.startswith("T2"): return all(s175ok.values()) and all(T3[f"{f}|T2 disc|0.3"]["removed"] for f in A0)
    if k.startswith("T3"): return all(T3[f"{f}|point|{k.split()[-1]}"]["removed"] for f in A0)
    return False
art = [k for k in crosses if cond_ok(k)]
if art: W = "GEOMETRY / MASS-MODEL ARTEFACT"
elif any(m >= 0.10 for m in moves.values()): W = "PARTIAL"
else: W = "GRAVITY-SIDE"
allc = k0ok and k1ok and k2ok
P("\nRecipes (HUD central, canonical / alt; move from K0 on the weaker footing):")
for k, v in rec.items():
    P(f"  {k:62s} {v['canonical']:+.3f} / {v['alt']:+.3f}  move {moves[k]:+.3f}{'  crosses -0.10' if k in crosses else ''}{'  (conditions met)' if k in art else ''}")
P(f"S14 T1 within 0.10: {s14ok}; S175 T2 recipe within G10a line: {s175ok}")
P(f"\nWORD (HUD, both footings): {W}{'' if allc else '  [controls not all passing: NOT EVALUABLE]'}; largest move: {max(moves, key=moves.get)} ({max(moves.values()):+.3f})")
RES.update(T1={k: {f: {kk: vv for kk, vv in v[f].items() if kk != 'z_fit'} for f in v} for k, v in T1.items()},
           T2={k: {f: {kk: vv for kk, vv in v[f].items() if kk != 'per'} for f in v} if isinstance(v, dict) else v for k, v in T2.items()},
           T3=T3, recipes=rec, moves=moves, crosses=crosses, artefact=art, word=W, controls_pass=bool(allc))
sfx = "_MUTATE" if MUT else ""
json.dump(RES, open(os.path.join(HERE, f"ori1{sfx}.json"), "w"), indent=1, default=lambda x: x.tolist() if hasattr(x, "tolist") else float(x))
open(os.path.join(HERE, f"ori1{sfx}.out"), "w").write("\n".join(OUT) + "\n")
P("\nkappa = 1/2 and 5.41 FITTED. Adopts nothing; changes no gate word.")
