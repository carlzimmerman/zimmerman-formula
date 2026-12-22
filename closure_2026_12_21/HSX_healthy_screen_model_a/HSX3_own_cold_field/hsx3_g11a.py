#!/usr/bin/env python3
"""HSX3 G11a (CANDIDATES.md section 4): KRR B2_ISO1 (line 73.68) via FREECOLD's harness, exec'd read-only up to its K0 section
exactly as DCS1's dcs1_g11a.py does (its HERE becomes this folder; nothing is written elsewhere).
Arms:
  DL  : S1 control, DCS1's L-all dust (NFW M200 = 6.41 M_b, Duffy c, z 0.3, truncated at R200); must give DCS1's 1831.8 / 2514.5
  LAW : bare law on the point baryons (DCS1's 127.0 / 95.1)
  CAI : C-a statics, INFORMATION ONLY (D2): constant stiffness s_inf = v_s^2 / (100 rho_crit0, h 0.7) inside r_ta (DCS1's U
        turnaround radius), n = (Phi(r_ta) - Phi(r)) / s_inf with the law of baryons + cold, v_s from hsx3_g13a.json's scan
        (every v_s that passes G13a on both footings; else the one closest to passing)
    nice -n 10 python3 -B hsx3_g11a.py   -> hsx3_g11a.json / .out
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math
os.environ.pop("MUTATE", None)                                     # FREECOLD reads MUTATE; this script never plants its claims
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
FC = os.path.join(REPO, "deepseek_push", "AGENTS_2026_12_10", "FREECOLD", "fc_model.py")
src = open(FC).read(); cut = src.index("# ===================================================================== 2. K0")
NS0 = {"__file__": os.path.abspath(__file__), "__name__": "fc_model_exec"}
exec(compile(src[:cut], FC, "exec"), NS0)
np = NS0["np"]; NS = NS0["NS"]; FOOTS = NS0["FOOTS"]; P = NS0["P"]; check = NS0["check"]
nfw_pars, m_nfw, M3_BASE, NCNT, vec, g_krr = NS0["nfw_pars"], NS0["m_nfw"], NS0["M3_BASE"], NS0["NCNT"], NS0["vec"], NS0["g_krr"]
G_SI, MSUN, MPC = NS0["G_SI"], NS0["MSUN"], NS0["MPC"]
X = 5.41; ZMOD = 0.3; A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; OB = 0.0493
RHOC70 = 3 * (70e3 / MPC) ** 2 / (8 * math.pi * G_SI)
def rta_mpc(Mb): return (3 * (1 + X) * Mb * MSUN / (4 * math.pi * 9 * math.pi ** 2 / 16 * (1 + X) * OB * RHOC70)) ** (1 / 3) / MPC
RGRID = np.geomspace(1e-4, 50.0, 1500)
_cache = {}
def cai_profile(f_, Mb, vs):
    key = (f_, round(math.log10(Mb), 9), vs)
    if key in _cache: return _cache[key]
    a0 = A0[f_]; sinf = (vs * 1e3) ** 2 / (100 * RHOC70); rr = RGRID * MPC; rt = rta_mpc(Mb) * MPC; ins = rr < rt; Mc = np.zeros_like(rr); ok = True
    law = lambda S: 0.5 * S + np.sqrt(0.25 * S * S + a0 * S)
    for it in range(400):
        g = law(G_SI * (Mb * MSUN + Mc) / rr ** 2); seg = 0.5 * (g[1:] + g[:-1]) * np.diff(rr); cum = np.concatenate([[0.0], np.cumsum(seg)])
        n = np.where(ins, float(np.interp(rt, rr, cum)) - cum, 0.0) / sinf; dm = 4 * math.pi * rr ** 2 * n
        Mn = np.concatenate([[0.0], np.cumsum(0.5 * (dm[1:] + dm[:-1]) * np.diff(rr))]) + 4 * math.pi / 3 * rr[0] ** 3 * n[0]
        if not np.all(np.isfinite(Mn)) or Mn[-1] > 1e6 * Mb * MSUN: ok = False; break
        d = float(np.max(np.abs(Mn - Mc)) / (np.max(Mn) + Mb * MSUN)); Mc = 0.5 * Mc + 0.5 * Mn
        if d < 1e-9 and it > 5: break
    else: ok = False
    g = law(G_SI * (Mb * MSUN + Mc) / rr ** 2); Meff = rr ** 2 * g / G_SI / MSUN; _cache[key] = (Meff, ok, float(np.interp(rt, rr, Mc)) / (Mb * MSUN)); return _cache[key]
FAILED = []
def M3_arm(arm, vs=None):
    def M3(f_, Mb, z, k=3, sup="R6cX", mult_=1.0, t1=False):
        a0 = A0[f_]
        if arm == "CAI":
            Meff, ok, fr = cai_profile(f_, Mb, vs)
            if not ok: FAILED.append((f_, Mb))
            return lambda r: np.interp(np.asarray(r, float), RGRID, Meff, left=Meff[0], right=Meff[-1] * 1.0) if np.ndim(r) else float(np.interp(r, RGRID, Meff))
        M200 = (1 + X) * Mb; c, R200 = nfw_pars(M200, ZMOD); rs = R200 / c; mn = float(m_nfw(c))
        def nu(M, r):
            r = np.asarray(r, float); M = np.asarray(M, float)
            with np.errstate(divide="ignore", invalid="ignore"):
                y = np.where(r > 0, G_SI * M * MSUN / np.maximum(r * MPC, 1e-300) ** 2 / a0, np.inf)
                return np.where(np.isfinite(y) & (y > 0), 0.5 + np.sqrt(0.25 + 1.0 / np.maximum(y, 1e-300)), 1.0)
        def M(r):
            r = np.asarray(r, float)
            if arm == "DL": MN = Mb + X * Mb * m_nfw(np.minimum(r, R200) / rs) / mn; return MN * nu(MN, r)
            return Mb * nu(Mb, r) + 0.0 * r
        return M
    return M3
def build(f, M3, lab="B2_ISO1"):
    NS["NCNT"] = NCNT[lab]; NS["M3_formB"] = M3; NS["_cache"].clear()
    try: return NS["components"]("B", f, 3, "central", "R6cX")
    finally: NS["M3_formB"] = M3_BASE; NS["_cache"].clear()
RES = dict(arms={})
REF = {"canonical": 199.11175882823207, "alt": 195.8266541520}
for f in FOOTS:
    gk = g_krr(vec(build(f, M3_BASE)))["chi2"]; check(f"K0_KRR_B2_ISO1|{f}", abs(gk / REF[f] - 1) <= 1e-9, f"{gk:.6f} vs {REF[f]:.6f}", "rel <= 1e-9"); RES.setdefault("K0", {})[f] = gk
gj = json.load(open(os.path.join(HERE, "hsx3_g13a.json")))
fin = lambda row: all(np.isfinite(z) for f in FOOTS for z in row[f]["Z"].values())
VSP = [int(v) for v, row in gj["scan"].items() if fin(row) and all(row[f]["passes"] for f in FOOTS)]
if not VSP: VSP = [int(min((v for v, row in gj["scan"].items() if fin(row)), key=lambda v: max(abs(z) for f in FOOTS for z in gj["scan"][v][f]["Z"].values())))]
ARMS = [("DL", None), ("LAW", None)] + [("CAI", v) for v in VSP]
for arm, vs in ARMS:
    for f in FOOTS:
        FAILED.clear(); g = g_krr(vec(build(f, M3_arm(arm, vs)))); nm = arm + (str(vs) if vs else "")
        RES["arms"].setdefault(nm, {})[f] = dict(chi2=g["chi2"], passes=bool(g["chi2"] <= 73.68), no_equilibrium=len(FAILED))
        P(f"  {nm:8s} [{f:9s}] KRR B2_ISO1 chi2 {g['chi2']:9.2f} (line 73.68; form B {REF[f]:.1f})" + (f"; {len(FAILED)} bodies without a static equilibrium" if FAILED else ""))
okc = all(abs(RES["arms"]["DL"][f]["chi2"] - {"canonical": 1831.8, "alt": 2514.5}[f]) < 0.2 for f in FOOTS)
check("S1_control_G11a", okc, "DL reproduces DCS1's 1831.8 / 2514.5", "|d| < 0.2")
ok = all(v["pass_"] for v in NS0["CHECKS"].values()); RES["checks_pass"] = ok
json.dump(RES, open(os.path.join(HERE, "hsx3_g11a.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "hsx3_g11a.out"), "w").write("\n".join(NS0["OUT"]) + "\n")
sys.exit(0 if ok else 1)
