#!/usr/bin/env python3
"""DCS1 G11a (FROZEN_CRITERIA.md section 3): the decoupled cold sector on G11a's KiDS group lensing.
FREECOLD's fc_model.py (deepseek_push/AGENTS_2026_12_10/FREECOLD/) is exec'd read-only up to its K0 section: the
committed G11a harness (MASTER_CHARGE mc_g11a.py, KRR1 B21 48 points, line 73.68), RAW11's raw K1000 D7 grader (line
68.71), both baselines B1_FBR1 / B2_ISO1, both footings. Its HERE becomes this folder; nothing is written elsewhere.
Arms (M3 replaced, every body the rule-5 bookkeeping builds rebuilt with it, as FREECOLD does):
  DL  L-all : M_N = M_b + X M_b m(min(r, R200)/r_s)/m(c),  M = M_N nu(G M_N / (r^2 a0))
  DB  L-bar : M = M_b nu(G M_b / (r^2 a0)) + X M_b m(min(r, R200)/r_s)/m(c)
  LAW (information): M = M_b nu(G M_b / (r^2 a0)) (point baryons, the bare algebraic law)
NFW: M200 = (1 + X) M_b, X = 5.41, Duffy c (FREECOLD's nfw_pars, z 0.3, h 0.7). MUTATE: DL with dust x 0 == LAW exactly.
    nice -n 15 python3 -B dcs1_g11a.py   -> dcs1_g11a.json / .out
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math, time
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
FC = os.path.join(REPO, "deepseek_push", "AGENTS_2026_12_10", "FREECOLD", "fc_model.py")
src = open(FC).read(); cut = src.index("# ===================================================================== 2. K0")
NS0 = {"__file__": os.path.abspath(__file__), "__name__": "fc_model_exec"}
exec(compile(src[:cut], FC, "exec"), NS0)
np = NS0["np"]; NS = NS0["NS"]; FOOTS = NS0["FOOTS"]; GROUPS = NS0["GROUPS"]; P = NS0["P"]; check = NS0["check"]
nfw_pars, m_nfw, M3_BASE, NCNT, vec, g_krr, g_raw = NS0["nfw_pars"], NS0["m_nfw"], NS0["M3_BASE"], NS0["NCNT"], NS0["vec"], NS0["g_krr"], NS0["g_raw"]
G_SI, MSUN, MPC = NS0["G_SI"], NS0["MSUN"], NS0["MPC"]
X = 5.41; ZMOD = 0.3; A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
def M3_dcs(arm, mult=1.0):
    def M3(f_, Mb, z, k=3, sup="R6cX", mult_=1.0, t1=False):
        a0 = A0[f_]; M200 = (1 + X) * Mb; c, R200 = nfw_pars(M200, ZMOD); rs = R200 / c; mn = float(m_nfw(c))
        def nu(M, r):
            r = np.asarray(r, float); M = np.asarray(M, float)
            with np.errstate(divide="ignore", invalid="ignore"):
                y = np.where(r > 0, G_SI * M * MSUN / np.maximum(r * MPC, 1e-300) ** 2 / a0, np.inf)
                return np.where(np.isfinite(y) & (y > 0), 0.5 + np.sqrt(0.25 + 1.0 / np.maximum(y, 1e-300)), 1.0)
        def M(r):
            r = np.asarray(r, float); dust = mult * X * Mb * m_nfw(np.minimum(r, R200) / rs) / mn
            if arm == "DL": MN = Mb + dust; return MN * nu(MN, r)
            if arm == "DB": return Mb * nu(Mb, r) + dust
            if arm == "LAW": return Mb * nu(Mb, r) + 0.0 * r
            raise ValueError(arm)
        return M
    return M3
def build_f(lab, f, M3):
    NS["NCNT"] = NCNT[lab]; NS["M3_formB"] = M3; NS["_cache"].clear()
    try: return NS["components"]("B", f, 3, "central", "R6cX")
    finally: NS["M3_formB"] = M3_BASE; NS["_cache"].clear()
RES = dict(lane="DCS1", part="G11a", k0={}, arms={}, mutate={}, words={})
P("\n=== K0: the record's G11a numbers (FREECOLD's REF), exact ===")
REF = {("B1_FBR1", "canonical"): 319.0076962026908, ("B1_FBR1", "alt"): 316.8995892535,
       ("B2_ISO1", "canonical"): 199.11175882823207, ("B2_ISO1", "alt"): 195.8266541520}
for (lab, f), ref in REF.items():
    g = g_krr(vec(build_f(lab, f, M3_BASE))); rel = abs(g["chi2"] / ref - 1); RES["k0"][f"{lab}|{f}"] = g["chi2"]
    check(f"K0_KRR_{lab}|{f}", rel <= 1e-9, f"{g['chi2']:.10f} vs {ref:.10f}", "rel <= 1e-9")
P("\n=== DCS arms: KRR (line 73.68) and raw D7 (line 68.71) ===")
V = {}
for lab in ("B1_FBR1", "B2_ISO1"):
    for f in FOOTS:
        for arm in ("LAW", "DL", "DB"):
            m = vec(build_f(lab, f, M3_dcs(arm))); g = g_krr(m); V[(lab, f, arm)] = m
            row = dict(krr_chi2=g["chi2"], krr_pass=bool(g["chi2"] <= 73.68), groups={gg: dict(logA=g[gg]["logA"], nsig=g[gg]["nsig"]) for gg in GROUPS})
            if lab == "B2_ISO1":
                gr = g_raw(m); row.update(raw_chi2=gr["chi2"], raw_groups={gg: dict(logA=gr[gg]["logA"], nsig=gr[gg]["nsig"]) for gg in GROUPS})
            RES["arms"].setdefault(arm, {})[f"{lab}|{f}"] = row
            P(f"  {arm:3s} {lab:8s} [{f:9s}]: KRR chi2 {g['chi2']:9.2f}" + (f" raw {row['raw_chi2']:8.2f}" if 'raw_chi2' in row else "") + " | "
              + " ".join(f"{gg} {g[gg]['logA']:+.3f}({g[gg]['nsig']:+.1f})" for gg in GROUPS))
P("\n=== MUTATE: DL with dust x 0 must equal LAW exactly ===")
for f in FOOTS:
    m0 = vec(build_f("B2_ISO1", f, M3_dcs("DL", mult=0.0))); d = float(np.max(np.abs(m0 - V[("B2_ISO1", f, "LAW")])))
    RES["mutate"][f] = d; check(f"MUTATE_dust_x0_{f}", d <= 1e-12 * max(1.0, float(np.max(np.abs(m0)))), f"max |d| {d:.2e}", "<= 1e-12 rel")
for arm in ("DL", "DB"):
    RES["words"][arm] = {f: ("PASSES" if RES["arms"][arm][f"B2_ISO1|{f}"]["krr_pass"] else "FAILS") for f in FOOTS}
    P(f"  word {arm}: " + ", ".join(f"{f} {RES['words'][arm][f]}" for f in FOOTS))
ok = all(v["pass_"] for v in NS0["CHECKS"].values()); RES["checks"] = NS0["CHECKS"]
P(f"\nchecks: {sum(v['pass_'] for v in NS0['CHECKS'].values())} / {len(NS0['CHECKS'])} pass")
json.dump(RES, open(os.path.join(HERE, "dcs1_g11a.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "dcs1_g11a.out"), "w").write("\n".join(NS0["OUT"]) + "\n")
sys.exit(0 if ok else 1)
