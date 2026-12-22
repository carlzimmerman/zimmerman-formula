#!/usr/bin/env python3
"""NWT7 G11a: KRR B2_ISO1 (line 73.68; form B 199.11 / 195.83) and raw D7 (line 68.71) for a capped cold component read by nobody but
Newton: M = M_law(M_b) + M_cold. Harness loaded as NWT4 / DCS1 load it (FREECOLD's fc_model.py, read-only).
Arms: DB (uncapped), LAW, core<w>, ball<w> (w in rho_crit0, h 0.674); names may end in ",c0.67" (halo concentration factor).
"phase<w>" / "phaseball<w>": wall w (sigma/sigma_ref)^3, sigma^2 = V^2/2 at R200 of the uncapped DB system, reference log M_b 10.75 (cause C2).
    nice -n 10 python3 -B nwt7_g11a.py grid             -> nwt7_g11a.json / .out       (the frozen arms and the controls)
    nice -n 10 python3 -B nwt7_g11a.py scan ARM ARM ... -> nwt7_g11a_scan.json / .out  (FITTED scans, breaks and step 2; results added to the file)
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
os.environ.pop("MUTATE", None); sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
FC = os.path.join(REPO, "deepseek_push", "AGENTS_2026_12_10", "FREECOLD", "fc_model.py")
src = open(FC).read(); cut = src.index("# ===================================================================== 2. K0")
NS0 = {"__file__": os.path.abspath(__file__), "__name__": "fc_model_exec"}
exec(compile(src[:cut], FC, "exec"), NS0)
np = NS0["np"]; NS = NS0["NS"]; FOOTS = NS0["FOOTS"]; GROUPS = NS0["GROUPS"]; P = NS0["P"]; check = NS0["check"]
nfw_pars, m_nfw, M3_BASE, NCNT, vec, g_krr, g_raw = (NS0[k] for k in ("nfw_pars", "m_nfw", "M3_BASE", "NCNT", "vec", "g_krr", "g_raw"))
G, MSUN, MPC = NS0["G_SI"], NS0["MSUN"], NS0["MPC"]
X = 5.41; ZMOD = 0.3; A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
RC = 3 * (67.4e3 / MPC) ** 2 / (8 * math.pi * G)
def law(M, r_mpc, a0): return 0.5 * M + np.sqrt(0.25 * M ** 2 + M * a0 * (r_mpc * MPC) ** 2 / G / MSUN)
def sig3(Mb, a0):                                                        # (V^2/2)^(3/2) at R200, uncapped DB system
    R = nfw_pars((1 + X) * Mb, ZMOD)[1]; return (G * MSUN * (float(law(Mb, R, a0)) + X * Mb) / (R * MPC) / 2) ** 1.5
def parse(nm):
    base, *opt = nm.split(","); cf = 1.0
    for o in opt: assert o[0] == "c"; cf = float(o[1:])
    for k in ("phaseball", "phase", "core", "ball"):
        if base.startswith(k): return k, float(base[len(k):]), cf
    return base, None, cf
def M3_arm(nm):
    kind, w, cf = parse(nm)
    def M3(f_, Mb, z, k=3, sup="R6cX", mult_=1.0, t1=False):
        a0 = A0[f_]; c, R200 = nfw_pars((1 + X) * Mb, ZMOD); c = c * cf; rs = R200 / c; mn = float(m_nfw(c))
        ww = None if w is None else w * (sig3(Mb, a0) / sig3(10 ** 10.75, a0) if kind.startswith("phase") else 1.0)
        def M(r):
            r = np.asarray(r, float); full = X * Mb * m_nfw(np.minimum(r, R200) / rs) / mn
            if kind == "LAW": cold = 0.0 * r
            elif kind == "DB": cold = full
            else: cold = np.minimum(X * Mb if kind.endswith("ball") else full, 4 * math.pi / 3 * ww * RC * (r * MPC) ** 3 / MSUN)
            return law(Mb, r, a0) + cold
        return M
    return M3
def build(f, M3, lab="B2_ISO1"):
    NS["NCNT"] = NCNT[lab]; NS["M3_formB"] = M3; NS["_cache"].clear()
    try: return NS["components"]("B", f, 3, "central", "R6cX")
    finally: NS["M3_formB"] = M3_BASE; NS["_cache"].clear()
mode = sys.argv[1]; REF = {"canonical": 199.11175882823207, "alt": 195.8266541520}
ST = {"DB": {"canonical": (130.68, 70.56), "alt": (149.11, 70.39)}, "LAW": {"canonical": (127.03, 84.61), "alt": (95.08, 85.09)}}
ARMS = ["DB", "LAW"] + [f"{m}{w}" for w in (3, 10, 30, 100, 300, 665, 2000) for m in ("ball", "core")] if mode == "grid" else sys.argv[2:]
fj = os.path.join(HERE, "nwt7_g11a.json" if mode == "grid" else "nwt7_g11a_scan.json")
RES = json.load(open(fj)) if mode != "grid" and os.path.exists(fj) else dict(arms={}); i0 = len(NS0["OUT"])
for f in FOOTS:
    gk = g_krr(vec(build(f, M3_BASE)))["chi2"]; check(f"K0_KRR_B2_ISO1|{f}", abs(gk / REF[f] - 1) <= 1e-9, f"{gk:.6f} vs {REF[f]:.6f}", "rel <= 1e-9"); RES.setdefault("K0", {})[f] = gk
for nm in ARMS:
    for f in FOOTS:
        m = vec(build(f, M3_arm(nm))); g = g_krr(m); gr = g_raw(m)
        RES["arms"].setdefault(nm, {})[f] = dict(krr=float(g["chi2"]), raw=float(gr["chi2"]), logA={q: float(g[q]["logA"]) for q in GROUPS}, nsig={q: float(g[q]["nsig"]) for q in GROUPS})
        P(f"  {nm:14s} [{f:9s}] KRR {g['chi2']:8.2f} (form B {REF[f]:.1f}; line 73.68) raw {gr['chi2']:7.2f} (line 68.71) | " + " ".join(f"{q} {g[q]['logA']:+.3f}({g[q]['nsig']:+.1f})" for q in GROUPS))
if mode == "grid":
    for a in ST:
        for f in FOOTS: v = RES["arms"][a][f]; check(f"{a}|{f}", abs(v["krr"] - ST[a][f][0]) < 0.02 and abs(v["raw"] - ST[a][f][1]) < 0.02, f"{v['krr']:.3f}, {v['raw']:.3f} vs DCS1 {ST[a][f]}", "|d| < 0.02")
ok = all(v["pass_"] for v in NS0["CHECKS"].values()); RES["controls_ok"] = ok
json.dump(RES, open(fj, "w"), indent=1, default=float)
open(fj.replace(".json", ".out"), "w" if mode == "grid" else "a").write("\n".join(NS0["OUT"][i0:]) + "\n"); sys.exit(0 if ok else 1)
