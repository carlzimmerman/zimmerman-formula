#!/usr/bin/env python3
"""NWT4 G11a: KRR B2_ISO1 through FREECOLD's harness, loaded exactly as HSX3's hsx3_g11a.py loads it. Lines: not above form B's 199.11 /
195.83 (this lane's), 73.68 (the row's own). Arms as in nwt4_g13a.py: DL (dust control), LAW, ball<rho_w>, core<rho_w>.
    nice -n 10 python3 -B nwt4_g11a.py   -> nwt4_g11a.json / .out
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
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
RC = 3 * (67.4e3 / MPC) ** 2 / (8 * math.pi * G_SI)
def M3_arm(arm, w=None):
    def M3(f_, Mb, z, k=3, sup="R6cX", mult_=1.0, t1=False):
        a0 = A0[f_]; M200 = (1 + X) * Mb; c, R200 = nfw_pars(M200, ZMOD); rs = R200 / c; mn = float(m_nfw(c))
        def M(r):
            r = np.asarray(r, float); nfw = X * Mb * m_nfw(np.minimum(r, R200) / rs) / mn; sph = 0.0 if w is None else 4 * math.pi / 3 * w * RC * (r * MPC) ** 3 / MSUN
            MN = Mb + {"DL": nfw, "LAW": 0.0 * r, "ball": np.minimum(X * Mb, sph), "core": np.minimum(nfw, sph)}[arm]
            return 0.5 * MN + np.sqrt(0.25 * MN ** 2 + MN * a0 * (r * MPC) ** 2 / G_SI / MSUN)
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
ARMS = [("DL", None), ("LAW", None)] + [(m, w) for w in (3, 10, 30, 100, 300, 665, 2000) for m in ("ball", "core")]
for arm, w in ARMS:
    nm = arm + (str(w) if w else "")
    for f in FOOTS:
        g = g_krr(vec(build(f, M3_arm(arm, w)))); RES["arms"].setdefault(nm, {})[f] = float(g["chi2"])
        P(f"  {nm:9s} [{f:9s}] chi2 {g['chi2']:9.2f} (form B {REF[f]:.1f}; row line 73.68)")
A = RES["arms"]
check("controls", all(abs(A["DL"][f] - {"canonical": 1831.81, "alt": 2514.45}[f]) < 0.2 and abs(A["LAW"][f] - {"canonical": 127.03, "alt": 95.08}[f]) < 0.02 for f in FOOTS), "DL and LAW equal HSX3's", "|d| < 0.2")
ok = all(v["pass_"] for v in NS0["CHECKS"].values()); RES["controls_ok"] = ok
json.dump(RES, open(os.path.join(HERE, "nwt4_g11a.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "nwt4_g11a.out"), "w").write("\n".join(NS0["OUT"]) + "\n"); sys.exit(0 if ok else 1)
