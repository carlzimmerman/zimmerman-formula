"""FXG10 A1: action (A)'s bound on a large-scale tidal G10c key. Spec: A1_FROZEN_CRITERIA.md (committed alone first).
Reads LAW1 rows() and G10C_ENV's env_table.csv (DeepSeek, read as data). No cross-match of q_tid against D.
kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Env FXG10A1_MUTATE=caps: M_cap x 1e6, delta_cap x 1e3."""
import os, sys, io, csv, json, math, contextlib
import numpy as np
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(REPO, "closure_2026_12_09/LAW1_varying_law_search"))
with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
    import law1_core as L1
MUT = os.environ.get("FXG10A1_MUTATE", ""); TAG = "_MUTATE_caps" if MUT == "caps" else ""
A0 = L1.A0; G = L1.G; KPC = L1.KPC; MSUN = L1.MSUN; NH = 105; LINE = L1.G10C["line105"]
MPC = 3.0856775814913673e22; H0 = 67.4e3 / MPC; OM = 0.315
MH, MC, DC = 10 ** 12.5, 1e15, 3.0
if MUT == "caps": MH, MC, DC = MH * 1e6, MC * 1e6, DC * 1e3
ENV = {r["name"]: r for r in csv.DictReader(open(os.path.join(REPO, "deepseek_push/AGENTS_2026_12_10/G10C_ENV/env_table.csv")))
       if r["sample"].startswith("HUD")}
RG = np.load(os.path.join(REPO, "closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout.npz"))
LMG = RG["LMG"]; FOOTL = list(RG["foots"]); VI = list(RG["variants"]).index("c")
OUT = dict(lane="FXG10 A1", mutate=MUT, foot={}); LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)
for foot in ("canonical", "alt"):
    with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
        r = L1.rows(foot)
    a0 = A0[foot]; nu = r["nu"][:NH]; D = r["D"][:NH]; R = r["R"][:NH]; nm = r["names"][:NH]
    y = 1.0 / ((nu - 0.5) ** 2 - 0.25); gN = y * a0; gobs = 10.0 ** D * nu * gN
    Mb = gN * R ** 2 / G / MSUN; fi = FOOTL.index(foot); i = np.abs(LMG[None, :] - np.log10(Mb)[:, None]).argmin(axis=1)
    rta = RG["xta"][fi, VI, i, 0] * np.sqrt(G * Mb * MSUN / a0)
    joined = [n for n in nm if n in ENV]
    dh = np.array([10 ** float(ENV[n]["d_host"]) for n in nm]) * MPC; dc = np.array([10 ** float(ENV[n]["d_clu"]) for n in nm]) * MPC
    T = 2 * G * MH * MSUN / dh ** 3 + 2 * G * MC * MSUN / dc ** 3 + OM * H0 ** 2 / 2 * DC
    eps = T * R / gobs
    b1 = np.log10(1 + 1.5 * eps); b2 = np.log10(1 + (R / rta) ** math.sqrt(3)); lift = b1 + b2
    med0 = float(np.median(D)); need = LINE - med0
    res = dict(K0_hud_median=med0, K1_joined=len(joined), need=need, eps_med=float(np.median(eps)), eps_max=float(eps.max()),
               b1_med=float(np.median(b1)), b2_med=float(np.median(b2)), lift_med=float(np.median(lift)), lift_max=float(lift.max()),
               n_reach=int((lift >= need).sum()), word="KEY FOUND" if np.median(lift) >= need else "NO KEY")
    OUT["foot"][foot] = res
    P(f"=== {foot}: K0 HUD median {med0:+.4f}; K1 joined {len(joined)}/105; need {need:+.3f} dex")
    P(f"  epsilon median {res['eps_med']:.3e} max {res['eps_max']:.3e}; bound (i) median {res['b1_med']:.2e} dex, (ii) median {res['b2_med']:.2e} dex")
    P(f"  lift bound median {res['lift_med']:.2e} dex, max {res['lift_max']:.2e}; HUDs whose bound reaches the need: {res['n_reach']} -> {res['word']}")
json.dump(OUT, open(os.path.join(HERE, f"fxg10_a1{TAG}.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, f"fxg10_a1{TAG}.out"), "w").write("\n".join(LOG) + "\n")
