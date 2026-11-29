#!/usr/bin/env python3
"""ESW1 rows (FROZEN_CRITERIA.md section 1.1): RRG1's rrg1_budget.py budget rows copied, with k = 1 (R_1 = R_fold, FLD1
column 2 of XJ1's shell runs) added to k = 2, 3. SRH1's srh1_lens.py prefix executed read-only from its own path (as RRG1
does); XJ1's shell runs read only. KA-A1: k = 2, 3 rows equal rrg1_budget.json to 1e-12 relative.
  nice -n 19 python3 -I -B esw1_rows.py -> esw1_rows.json / .out
Cold dark energy is a gravitating field component, never a particle. Footings never pooled.
Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math, io, contextlib, warnings
warnings.filterwarnings("ignore")
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
XJ1 = os.path.join(REPO, "closure_2026_11_14", "XJ1_exact_junction_zero_velocity_surface")
SRC = os.path.join(REPO, "closure_2026_11_10", "SRH1_settled_radius_history", "srh1_lens.py"); code = open(SRC).read()
S = {"__file__": SRC, "__name__": "srh1_lens_lib"}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(code[:code.index("# ---------------- runs, checkpointed\n")], SRC, "exec"), S)
halo, Mph, m_nfw = S["halo"], S["Mph"], S["m_nfw"]
KPC = 3.0857e19
FOOTS = ("canonical", "alt"); LMS = [8.0, 9.0, 9.4, 10.0, 10.45, 10.7, 10.9, 11.2, 11.5]; COLK = {1: 2, 2: 6, 3: 7}
def CB(x, Xs): return min(float(Mph(x)), Xs)
def CR(x, Xs, xs, xta): return Xs * float(m_nfw(min(x, xta) / xs)) / float(m_nfw(xta / xs))
SH = {(ft, lM): np.array(json.load(open(os.path.join(XJ1, "shells", f"xj1_shells_{ft}_M{lM:g}.json")))["series"]) for ft in FOOTS for lM in LMS}
def at(ft, lM, z, col):
    Sr = SH[(ft, lM)]; o = np.argsort(Sr[:, 1]); return float(np.interp(z, Sr[o, 1], Sr[o, col]))
ROWS = {}; dev15 = 0.0
for z in (0.0, 0.3):
    for ft in FOOTS:
        for k in (1, 2, 3):
            for lM in LMS:
                Xs, xs, xta, xf, rM = halo(ft, lM, z)
                Rk = at(ft, lM, z, COLK[k]); xk = Rk * KPC / rM
                if k == 1: dev15 = max(dev15, abs(at(ft, lM, z, 5) / Rk - 1))
                dem = CB(xk, Xs); crk = CR(xk, Xs, xs, xta)
                ROWS[f"{ft}|z{z}|k{k}|{lM}"] = dict(z=z, footing=ft, k=k, logMb=lM, R_k_kpc=Rk, x_k=xk, demand=dem, C_R_k=crk, s_k=crk / dem,
                                                  R_k_over_R_fold=Rk / at(ft, lM, z, 2))
RR = json.load(open(os.path.join(REPO, "closure_2026_11_21", "RRG1_rearrangement_budget", "rrg1_budget.json")))["rows"]
d1 = 0.0; n1 = 0
for key, r in ROWS.items():
    if r["k"] in (2, 3):
        o = RR[key]; n1 += 1
        d1 = max(d1, abs(r["R_k_kpc"] / o["R_k_kpc"] - 1), abs(r["demand"] / o["demand"] - 1))
KA1 = dict(rows=n1, max_rel=d1, pass_=bool(d1 <= 1e-12 and n1 == 72))
P(f"KA-A1: k 2, 3 rows vs rrg1_budget.json ({n1} rows): max rel {d1:.1e} -> {'PASS' if KA1['pass_'] else 'FAIL'}")
P(f"reported: XJ1 shell column 5 (R_1) vs FLD1 column 2 (R_fold) at the row redshifts: max rel {dev15:.2e}")
for z in (0.0, 0.3):
    for ft in FOOTS:
        P(f"[{ft}] z {z}: log M_b | R_1 / R_2 / R_3 kpc | demand_1 / _2 / _3 (M_b) | NFW reference s_1 / s_2 / s_3")
        for lM in LMS:
            r = [ROWS[f"{ft}|z{z}|k{k}|{lM}"] for k in (1, 2, 3)]
            P(f"[{ft}] z {z} {lM:5.2f} | {r[0]['R_k_kpc']:.2f} / {r[1]['R_k_kpc']:.2f} / {r[2]['R_k_kpc']:.2f} | {r[0]['demand']:.3f} / {r[1]['demand']:.3f} / {r[2]['demand']:.3f} | "
              f"{r[0]['s_k']:.3f} / {r[1]['s_k']:.3f} / {r[2]['s_k']:.3f}")
P("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
json.dump(dict(lane="ESW1", KA_A1=KA1, col5_vs_col2_max_rel=dev15, rows=ROWS, note="Adopts nothing. kappa = 1/2 FITTED; not theory closed."),
          open(os.path.join(HERE, "esw1_rows.json"), "w"), indent=1)
open(os.path.join(HERE, "esw1_rows.out"), "w").write("\n".join(OUT) + "\n")
