#!/usr/bin/env python3
"""CSK1 (FROZEN_CRITERIA.md sha256 c840e258...): the caustic-count key KC(k) against the SLR1 sheet's key gates, as
SLR2b / NED2 apply them. Reads FLD1 run files and XJ1's shell tables read-only. Writes only into this folder.
kappa = 1/2 FITTED; not theory closed. Adopts nothing.
Usage: nice -n 19 python3 -I -B csk1_grade.py   (twins: CSK1_MUTATE=MU1|MU2)"""
import os, sys, json, math, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
REPO = Path(__file__).resolve().parents[2]
MUT = os.environ.get("CSK1_MUTATE", "").strip()
TAG = f"_MUTATE_{MUT}" if MUT else ""
OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
T0 = time.time()
P(f"CSK1 grade{(' MUTATE ' + MUT) if MUT else ''}. kappa = 1/2 FITTED; not theory closed. Adopts nothing.")

FOOTS = ("canonical", "alt")
E1 = {"canonical": 0.722, "alt": 0.725}
E4 = {"canonical": 1.004, "alt": 1.050}
G2RC, ZRC = 0.391, 2.29
Z_KIDS = 0.3; Z_FOREST = (2.2, 2.5, 2.8)
LM_KIDS = (10.75, 10.9, 11.0); LM_FOREST_LEN = (10.0,); LM_FOREST_STR = tuple(np.round(np.arange(8.0, 11.01, 0.5), 2))
MASSES = [6.5, 7, 8, 9, 9.4, 10, 10.45, 10.7, 10.9, 11.2, 11.5, 12]
FLD = REPO / "fable52_push" / "FLD1_fold_reach" / "runs"
XJ1 = REPO / "closure_2026_11_14" / "XJ1_exact_junction_zero_velocity_surface"

def load_fld(f, M, zi=10):
    return np.array(json.load(open(FLD / f"hubble_{f}_M{M:g}_zi{zi}_N2400.json"))["series"])
def load_sh(f, M):
    d = json.load(open(XJ1 / "shells45" / f"xj1_shells45_{f}_M{M:g}.json"))
    return np.array(d["series"]), d["series_cols"]
def load_sh3(f, M):
    return np.array(json.load(open(XJ1 / "shells" / f"xj1_shells_{f}_M{M:g}.json"))["series"])
def at_z(S, z, col):
    o = np.argsort(S[:, 1]); return float(np.interp(z, S[o, 1], S[o, col]))

FLDS = {f: {M: load_fld(f, M) for M in MASSES} for f in FOOTS}
SH = {}; COLS = None
for f in FOOTS:
    SH[f] = {}
    for M in MASSES:
        S, COLS = load_sh(f, M); SH[f][M] = S
CI = {c: i for i, c in enumerate(COLS)}          # t, z, R_fold, R_ta, frac, R_1..R_5
P("shell columns:", COLS)

def rmass(table, f, z, lM, col):
    R = np.array([at_z(table[f][M], z, col) for M in MASSES])
    if np.any(R <= 0): return float(np.interp(lM, MASSES, R))
    return float(10 ** np.interp(lM, MASSES, np.log10(R)))
def zf(z): return (3.1 - z) if MUT == "MU2" else z

KA = {}
# KA1
got = {M: [round(rmass(FLDS, "canonical", z, M, 2), 2) for z in (0, 2, 4)] for M in (9.4, 10.9)}
KA["KA1"] = all(abs(a - b) <= 0.01 for a, b in zip(got[9.4], (62.17, 21.26, 7.59))) and \
            all(abs(a - b) <= 0.01 for a, b in zip(got[10.9], (196.86, 67.56, 24.51)))
P(f"KA1 R_fold canonical z 0/2/4: 9.4 {got[9.4]}, 10.9 {got[10.9]} -> {'PASS' if KA['KA1'] else 'FAIL'}")

# KA2: SLR2b K2-N ratio (R_ta / R_fold), FLD1 z_i 10 tables
RK2N = {}
for f in FOOTS:
    kq = min(rmass(FLDS, f, Z_KIDS, lM, 3) / rmass(FLDS, f, Z_KIDS, lM, 2) for lM in LM_KIDS)
    fl = max(rmass(FLDS, f, z, lM, 3) / rmass(FLDS, f, z, lM, 2) for z in Z_FOREST for lM in LM_FOREST_LEN)
    RK2N[f] = kq / fl
    P(f"KA2 {f}: K2-N ratio {RK2N[f]:.4f} vs needed {E4[f] / E1[f]:.4f} -> "
      f"{'NO WINDOW, FAILS AT H7 / H9' if RK2N[f] < E4[f] / E1[f] else 'WINDOW'}")
KA["KA2"] = all(abs(RK2N[f] - 0.847) <= 0.002 and RK2N[f] < E4[f] / E1[f] for f in FOOTS)
P(f"KA2 -> {'PASS' if KA['KA2'] else 'FAIL'}")

# KA3: SLR2b K2-T bound at Delta t* 2.25 Gyr, canonical, z_i 30 run, log M_b 10.45
S = load_fld("canonical", 10.45, 30); o_t = np.argsort(S[:, 0])
def t_of_z(z): o = np.argsort(S[:, 1]); return float(np.interp(z, S[o, 1], S[o, 0]))
t20 = t_of_z(20.0); rta20 = at_z(S, 20.0, 3)
def rta_t(t): return rta20 if t < t20 else float(np.interp(t, S[o_t, 0], S[o_t, 3]))
def fub(z, dt): return rta_t(t_of_z(z) - dt) / at_z(S, z, 2)
k3 = (fub(Z_KIDS, 2.25), fub(ZRC, 2.25), max(fub(z, 2.25) for z in Z_FOREST))
KA["KA3"] = abs(k3[0] - 1.77) <= 0.01 and abs(k3[1] - 0.48) <= 0.01 and abs(k3[2] - 0.59) <= 0.01
P(f"KA3 K2-T bound, Dt* 2.25: f_ub(0.3) {k3[0]:.3f}, f_ub(2.29) {k3[1]:.3f}, max forest {k3[2]:.3f} -> "
  f"{'PASS' if KA['KA3'] else 'FAIL'}")

# KA4: shell files reproduce FLD1's stored first five columns; R_1 = R_fold
dev = 0.0; dev3 = 0.0; r1 = 0.0; r1t = 0.0
for f in FOOTS:
    for M in MASSES:
        a, b = SH[f][M][:, :5], FLDS[f][M]
        dev = max(dev, float(np.max(np.abs(a - b) / np.maximum(np.abs(b), 1e-30))) if a.shape == b.shape else float("inf"))
        s3 = load_sh3(f, M)
        dev3 = max(dev3, float(np.max(np.abs(s3 - SH[f][M][:, :8]) / np.maximum(np.abs(s3), 1e-30))))
        m = SH[f][M][:, CI["R_fold_kpc"]] > 0
        r1 = max(r1, float(np.max(np.abs(SH[f][M][m, CI["R_1_kpc"]] / SH[f][M][m, CI["R_fold_kpc"]] - 1))))
        atz = json.load(open(XJ1 / "shells45" / f"xj1_shells45_{f}_M{M:g}.json"))["at_z"]
        r1t = max([r1t] + [abs(v["R_1"] / v["R_fold"] - 1) for v in atz.values() if v["R_fold"] > 0])
KA["KA4"] = dev <= 1e-9 and r1t < 5e-4      # AMENDMENTS A1: frozen text = "1.000 at every tabulated z"
P(f"KA4 shells45 vs FLD1 stored: max rel {dev:.1e}; shells45 vs shells (k 1-3) max rel {dev3:.1e}; "
  f"max |R_1/R_fold - 1| at XJ1's tabulated z {r1t:.1e} (over every series point, reported: {r1:.1e}, log M_b 6.5 only) "
  f"-> {'PASS' if KA['KA4'] else 'FAIL'}")

# KA5: XJ1's printed ratios at z 0
def fk(f, z, lM, k):
    return rmass(SH, f, z, lM, CI[f"R_{k}_kpc"]) / rmass(SH, f, z, lM, CI["R_fold_kpc"])
r2 = [fk(f, 0.0, M, 2) for f in FOOTS for M in (9.4, 10, 10.45, 10.7, 10.9, 11.2, 11.5, 12)]
r3 = [fk(f, 0.0, M, 3) for f in FOOTS for M in (9.4, 10, 10.45, 10.7, 10.9, 11.2, 11.5, 12)]
KA["KA5"] = all(0.675 <= v <= 0.685 for v in r2) and all(0.530 <= v <= 0.540 for v in r3)
P(f"KA5 z 0, log M_b 9.4-12: R_2/R_fold {min(r2):.4f}-{max(r2):.4f}, R_3/R_fold {min(r3):.4f}-{max(r3):.4f} -> "
  f"{'PASS' if KA['KA5'] else 'FAIL'}")
P(f"KA all: {'PASS' if all(KA.values()) else 'SOME FAIL'} {KA}")

# ------------------------------------------------------------------ the key KC(k)
KS = (1, 2, 3, 4, 5) if not MUT else ((1, 2, 3) if MUT == "MU1" else (2, 3))
RES = {"mutate": MUT, "KA": KA, "K2N_ratio": RK2N, "KC": {}}
P("\n=== KC(k): R_set = R_k (largest radius of shells with >= k centre passages), f_k = R_k / R_fold ===")
for f in FOOTS:
    RES["KC"][f] = {}
    for k in KS:
        kids = {lM: fk(f, zf(Z_KIDS), lM, k) for lM in LM_KIDS}
        fl = {(z, lM): fk(f, zf(z), lM, k) for z in Z_FOREST for lM in LM_FOREST_LEN}
        fs = {(z, lM): fk(f, zf(z), lM, k) for z in Z_FOREST for lM in LM_FOREST_STR}
        rc = {lM: fk(f, ZRC, lM, k) for lM in MASSES if lM >= 8}
        kmin, flmax, fsmax, rcmin = min(kids.values()), max(fl.values()), max(fs.values()), min(rc.values())
        rk = kmin / flmax
        # R_k / R_ta (the K2-N proxy's variable) for the comparison
        rta_kids = min(rmass(SH, f, zf(Z_KIDS), lM, CI[f"R_{k}_kpc"]) / rmass(SH, f, zf(Z_KIDS), lM, CI["R_ta_kpc"]) for lM in LM_KIDS)
        rta_for = max(rmass(SH, f, zf(z), 10.0, CI[f"R_{k}_kpc"]) / rmass(SH, f, zf(z), 10.0, CI["R_ta_kpc"]) for z in Z_FOREST)
        same = abs(rk / RK2N[f] - 1) <= 0.05
        h7 = flmax <= E1[f]; h9 = kmin >= E4[f]; h8 = rcmin >= G2RC
        if not h7 and not h9: lab = "FAILS AT H7 / H9"
        elif not h7: lab = "FAILS AT H7"
        elif not h8: lab = "FAILS AT H8rc"
        elif not h9: lab = "FAILS AT H9"
        else: lab = "PARTIAL (W1 ONLY); H12 NOT SCREENABLE (multi-stream equation)"
        P(f"{f} k {k}: f_k(0.3) KiDS {', '.join(f'{lM} {v:.4f}' for lM, v in kids.items())} (min {kmin:.4f} vs E4 {E4[f]}) "
          f"-> H9 {'met' if h9 else 'FAIL'}; forest lenient max {flmax:.4f} (strict {fsmax:.4f}) vs E1 {E1[f]} -> H7 "
          f"{'met' if h7 else 'FAIL'}; RC100 min f_k(2.29) {rcmin:.4f} vs {G2RC} -> H8rc {'met' if h8 else 'FAIL'}")
        P(f"   r_k = {rk:.4f} vs K2-N {RK2N[f]:.4f} (ratio {rk / RK2N[f]:.4f}; same surface within 5 %: {same}); needed "
          f"{E4[f] / E1[f]:.4f}; R_k/R_ta KiDS min {rta_kids:.4f}, forest max {rta_for:.4f} -> {lab}")
        prof = {z: round(fk(f, z, 10.0, k), 4) for z in (0.0, 0.3, 1.0, 2.2, 2.5, 2.8, 3.4, 4.4)}
        P(f"   f_k(z) at log M_b 10.0: {prof}")
        RES["KC"][f][k] = dict(kids=kids, forest_len_max=flmax, forest_str_max=fsmax, rc100_min=rcmin, r_k=rk,
                               r_k_over_K2N=rk / RK2N[f], same_surface=bool(same), h7=bool(h7), h8rc=bool(h8), h9=bool(h9),
                               Rk_over_Rta_kids=rta_kids, Rk_over_Rta_forest=rta_for, profile_lM10=prof, label=lab)
closed = all(RES["KC"][f][k]["same_surface"] for f in FOOTS for k in (2, 3) if k in RES["KC"][f])
P(f"\nALREADY CLOSED test (k 2 and 3, both footings within 5 % of K2-N's ratio): {closed}")
RES["already_closed"] = bool(closed)
P("\n=== labels (canonical / alt) ===")
for k in KS:
    P(f"  k {k}: {RES['KC']['canonical'][k]['label']} / {RES['KC']['alt'][k]['label']}")
RES["wall_s"] = round(time.time() - T0, 2); P(f"wall {RES['wall_s']} s")
P("kappa = 1/2 FITTED; not theory closed. Adopts nothing.")
json.dump(RES, open(HERE / f"csk1_grade{TAG}.json", "w"), indent=1, default=lambda o: o if not isinstance(o, tuple) else list(o))
open(HERE / f"csk1_grade{TAG}.out", "w").write("\n".join(OUT) + "\n")
