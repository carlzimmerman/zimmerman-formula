#!/usr/bin/env python3
"""ESW1 profile-level known answers (ESW1 FROZEN_CRITERIA.md 605d5cb38d, section 2.2): a COPY of HYF1's hyf1_ka_tables.py
with KA-H run at k = 1 (item (e): H1 with R_h forced to r_ta against exact_fn(COL_FOLD, 1.0), XJ1's E1) and KA-JNC unchanged
(JNC1's k 2, 3 items through the copied library). HYF1's docstring follows.
HYF1 profile-level known answers (FROZEN_CRITERIA.md, eb42065eba, section 5): KA-JNC (JNC1's H accounting items
reproduced as printed) and KA-H items (a) to (f) on every halo, all 12 forest redshifts, both footings, k 2 and 3, through
hyf1_lib.h_fn (the function the tables use). Light; no boxes.
  nice -n 19 python3 -I -B hyf1_ka_tables.py -> hyf1_ka_tables.json / .out
Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math, time, re
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import esw1_lib as HL
DEV = HL.install()
X, XL = HL.X, HL.XL; Z = X.rec(); F, L = Z["F"], Z["L"]; layout, CUR = Z["layout"], Z["CUR"]
JNC1 = os.path.join(HL.REPO, "closure_2026_11_21", "JNC1_which_junction", "jnc1_account.out")
T0 = time.time(); OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
def relmax(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float); m = b != 0
    d = np.abs(a[m] / b[m] - 1) if m.any() else np.zeros(1)
    return float(max(d.max() if d.size else 0.0, float(np.max(np.abs(a[~m]))) if (~m).any() else 0.0))
P(f"ESW1 profile known answers (k = 1; KA-JNC at JNC1's k 2, 3). XJ1 shell runs installed (max rel {DEV:.1e}).")

# ------------------------------------------------------------------ KA-JNC: JNC1's grid, its H items as printed
jl = open(JNC1).read().splitlines()
tgt = {}
for ln in jl:
    m = re.match(r"\[(\w+)\] z ([\d.]+) k (\d): .*?(\| H distinct from XJ1 .*)$", ln)
    if m: tgt[(m.group(1), float(m.group(2)), int(m.group(3)))] = m.group(4)
tot_t = {m.group(1): (int(m.group(2)), int(m.group(3))) for ln in jl for m in [re.match(r"\s*H distinct from XJ1 \(R_h = R_zv < r_ta\): (\d+) of (\d+)", ln)] if m}
# the totals lines are not tagged by footing in jnc1_account.out's summary; take them from jnc1_summary.out in order
summ = open(os.path.join(os.path.dirname(JNC1), "jnc1_summary.out")).read().splitlines()
tots = [tuple(int(x) for x in re.findall(r"(\d+) of (\d+)", ln)[0]) for ln in summ if "H distinct from XJ1 (R_h = R_zv < r_ta)" in ln]
TOT_T = dict(canonical=tots[0], alt=tots[1])
def rng(v): return f"{min(v):+.4f} to {max(v):+.4f}" if v else "none"
kajnc = {}; tot_g = {}
for ft in X.FOOTS:
    nd = nn = 0
    for z in (0.0, 0.3, 2.2, 3.0, 4.4):
        Z["set_z"](z); HB = L["HB"]; vs = X.vstar(ft, z)
        for k in (2, 3):
            rows = []
            for hb in HB:
                CUR[0] = 0.0
                if F["v_vir"](hb) > vs: continue
                CUR[0] = 0.0; _, _, i0 = layout(hb, ft, mode="B")
                if i0.get("regime") == "L": continue
                Rk = XL.rsurf_com(hb, ft, z, HL.COL_K[k], 1.0); Rzv = XL.rsurf_com(hb, ft, z, XL.COL_ZV, 1.0)
                if Rk <= 0: continue
                r, M, inf = HL.h_row(hb, ft, Rk, Rzv); rows.append(inf)
            got = (f"| H distinct from XJ1 {sum(d['distinct'] for d in rows)}, t_h {rng([d['t_h'] for d in rows])}, "
                   f"R_h/R_k {rng([d['R_h'] / d['R_k'] for d in rows])}")
            exp = tgt[(ft, z, k)]; ok = got == exp
            kajnc[f"{ft}|{z}|{k}"] = dict(got=got, expected=exp, pass_=bool(ok))
            nd += sum(d["distinct"] for d in rows); nn += len(rows)
            P(f"KA-JNC [{ft}] z {z} k {k}: {got} -> {'PASS' if ok else 'FAIL (JNC1: ' + exp + ')'}")
    tot_g[ft] = (nd, nn)
    P(f"KA-JNC [{ft}] H distinct from XJ1: {nd} of {nn} (JNC1 {TOT_T[ft][0]} of {TOT_T[ft][1]}) -> {'PASS' if (nd, nn) == TOT_T[ft] else 'FAIL'}")
KAJNC_OK = all(v["pass_"] for v in kajnc.values()) and all(tot_g[ft] == TOT_T[ft] for ft in X.FOOTS)

# ------------------------------------------------------------------ KA-H on the forest redshifts, through h_fn
KA = {}
for ft in X.FOOTS:
    for z in X.ZB:
        Z["set_z"](z); HB = L["HB"]; vs = X.vstar(ft, z)
        w = dict(a=0.0, b=0.0, c=0.0, d=0.0, e=0.0, f=0.0, n=0, n_distinct=0, n_above=0)
        for k in (1,):
            fH = HL.h_fn(ft, z, vs, k); fM = HL.h_fn(ft, z, vs, k, force_rta=True); fK = XL.exact_fn(ft, z, vs, XL.COL_FOLD, 1.0)
            for hb in HB:
                CUR[0] = 0.0
                r, M, inf = fH(hb)
                if F["v_vir"](hb) > vs:
                    CUR[0] = 0.0; rR, MR, _ = layout(hb, ft, mode="Rb")
                    w["f"] = max(w["f"], 0.0 if (np.array_equal(r, rR) and np.array_equal(M, MR)) else math.inf); w["n_above"] += 1; continue
                if inf.get("branch") != "H": continue
                rr, MB, MR, bar, CB, CR, _ = HL.rows_at(hb, ft, [inf["R_k"]] + ([inf["R_h"]] if inf["R_h"] < hb["rta"] * (1 - 1e-14) else []))
                assert np.array_equal(rr, r)
                C = M - bar; Ct = CR[-1]; ik, ih = inf["i_k"], inf["i_h"]
                w["a"] = max(w["a"], abs(C[-1] / Ct - 1))
                w["b"] = max(w["b"], relmax(C[: ik + 1], CB[: ik + 1]))
                w["c"] = max(w["c"], relmax(C[ih:], CR[ih:]))
                w["d"] = min(w["d"], float(np.min(np.diff(C))) / Ct)
                w["n"] += 1; w["n_distinct"] += int(inf["distinct"])
                CUR[0] = 0.0; r2, M2, i2 = fM(hb); CUR[0] = 0.0; r3, M3, i3 = fK(hb); CUR[0] = 0.0
                if not np.array_equal(r2, r3): w["e"] = math.inf
                else: w["e"] = max(w["e"], relmax(M2, M3))
        ok = dict(a=w["a"] <= 1e-12, b=w["b"] <= 1e-12, c=w["c"] <= 1e-12, d=w["d"] >= -1e-12, e=w["e"] <= 1e-12, f=w["f"] == 0.0)
        KA[f"{ft}|{z}"] = dict(w, ok=ok, pass_=bool(all(ok.values())))
        P(f"KA-H [{ft}] z {z}: rows {w['n']} (k 1; distinct from XJ1 {w['n_distinct']}), above v* {w['n_above']}: (a) total {w['a']:.1e} "
          f"(b) C=C_B r<=R_k {w['b']:.1e} (c) C=C_R r>=R_h {w['c']:.1e} (d) min step {w['d']:.1e} C_tot (e) MU vs exact_fn {w['e']:.1e} "
          f"(f) above v* reference {'exact' if w['f'] == 0 else 'DIFFERS'} -> {'PASS' if all(ok.values()) else 'FAIL ' + str([k_ for k_, v_ in ok.items() if not v_])}")
KAH_OK = all(v["pass_"] for v in KA.values())
P(f"KA-JNC: {'PASS' if KAJNC_OK else 'FAIL'}; KA-H: {'PASS' if KAH_OK else 'FAIL'}")
P(f"wall {time.time() - T0:.1f} s")
P("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
json.dump(dict(lane="ESW1", criteria_sha256="605d5cb38d13da4554cb440091866065d9dc72579701d5221987aebb894d2cc3", KA_JNC=kajnc,
               KA_JNC_totals=dict(got=tot_g, jnc1=TOT_T), KA_JNC_pass=bool(KAJNC_OK), KA_H=KA, KA_H_pass=bool(KAH_OK),
               note="kappa = 1/2 FITTED; not theory closed. Adopts nothing."), open(os.path.join(HERE, "esw1_ka_tables.json"), "w"), default=float, indent=1)
open(os.path.join(HERE, "esw1_ka_tables.out"), "w").write("\n".join(OUT) + "\n")
