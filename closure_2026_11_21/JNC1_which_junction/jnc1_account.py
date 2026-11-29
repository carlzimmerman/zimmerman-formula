#!/usr/bin/env python3
"""JNC1 (FROZEN_CRITERIA.md, sha256 22810b75fd...): charge accounting of the three junctions (FZS1 rescaled, XJ1 exact,
BJ1 charge budget) and the hybrid H, graded on T1 / T2a / T2k / U; T3 diagnostics only (not evaluable, fixed in the
criteria). Imports, read-only: BJ1's bj1_lib (which installs XJ1's shell runs through xj1_lib2 and FWN1R's library,
itself FZS1's fzs1_hm.py prefix = FRZ1's halo model). Nothing on disk outside this folder is written.
  nice -n 19 python3 -I -B jnc1_account.py [MU1|MU2]  ->  jnc1_account[_MUTATE_MUx].json / .out
Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(REPO, "closure_2026_11_14", "BJ1_charge_budget_junction"))
import bj1_lib as BL                                         # read-only
sys.path.pop(0)
MODE = sys.argv[1] if len(sys.argv) > 1 else "main"
assert MODE in ("main", "MU1", "MU2")
TOL_T2 = math.inf if MODE == "MU1" else 1e-3
REF_MULT = 1.01 if MODE == "MU2" else 1.0
TOL_T1 = 1e-9
T0 = time.time(); OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)

DEV = BL.install()
XL, X = BL.XL, BL.X
Z = X.rec(); F, L = Z["F"], Z["L"]; layout, Bar, CUR = Z["layout"], Z["Bar"], Z["CUR"]
FOOTS = ("canonical", "alt"); ZS = (0.0, 0.3, 2.2, 3.0, 4.4); KS = (2, 3)
P(f"JNC1 charge accounting, mode {MODE}. XJ1 shell runs installed (first five columns vs FLD1: max rel {DEV:.1e}).")

def node(r, R):
    i = int(np.argmin(np.abs(r - R))); assert abs(r[i] / R - 1) < 1e-12, (r[i], R); return i
def relmax(a, b):
    m = b > 0
    return float(np.max(np.abs(a[m] / b[m] - 1))) if m.any() else 0.0
def slope_l(C, r, i): return (C[i] - C[i - 1]) / (r[i] - r[i - 1]) if i > 0 else float("nan")
def slope_r(C, r, i): return (C[i + 1] - C[i]) / (r[i + 1] - r[i]) if i + 1 < len(r) else float("nan")

def common(r, C, CR, Ctot):
    """T1 (a), (b) on one row."""
    return dict(t1a=abs(C[-1] / (REF_MULT * CR[-1]) - 1), t1b=float(np.min(np.diff(C))) / Ctot)

def row_fzs1(hb, ft, Rk, Rzv):
    r, MB, MR, bar, CB, CR, inf = BL.rows_at(hb, ft, [Rk]); i = node(r, Rk); Ct = CR[-1]
    s = CR[i] / CB[i]; C = np.where(np.arange(len(r)) <= i, s * CB, CR)
    d = common(r, C, CR, Ct); inn = r <= Rk
    d.update(t1c=abs(s * CB[i] - CR[i]) / Ct, t2a=relmax(C[inn], CB[inn]), t2k=relmax(C[inn], CB[inn]), s=float(s),
             dQk=float(C[i] / CR[i] - 1), dQzv=float(np.interp(Rzv, r, C) / np.interp(Rzv, r, CR) - 1),
             nratio=float(s * slope_l(CB, r, i) / slope_r(CR, r, i)))
    return d

def row_xj1(hb, ft, z, vs, k, Rk, Rzv):
    r, M, inf = XL.exact_fn(ft, z, vs, XL.COL_K[k])(hb)
    R = inf["R_set"]; assert abs(R / Rk - 1) < 1e-12
    rr, MB, MR, bar, CB, CR, _ = BL.rows_at(hb, ft, [R]); assert np.array_equal(rr, r)
    C = M - bar; i = inf["i_set"]; Ct = CR[-1]; t = inf["t"]
    d = common(r, C, CR, Ct); inn = r <= R
    outer_lim = CB[i] + t * (CR[i] - CR[i])
    d.update(t1c=abs(outer_lim - C[i]) / Ct, t2a=relmax(C[inn], CB[inn]), t2k=relmax(C[r <= Rk], CB[r <= Rk]), t=float(t),
             s=float(inf["s"]), dQk=float(C[i] / CR[i] - 1), dQzv=float(np.interp(Rzv, r, C) / np.interp(Rzv, r, CR) - 1),
             nratio=float(slope_l(CB, r, i) / (t * slope_r(CR, r, i))) if t > 0 else float("inf"))
    return d

def row_bj1(hb, ft, z, vs, k, Rzv):
    r, M, inf = BL.budget_fn(ft, z, vs, k)(hb)
    if inf.get("branch") not in ("under", "over"): return None
    Rk, Rs, Q = inf["R_k"], inf["R_set"], inf["Q"]
    nodes = [Rk] + ([Rs] if 0 < Rs < hb["rta"] else [])
    rr, MB, MR, bar, CB, CR, _ = BL.rows_at(hb, ft, nodes); assert np.array_equal(rr, r)
    C = M - bar; Ct = CR[-1]; ik = node(r, Rk); iS = inf["i_set"]
    d = common(r, C, CR, Ct)
    if inf["branch"] == "under":
        jump = abs(Q - CB[iS]) / Ct; nr = float("inf")           # empty shell beyond R_set: N_out = 0
    else:
        jump = abs(CR[iS] - CB[iS]) / Ct if iS < len(r) - 1 else 0.0
        nr = float(slope_l(CB, r, iS) / slope_r(CR, r, iS)) if iS < len(r) - 1 else float("nan")
    d.update(t1c=jump, t2a=relmax(C[r <= Rs], CB[r <= Rs]), t2k=relmax(C[r <= Rk], CB[r <= Rk]), branch=inf["branch"],
             dQk=float(C[ik] / CR[ik] - 1), dQzv=float(np.interp(Rzv, r, C) / np.interp(Rzv, r, CR) - 1),
             Rs_Rk=float(Rs / Rk), D_k=float(inf["D_k"]), nratio=nr)
    return d

def row_h(hb, ft, Rk, Rzv):
    rta = hb["rta"]
    def build(Rh):
        nodes = [Rk] + ([Rh] if Rh < rta * (1 - 1e-14) else [])
        r, MB, MR, bar, CB, CR, inf = BL.rows_at(hb, ft, nodes); ik = node(r, Rk)
        ih = node(r, Rh) if Rh < rta * (1 - 1e-14) else len(r) - 1
        den = CR[ih] - CR[ik]
        th = (CR[ih] - CB[ik]) / den if den > 0 else float("nan")
        return r, CB, CR, ik, ih, th
    Rh = Rzv; distinct = True
    if not (Rzv > Rk * (1 + 1e-12)): Rh = rta
    r, CB, CR, ik, ih, th = build(Rh)
    if not (th >= 0) or ih == len(r) - 1:
        Rh = rta; distinct = False; r, CB, CR, ik, ih, th = build(Rh)
    idx = np.arange(len(r))
    if not (th >= 0): th = 0.0                               # cannot occur when C_B(R_k) <= C_tot; flagged by T1(b) if it did
    C = np.where(idx <= ik, CB, np.where(idx <= ih, CB[ik] + th * (CR - CR[ik]), CR)); Ct = CR[-1]
    d = common(r, C, CR, Ct)
    d.update(t1c=abs(CB[ik] + th * (CR[ih] - CR[ik]) - CR[ih]) / Ct, t2a=relmax(C[r <= Rk], CB[r <= Rk]),
             t2k=relmax(C[r <= Rk], CB[r <= Rk]), th=float(th), distinct=bool(distinct), Rh_Rk=float(Rh / Rk),
             dQk=float(C[ik] / CR[ik] - 1), dQzv=float(np.interp(Rzv, r, C) / np.interp(Rzv, r, CR) - 1))
    return d

# ------------------------------------------------------------------ known answers
KA = {}
Z["set_z"](2.2); HB = L["HB"]
ka1 = []
for M, Rp, qp in ((1e11, 0.0545, 0.114), (1e12, 0.1209, 0.115)):
    hb = min(HB, key=lambda b: abs(math.log(b["M"] / M))); R = Z["rset_com"](hb, "canonical", 2.2)
    ka1.append(dict(M=hb["M"], R=R, R_rta=R / hb["rta"], ok=bool(abs(R - Rp) <= 6e-5 and abs(R / hb["rta"] - qp) <= 6e-4)))
KA["KA1_fzs1"] = dict(rows=ka1, pass_=all(x["ok"] for x in ka1))
P(f"KA1 FZS1 R_set z 2.2 canonical: " + "; ".join(f"M {x['M']:.2e} R {x['R']:.4f} R/r_ta {x['R_rta']:.3f}" for x in ka1) + f" (print 0.0545 / 0.1209, 0.114 / 0.115) -> {'PASS' if KA['KA1_fzs1']['pass_'] else 'FAIL'}")
vs = X.vstar("canonical", 2.2); ts, ss = [], []
for hb in HB:
    CUR[0] = 0.0
    if F["v_vir"](hb) > vs: continue
    r, M, inf = XL.exact_fn("canonical", 2.2, vs, XL.COL_K[3])(hb)
    if "t" in inf: ts.append(inf["t"]); ss.append(inf["s"])
tgt = dict(n=151, t=(0.9237840662303783, 1.0384520171664742), s=(0.5185247701584951, 1.6984448000370123))
got = dict(n=len(ts), t=(min(ts), max(ts)), s=(min(ss), max(ss)))
ok2 = got["n"] == tgt["n"] and all(abs(got[q][j] / tgt[q][j] - 1) <= 1e-9 for q in ("t", "s") for j in (0, 1))
KA["KA2_xj1"] = dict(got=got, target=tgt, pass_=bool(ok2))
P(f"KA2 XJ1 Ec3 canonical z 2.2: n {got['n']}, t [{got['t'][0]:.10f}, {got['t'][1]:.10f}], s [{got['s'][0]:.10f}, {got['s'][1]:.10f}] -> {'PASS' if ok2 else 'FAIL'}")
Z["set_z"](4.4); HB = L["HB"]; vs = X.vstar("alt", 4.4); br = dict(under=0, over=0); Dk, RsRk = [], []
for hb in HB:
    CUR[0] = 0.0
    if F["v_vir"](hb) > vs: continue
    r, M, inf = BL.budget_fn("alt", 4.4, vs, 3)(hb)
    if inf.get("branch") not in ("under", "over"): continue
    br[inf["branch"]] += 1; Dk.append(inf["D_k"])
    if inf["branch"] == "over": RsRk.append(inf["R_set"] / inf["R_k"])
ok3 = (br == dict(under=96, over=12) and abs(min(Dk) - 0.486) <= 6e-4 and abs(max(Dk) - 1.101) <= 6e-4
       and abs(min(RsRk) - 27.819) <= 6e-4 and abs(max(RsRk) - 34.919) <= 6e-4)
KA["KA3_bj1"] = dict(branches=br, D_k=[min(Dk), max(Dk)], Rs_Rk_over=[min(RsRk), max(RsRk)], pass_=bool(ok3))
P(f"KA3 BJ1 alt z 4.4 B3: under {br['under']} / over {br['over']}; D_k {min(Dk):.3f}-{max(Dk):.3f}; R_set/R_k over {min(RsRk):.3f}-{max(RsRk):.3f} -> {'PASS' if ok3 else 'FAIL'}")
Z["set_z"](2.2); HB = L["HB"]; ka4 = 0.0
for ft in FOOTS:
    vs = X.vstar(ft, 2.2); fn = X.split_fn(ft, 2.2, 1.0, vs)
    for hb in HB:
        CUR[0] = 0.0
        if F["v_vir"](hb) > vs: continue
        r1, M1, inf1 = fn(hb)
        if "R_set" not in inf1: continue
        Rf = inf1["R_set"]; r, MB, MR, bar, CB, CR, _ = BL.rows_at(hb, ft, [Rf]); i = node(r, Rf)
        C = np.where(np.arange(len(r)) <= i, CR[i] / CB[i] * CB, CR)
        assert np.array_equal(r, r1); ka4 = max(ka4, relmax(bar + C, M1))
KA["KA4_impl"] = dict(max_rel=ka4, pass_=bool(ka4 <= 1e-12))
P(f"KA4 this lane's FZS1 formula vs fwn1r split_fn (f 1, z 2.2, both footings): max rel {ka4:.1e} -> {'PASS' if ka4 <= 1e-12 else 'FAIL'}")
KA_ALL = all(v["pass_"] for v in KA.values())
P(f"known answers: {'ALL PASS' if KA_ALL else 'NOT ALL PASS'}")

# ------------------------------------------------------------------ the grid
ROWS = {ft: {J: [] for J in ("FZS1", "XJ1", "BJ1", "H")} for ft in FOOTS}; SUM = []
for ft in FOOTS:
    for z in ZS:
        Z["set_z"](z); HB = L["HB"]; vs = X.vstar(ft, z)
        for k in KS:
            loc = {J: [] for J in ("FZS1", "XJ1", "BJ1", "H")}
            for hb in HB:
                CUR[0] = 0.0
                if F["v_vir"](hb) > vs: continue
                CUR[0] = 0.0; _, _, i0 = layout(hb, ft, mode="B")
                if i0.get("regime") == "L": continue
                Rk = XL.rsurf_com(hb, ft, z, XL.COL_K[k], 1.0); Rzv = XL.rsurf_com(hb, ft, z, XL.COL_ZV, 1.0)
                if Rk <= 0: continue
                tag = dict(z=z, k=k, lM=float(math.log10(hb["M"])), lMb=float(math.log10(Z["Mb_fold"](hb, ft) / Z["h"])),
                           Rk_rta=float(Rk / hb["rta"]), Rzv_Rk=float(Rzv / Rk))
                loc["FZS1"].append(dict(tag, **row_fzs1(hb, ft, Rk, Rzv)))
                loc["XJ1"].append(dict(tag, **row_xj1(hb, ft, z, vs, k, Rk, Rzv)))
                b = row_bj1(hb, ft, z, vs, k, Rzv)
                if b is not None: loc["BJ1"].append(dict(tag, **b))
                loc["H"].append(dict(tag, **row_h(hb, ft, Rk, Rzv)))
            for J in loc: ROWS[ft][J] += loc[J]
            f_, x_, b_, h_ = loc["FZS1"], loc["XJ1"], loc["BJ1"], loc["H"]
            def rng(v): return f"{min(v):+.4f} to {max(v):+.4f}" if v else "none"
            und = [d for d in b_ if d["branch"] == "under"]; ovr = [d for d in b_ if d["branch"] == "over"]
            xr = [d["nratio"] for d in x_ if np.isfinite(d["nratio"])]
            br_ = [d["nratio"] for d in ovr if np.isfinite(d["nratio"])]
            line = (f"[{ft}] z {z} k {k}: n {len(x_)} | FZS1 s {rng([d['s'] for d in f_])}, |s-1| max {max(abs(d['s'] - 1) for d in f_):.3f} "
                    f"| XJ1 t {rng([d['t'] for d in x_])}, dQ_k {rng([d['dQk'] for d in x_])}, dQ_zv {rng([d['dQzv'] for d in x_])}, "
                    f"N_in/N_out<0.999 {sum(v < 0.999 for v in xr)} / >1.001 {sum(v > 1.001 for v in xr)} "
                    f"| BJ1 under {len(und)} over {len(ovr)}, dQ_k over {rng([d['dQk'] for d in ovr])}, R_set/R_k over {rng([d['Rs_Rk'] for d in ovr])}, "
                    f"T2k residual under max {max([d['t2k'] for d in und], default=0):.3f}, over N_in/N_out<0.999 {sum(v < 0.999 for v in br_)} / >1.001 {sum(v > 1.001 for v in br_)} "
                    f"| H distinct from XJ1 {sum(d['distinct'] for d in h_)}, t_h {rng([d['th'] for d in h_])}, R_h/R_k {rng([d['Rh_Rk'] for d in h_])}")
            P(line)

# ------------------------------------------------------------------ words
WORDS = {}; MISSING = ("interface velocity and front-speed history, lambda and P at the junction (T3: normal current, "
                       "LFS1 neutrality); the delivered-charge history (which charge crosses R_k)")
for ft in FOOTS:
    W = {}; detail = {}
    for J in ("FZS1", "XJ1", "BJ1", "H"):
        R_ = ROWS[ft][J]
        t1 = dict(a=max(d["t1a"] for d in R_), b=min(d["t1b"] for d in R_), c=max(d["t1c"] for d in R_))
        t1ok = t1["a"] <= TOL_T1 and t1["b"] >= -TOL_T1 and t1["c"] <= TOL_T1
        t2a = max(d["t2a"] for d in R_); t2k = max(d["t2k"] for d in R_)
        nfail2a = sum(d["t2a"] > TOL_T2 for d in R_); nfail2k = sum(d["t2k"] > TOL_T2 for d in R_)
        detail[J] = dict(n=len(R_), T1=t1, T1_pass=bool(t1ok), T2a_max=t2a, T2a_fail_rows=nfail2a, T2k_max=t2k, T2k_fail_rows=nfail2k)
        def word(t2val):
            if not t1ok: return "EXCLUDED BY T1"
            if t2val > TOL_T2: return None
            return f"NOT DECIDED (missing: {MISSING})"
        w1 = word(t2a); w1 = w1 if w1 else "EXCLUDED BY T2"
        w2 = word(t2k); w2 = w2 if w2 else "EXCLUDED BY T2k"
        W[J] = dict(primary=w1, caustic_rule=w2)
    U_H = detail["H"]["T1_pass"] and detail["H"]["T2a_fail_rows"] == 0
    prim = [W[J]["primary"] for J in ("FZS1", "XJ1", "BJ1")]
    if sum(w.startswith("SELECTED") for w in prim) == 1: lane = "ONE JUNCTION SELECTED"
    elif sum(w.startswith("ALLOWED") for w in prim) >= 2: lane = "SEVERAL ALLOWED"
    elif all(w.startswith("EXCLUDED") for w in prim): lane = "NONE ALLOWED"
    else: lane = "NOT DECIDABLE FROM THE ACTION"
    WORDS[ft] = dict(junctions=W, detail=detail, U_hybrid_passes_T1_T2a=bool(U_H), lane=lane)
    P(f"[{ft}] words (T3 NOT EVALUABLE for every junction, fixed in the criteria):")
    for J in ("FZS1", "XJ1", "BJ1", "H"):
        dd = detail[J]
        P(f"   {J}: rows {dd['n']}; T1 a {dd['T1']['a']:.1e} b {dd['T1']['b']:.1e} c {dd['T1']['c']:.1e} -> {'pass' if dd['T1_pass'] else 'FAIL'}; "
          f"T2a max {dd['T2a_max']:.3e} ({dd['T2a_fail_rows']} rows over); T2k max {dd['T2k_max']:.3e} ({dd['T2k_fail_rows']} rows over) "
          f"=> {W[J]['primary'].split(' (')[0]} | as the caustic rule's junction: {W[J]['caustic_rule'].split(' (')[0]}")
    P(f"   U: hybrid H passes T1 and T2a on every row: {U_H}; lane word: {lane}")
P(f"missing items named in every NOT DECIDED: {MISSING}")
P(f"wall {time.time() - T0:.1f} s")
P("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
suf = "" if MODE == "main" else f"_MUTATE_{MODE}"
json.dump(dict(lane="JNC1", criteria_sha256="22810b75fdad8f45b44eda71371f3cd2ce75caecf9b4704a16b6277578922615", mode=MODE,
               KA=KA, KA_all=KA_ALL, words=WORDS, rows=ROWS, note="kappa = 1/2 FITTED; not theory closed. Adopts nothing."),
          open(os.path.join(HERE, f"jnc1_account{suf}.json"), "w"), default=float)
open(os.path.join(HERE, f"jnc1_account{suf}.out"), "w").write("\n".join(OUT) + "\n")
