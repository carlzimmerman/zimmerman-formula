#!/usr/bin/env python3
"""H2N5 code link (criteria FROZEN_CRITERIA.md, bc824056cc, gap 2).

For each case H2N3 ran (l = 1, 2, 3, 4, 8; nd = 16, 32, 64; B4, B5; canonical, alt separately) this script uses H2N3's
own `profiles`, `stiff`, `fpp`, `load_bg` (h2n3_check.py imported read-only, only if its bytes equal the blob at
5c27df068b) to assemble the code's L and A (mode "true"), and builds D, F, Ai itself from the code's float
coefficients taken as exact rationals:
  (i)   A_code vs D^T Ai D, L_code vs D^T F D (exact rationals), rel tol 1e-13; A_code, L_code bitwise symmetric;
        D^T Ai D and D^T F D positive definite by exact LDL^T pivots.
  (ii)  radial block of D (interior faces + Dirichlet outer face) unit upper triangular (det 1): D injective.
  (iii) 0 < Ai_ff <= K^-1 F_ff for every row, K = 1, exact.
  (iv)  max |Y| over every face and cell value used, < 1.
  (v)   g_i >= c0 for the Lean rationals of H2N2 and the decimals quoted by H2N3, exact comparison.
Twins: TW1 one face with Ai = 2 F (H = K/2): (iii) must fail. TW2 one off-diagonal entry of A_code times (1 + 1e-6):
(i) must fail. Run: caffeinate -i nice -n 17 python3 -I -B h2n5_codelink.py
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import os, sys, json, time, hashlib, importlib.util, subprocess, warnings
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
from fractions import Fraction as Fr
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from h2n5_sources import pinned, H2N3_CHECK, ROOT, PIN

TOL = 1e-13
C0_LEAN = {("B4", "canonical"): Fr(681, 250000000000000), ("B5", "canonical"): Fr(6803, 10000000000),
           ("B4", "alt"): Fr(711, 1250000000000000), ("B5", "alt"): Fr(711, 5000000000)}
C0_QUOTED = {("B4", "canonical"): Fr("2.727e-12"), ("B4", "alt"): Fr("5.691e-13"),
             ("B5", "canonical"): Fr("6.817e-7"), ("B5", "alt"): Fr("1.423e-7")}


def load_h2n3():
    path = os.path.join(ROOT, H2N3_CHECK)
    blob = pinned(H2N3_CHECK)
    disk = open(path, "rb").read()
    if hashlib.sha256(blob).hexdigest() != hashlib.sha256(disk).hexdigest():
        raise SystemExit("h2n3_check.py on disk differs from the pinned blob: stop")
    spec = importlib.util.spec_from_file_location("h2n3_check", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod, hashlib.sha256(disk).hexdigest()


def rows_D(n):
    """D as a list of sparse integer rows (dict col -> value); radial faces 1..n-1, outer face n, then n angular rows."""
    R = [{k - 1: 1, k: -1} for k in range(1, n)] + [{n - 1: 1}]
    A = [{i: 1} for i in range(n)]
    return R, A


def weights(rf, rc, af, ac, l):
    """Exact rational row weights from the code's float inputs: radial c_k = af_k rf_k^2 / drc_k, angular ac l(l+1) dr."""
    n = len(rc)
    wr = []
    for k in range(1, n):
        wr.append(Fr(float(af[k])) * Fr(float(rf[k] ** 2)) / Fr(float(rc[k] - rc[k - 1])))
    wr.append(Fr(float(af[n])) * Fr(float(rf[n] ** 2)) / Fr(float(rf[n] - rc[n - 1])))
    dr = rf[1:] - rf[:-1]
    wa = [Fr(float(ac[i])) * (l * (l + 1)) * Fr(float(dr[i])) for i in range(n)]
    return wr, wa


def DtWD(R, Aang, wr, wa, n):
    M = {}
    for rows, ws in ((R, wr), (Aang, wa)):
        for row, w in zip(rows, ws):
            items = list(row.items())
            for a, va in items:
                for b, vb in items:
                    M[(a, b)] = M.get((a, b), Fr(0)) + w * va * vb
    return M


def residual(Mcode, Mex):
    """max |Mcode - Mex| / max |Mex|, exact on the band, plus exact zero check outside it."""
    n = Mcode.shape[0]
    mx = max(abs(v) for v in Mex.values())
    res = Fr(0)
    for (a, b), v in Mex.items():
        d = abs(Fr(float(Mcode[a, b])) - v)
        if d > res:
            res = d
    mask = np.ones((n, n), bool)
    for (a, b) in Mex:
        mask[a, b] = False
    outside = float(np.abs(Mcode[mask]).max()) if mask.any() else 0.0
    return float(res / mx), outside


def ldl_pd(Mex, n):
    """Exact LDL^T of a symmetric tridiagonal matrix: True if every pivot > 0."""
    d = Mex[(0, 0)]
    if d <= 0:
        return False, 0
    for j in range(1, n):
        b = Mex.get((j - 1, j), Fr(0))
        d = Mex[(j, j)] - b * b / d
        if d <= 0:
            return False, j
    return True, n


def radial_unit_triangular(R, n):
    for r, row in enumerate(R):
        if row.get(r) != 1:
            return False
        if any(c < r for c in row):
            return False
    return len(R) == n


def main(outp):
    t0 = time.time()
    m3, h3sha = load_h2n3()
    warnings.simplefilter("ignore")
    res = dict(pin=PIN, h2n3_check_sha256=h3sha, tol=TOL, cases=[], per=dict())
    for foot in ("canonical", "alt"):
        for bg in ("B4", "B5"):
            mp = subprocess.run(["memory_pressure"], capture_output=True, text=True).stdout.strip().split("\n")[-1]
            B, shaok = m3.load_bg(bg, foot)
            agg = dict(bg_sha_ok=bool(shaok), max_rel_A=0.0, max_rel_L=0.0, max_outside=0.0, sym=True, pd=True,
                       inj=True, HK=True, maxY_grid=0.0, maxY_raw=0.0, Ylt1=True, min_g=None, g_ge_lean=True,
                       g_ge_quoted=True, c0_lean=str(C0_LEAN[(bg, foot)]), c0_quoted=str(C0_QUOTED[(bg, foot)]),
                       tw1_bites=True, tw2_bites=True, tw1_min_eig=None, max_rel_Dm=0.0, min_sv_D=None,
                       max_Ai_over_F=0.0, memory=mp)
            for nd in m3.NDS:
                P = m3.profiles(B, bg, nd)
                rf, rc, Yf, Yc = P["rf"], P["rc"], P["Yf"], P["Yc"]
                n = len(rc)
                G = m3.GAM * m3.fpp(P["q_c"])
                gmin = min(Fr(float(x)) for x in G)
                g_lean = all(Fr(float(x)) >= C0_LEAN[(bg, foot)] for x in G)
                g_quot = all(Fr(float(x)) >= C0_QUOTED[(bg, foot)] for x in G)
                Ylt1 = bool(Yf.max() < 1 and Yc.max() < 1 and P["maxY_raw"] < 1)
                R, Aang = rows_D(n)
                inj = radial_unit_triangular(R, n)
                Dfl = np.zeros((2 * n, n))
                for r, row in enumerate(R + Aang):
                    for c, v in row.items():
                        Dfl[r, c] = v
                min_sv = float(np.linalg.svd(Dfl, compute_uv=False).min())
                af, ac = (1 - Yf) ** 2, 1 - Yc
                for l in m3.LS:
                    Lm = m3.stiff(rf, rc, np.ones(n + 1), np.ones(n), l)
                    Am = m3.stiff(rf, rc, af, ac, l)
                    Dm = m3.stiff(rf, rc, Yf * (2 - Yf), Yc, l)
                    Fr_r, Fa = weights(rf, rc, np.ones(n + 1), np.ones(n), l)
                    Ar_r, Aa = weights(rf, rc, af, ac, l)
                    Lex = DtWD(R, Aang, Fr_r, Fa, n)
                    Aex = DtWD(R, Aang, Ar_r, Aa, n)
                    rA, oA = residual(Am, Aex)
                    rL, oL = residual(Lm, Lex)
                    sym = bool(np.array_equal(Am, Am.T) and np.array_equal(Lm, Lm.T))
                    pdA, _ = ldl_pd(Aex, n)
                    pdL, _ = ldl_pd(Lex, n)
                    HK = all(Fr(0) < a <= f for a, f in zip(Ar_r + Aa, Fr_r + Fa))
                    ratio = max(float(a / f) for a, f in zip(Ar_r + Aa, Fr_r + Fa))
                    rDm = float(np.abs(Dm - (Lm - Am)).max() / np.abs(Dm).max())
                    # TW1: H = K/2 on the interior face k* = n // 2 (row index k* - 1)
                    ks = n // 2
                    Ar_t = list(Ar_r)
                    Ar_t[ks - 1] = 2 * Fr_r[ks - 1]
                    tw1_HK = all(Fr(0) < a <= f for a, f in zip(Ar_t + Aa, Fr_r + Fa))
                    cA = float(Ar_t[ks - 1]) - float(Ar_r[ks - 1])
                    At = Am.copy(); Dt = Dm.copy()
                    for (a, b, s) in ((ks - 1, ks - 1, 1), (ks, ks, 1), (ks - 1, ks, -1), (ks, ks - 1, -1)):
                        At[a, b] += s * cA; Dt[a, b] -= s * cA
                    W = (rf[1:] ** 3 - rf[:-1] ** 3) / 3
                    Wh = np.sqrt(W)
                    Csc = Wh[:, None] * np.linalg.solve(At, Dt @ np.linalg.solve(Lm, np.diag(Wh)))
                    tw1_eig = float(np.linalg.eigvalsh(0.5 * (Csc + Csc.T))[0])
                    # TW2: largest off-diagonal entry of A_code times (1 + 1e-6)
                    off = np.abs(np.diag(Am, 1))
                    j = int(np.argmax(off))
                    A2 = Am.copy(); A2[j, j + 1] *= (1 + 1e-6)
                    rA2, _ = residual(A2, Aex)
                    tw2_fail_detected = (rA2 > TOL) or (not np.array_equal(A2, A2.T))
                    ok = (rA <= TOL and rL <= TOL and oA == 0 and oL == 0 and sym and pdA and pdL and inj and HK and Ylt1
                          and g_lean and g_quot)
                    rec = dict(foot=foot, bg=bg, nd=nd, l=l, n=n, rel_A=rA, rel_L=rL, outside_band=max(oA, oL), sym=sym,
                               pdA=pdA, pdL=pdL, inj=inj, min_sv_D=min_sv, HK=HK, max_Ai_over_F=ratio,
                               maxY_face=float(Yf.max()), maxY_face_used=float(Yf[1:].max()), maxY_cell=float(Yc.max()),
                               maxY_raw=P["maxY_raw"], Ylt1=Ylt1, min_g=float(gmin), g_ge_c0_lean=g_lean,
                               g_ge_c0_quoted=g_quot, rel_Dm_info=rDm, tw1_HK_holds=tw1_HK, tw1_min_eig_info=tw1_eig,
                               tw2_rel_A=rA2, tw2_detected=bool(tw2_fail_detected), ok=bool(ok))
                    res["cases"].append(rec)
                    agg["max_rel_A"] = max(agg["max_rel_A"], rA); agg["max_rel_L"] = max(agg["max_rel_L"], rL)
                    agg["max_outside"] = max(agg["max_outside"], oA, oL)
                    agg["sym"] &= sym; agg["pd"] &= (pdA and pdL); agg["inj"] &= inj; agg["HK"] &= HK
                    agg["max_Ai_over_F"] = max(agg["max_Ai_over_F"], ratio)
                    agg["maxY_grid"] = max(agg["maxY_grid"], float(Yf.max()), float(Yc.max()))
                    agg["maxY_raw"] = max(agg["maxY_raw"], P["maxY_raw"]); agg["Ylt1"] &= Ylt1
                    agg["min_g"] = float(gmin) if agg["min_g"] is None else min(agg["min_g"], float(gmin))
                    agg["g_ge_lean"] &= g_lean; agg["g_ge_quoted"] &= g_quot
                    agg["tw1_bites"] &= (not tw1_HK); agg["tw2_bites"] &= bool(tw2_fail_detected)
                    agg["tw1_min_eig"] = tw1_eig if agg["tw1_min_eig"] is None else min(agg["tw1_min_eig"], tw1_eig)
                    agg["max_rel_Dm"] = max(agg["max_rel_Dm"], rDm)
                    agg["min_sv_D"] = min_sv if agg["min_sv_D"] is None else min(agg["min_sv_D"], min_sv)
                    print(f"{foot:9s} {bg} nd{nd:3d} l{l} n{n:4d} relA {rA:.2e} relL {rL:.2e} sym {sym} PD {pdA and pdL} "
                          f"inj {inj} HK {HK} Ai/F<= {ratio:.6f} maxY {max(Yf.max(), Yc.max()):.6g} ming {float(gmin):.4e} "
                          f"g>=c0 {g_lean}/{g_quot} TW1 {'bites' if not tw1_HK else 'NO'} (eig {tw1_eig:.2e}) "
                          f"TW2 {'bites' if tw2_fail_detected else 'NO'} ({rA2:.1e}) ok {ok}", flush=True)
            agg["lines"] = dict(i=bool(agg["max_rel_A"] <= TOL and agg["max_rel_L"] <= TOL and agg["max_outside"] == 0
                                       and agg["sym"] and agg["pd"]), ii=agg["inj"], iii=agg["HK"], iv=agg["Ylt1"],
                                v=bool(agg["g_ge_lean"] and agg["g_ge_quoted"]), TW1=agg["tw1_bites"], TW2=agg["tw2_bites"])
            agg["word"] = "PASS" if all(agg["lines"].values()) else "FAIL"
            res["per"][f"{bg}|{foot}"] = agg
    for foot in ("canonical", "alt"):
        res["per"][f"word|{foot}"] = ("PASS" if all(res["per"][f"{bg}|{foot}"]["word"] == "PASS" for bg in ("B4", "B5"))
                                      else "FAIL")
    res["n_cases"] = len(res["cases"])
    res["seconds"] = round(time.time() - t0, 1)
    print("PER", json.dumps(res["per"], indent=1))
    print("cases", res["n_cases"], "seconds", res["seconds"])
    json.dump(res, open(outp, "w"), indent=1)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "h2n5_codelink.json"))
