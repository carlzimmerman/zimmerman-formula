#!/usr/bin/env python3
"""KLP1 stage 4: weak-duality certificates in Lean for the headline optima (Question A at t = 0.05 and Question B, per footing
and class), from cache/headline_lps.pkl written by klp1_lp.py. Exact integer arithmetic (Python Fractions / ints).
Construction (FROZEN_CRITERIA section 6):
  rows of the float programme (A_ub and both signs of A_eq) are scaled by 2^(60 - ceil log2 max|a|) and rounded to integers, the
  right-hand side rounded up (a relaxation of the rounded row); the objective likewise; the HiGHS row duals are rounded to
  integers after multiplication by T = 2^20 Sc / s_k; the integer residual of T c + sum Lambda_k a_k is cancelled EXACTLY by
  box rows (coefficient +-2^64, bounds rounded outward, a relaxation of the float box), after multiplying everything by 2^64.
  The bound is -lamB / (T 2^64 Sc); Lean re-computes every product and sum with `decide +kernel`.
Writes lean/<name>.lean, lean/<name>_TWIN.lean (claims a bound beyond the float optimum; must fail) and lean_cert.json.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import json
import math
import os
import pickle
import sys
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
HDR = open(os.path.join(HERE, "lean_header.lean.txt")).read()
KBOX = 64
TPOW = 20


def scale_pow(vals):
    m = max(abs(float(v)) for v in vals)
    if m == 0:
        return 1
    return 2 ** (60 - math.ceil(math.log2(m)))


def ceil_frac(fr):
    return -((-fr.numerator) // fr.denominator)


def certify(L, s):
    n = L["nvar"]
    rows = []      # (dict idx->int, bI int, lam float)
    m_ub = -np.asarray(s["duals"]["ineq"]); m_eq = np.asarray(s["duals"]["eq"])
    # HiGHS: c = A_ub^T m_ub + A_eq^T m_eq + m_lo + m_up with m_ub <= 0 ; multiplier of row a x <= b is -m_ub
    for k in range(L["A_ub"].shape[0]):
        rows.append((L["A_ub"][k], L["b_ub"][k], max(0.0, float(m_ub[k]))))
    for k in range(L["A_eq"].shape[0]):
        mu = float(m_eq[k])
        rows.append((L["A_eq"][k], L["b_eq"][k], max(0.0, -mu)))
        rows.append((-L["A_eq"][k], -L["b_eq"][k], max(0.0, mu)))
    Sc = scale_pow(L["c"])
    cI = [int(round(float(v) * Sc)) for v in L["c"]]
    prog, lams = [], []
    R = [(2 ** TPOW) * ci for ci in cI]
    for a, b, lam in rows:
        sk = scale_pow(a)
        aI = {i: int(round(float(v) * sk)) for i, v in enumerate(a) if int(round(float(v) * sk)) != 0}
        bI = ceil_frac(Fraction(float(b)) * sk)
        Lam = int(round((2 ** TPOW) * Sc * lam / sk))
        if not aI:
            continue
        prog.append((aI, bI)); lams.append(Lam)
        for i, v in aI.items():
            R[i] += Lam * v
    # multiply by 2^KBOX and cancel the residual with box rows
    sig = 2 ** KBOX
    lams = [l * sig for l in lams]
    R = [r * sig for r in R]
    for i in range(n):
        lb, ub = Fraction(float(L["lb"][i])), Fraction(float(L["ub"][i]))
        uI = ceil_frac(ub * sig); lI = (lb * sig).numerator // (lb * sig).denominator      # outward rounding
        if R[i] > 0:     # lower-bound row  -sig x_i <= -lI
            prog.append(({i: -sig}, -lI)); lams.append(R[i] // sig)
        elif R[i] < 0:   # upper-bound row  sig x_i <= uI
            prog.append(({i: sig}, uI)); lams.append(-R[i] // sig)
        else:
            continue
    cD = [(2 ** TPOW) * sig * ci for ci in cI]
    # exact check in Python
    acc = list(cD)
    for (aI, bI), l in zip(prog, lams):
        for i, v in aI.items():
            acc[i] += l * v
    assert all(v == 0 for v in acc), "residual not cancelled"
    assert all(l >= 0 for l in lams)
    lamB = sum(l * b for (aI, b), l in zip(prog, lams))
    den = (2 ** TPOW) * sig * Sc
    bound = Fraction(-lamB, den)
    return dict(n=n, cD=cD, prog=prog, lams=lams, lamB=lamB, den=den, bound=bound, float_fun=float(s["fun"]), Sc=Sc)


def lean_file(name, C, claim, twin=False):
    def row(aI):
        return "[" + ", ".join(f"({i}, {v})" for i, v in sorted(aI.items())) + "]"
    L = [HDR, f"\nnamespace {name}\nopen KLP1\n"]
    L.append(f"def cD : List ℤ := [{', '.join(str(v) for v in C['cD'])}]")
    L.append("def prog : List (Row × ℤ) := [\n  " + ",\n  ".join(f"({row(a)}, {b})" for a, b in C["prog"]) + "]")
    L.append(f"def lams : List ℤ := [{', '.join(str(v) for v in C['lams'])}]")
    n = C["n"]
    L.append("set_option maxRecDepth 1000000")
    L.append("set_option maxHeartbeats 0")
    L.append(f"theorem c_len : cD.length = {n} := by decide +kernel")
    L.append("theorem c_nn : lams.all (fun l => decide (0 ≤ l)) = true := by decide +kernel")
    L.append(f"theorem c_idx : prog.all (fun c => c.1.all (fun p => decide (p.1 < {n}))) = true := by decide +kernel")
    L.append(f"theorem c_zero : accum cD (lams.zip prog) = List.replicate {n} 0 := by decide +kernel")
    L.append(f"theorem c_val : lamB (lams.zip prog) = {C['lamB']} := by decide +kernel")
    numT = -C["lamB"] if not twin else -((-claim * C["den"]).__floor__())      # claim numerator over the common denominator
    L.append(f"""/-- certified under the stated inputs: every x satisfying the listed rows has objective (dot cD 0 x) / {C['den']}
at least ({numT}) / {C['den']} (= {float(Fraction(numT, C['den'])):.10g}). -/
theorem certified (x : ℕ → ℝ) (h : ∀ c ∈ prog, ev c.1 x ≤ (c.2 : ℝ)) :
    (({numT} : ℤ) : ℝ) / {C['den']} ≤ dot cD 0 x / {C['den']} := by
  have hw := weak_duality {n} cD prog lams x c_len c_nn c_idx c_zero h
  rw [c_val] at hw
  gcongr
  exact_mod_cast hw
#print axioms certified
end {name}
""")
    return "\n".join(L)


def main():
    H = pickle.load(open(os.path.join(HERE, "cache", "headline_lps.pkl"), "rb"))
    os.makedirs(os.path.join(HERE, "lean"), exist_ok=True)
    out = {}
    keys = sys.argv[1:] or sorted(H)
    for key in keys:
        L, s = H[key]
        C = certify(L, s)
        name = "KLP1_" + key.replace(".", "p")
        nm = name.replace("canonical", "can")
        # twin: claim beyond the float optimum by 1e-3 of the objective scale (A: Park-line units; B: proxy units)
        twin_claim = Fraction(C["float_fun"]) + Fraction(1, 1000)
        open(os.path.join(HERE, "lean", nm + ".lean"), "w").write(lean_file(nm, C, C["bound"]))
        open(os.path.join(HERE, "lean", nm + "_TWIN.lean"), "w").write(lean_file(nm + "_TWIN", C, twin_claim, twin=True))
        out[key] = dict(file=f"lean/{nm}.lean", twin=f"lean/{nm}_TWIN.lean", float_optimum=C["float_fun"], certified_bound=float(C["bound"]),
                        gap=C["float_fun"] - float(C["bound"]), rows=len(C["prog"]), nvar=C["n"], twin_claim=float(twin_claim),
                        sense="min |Q2| / Park (A)" if key.startswith("A") else "min -P, i.e. P <= -bound (B)")
        print(key, out[key], flush=True)
    json.dump(out, open(os.path.join(HERE, "lean_cert.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
