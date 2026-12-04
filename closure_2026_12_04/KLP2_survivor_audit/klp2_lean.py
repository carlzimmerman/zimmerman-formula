#!/usr/bin/env python3
"""KLP2 stage 4: Farkas certificates in Lean that KLP1's Question C programme at t = 0.05 (class B1; B2 is a subset) is
infeasible at each y_e of its 41-point grid, per footing (FROZEN_CRITERIA section 4).

Construction (exact integers, Python ints / Fractions):
  rows: KLP1's build() (klp1_lp.py @ d5f20180ee, D3 coefficients from KLP1's cache): A_ub, both signs of A_eq, and the box
  as rows. Farkas multipliers by HiGHS on the row-normalised system (lambda >= 0, sum lambda_k a_k = 0, sum lambda_k b_k = -1,
  minimise sum lambda); rows with zero multiplier are dropped. Non-box rows are scaled by 2^(60 - ceil log2 max|a|) and
  rounded to integers, rhs rounded up; integer multipliers Lambda_k = round(2^40 lambda_k / (s_k sigma_k)) x 2^64; the
  integer residual is cancelled exactly by box rows with coefficient +-2^64 and outward-rounded bounds; the combined
  right-hand side lamB must be negative. Lean re-checks every product and sum with `decide +kernel` and concludes False
  from any x satisfying the listed rows (weak duality with a zero objective).
Nearest feasibility: t_feas(y_e) = smallest band half-width at which the programme at that y_e is feasible (bisection to
0.001 dex on [0.05, 0.5]). Twin (one per footing, at the y_e with the smallest t_feas): the same rows and multipliers with
the box rows' bounds recomputed for the band at t_feas + 0.01 and lamB recomputed honestly; it must fail to compile.
Writes lean/KLP2_C005_<foot>_<i>.lean, lean/KLP2_C005_<foot>_TWIN.lean and lean_cert.json.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import json
import math
import os
import sys
from fractions import Fraction

import numpy as np
from scipy.optimize import linprog

import klp2_common as K

LP, C = K.LP, K.C
HDR = open(os.path.join(K.HERE, "lean_header.lean.txt")).read()
LEAN = os.path.join(K.HERE, "lean"); os.makedirs(LEAN, exist_ok=True)
T0, CLS, TP, KBOX = 0.05, "B1", 40, 64
D = 2 ** KBOX


def scale_pow(vals):
    m = max(abs(float(v)) for v in vals)
    return 1 if m == 0 else 2 ** (60 - math.ceil(math.log2(m)))


def ceil_frac(fr):
    return -((-fr.numerator) // fr.denominator)


def floor_frac(fr):
    return fr.numerator // fr.denominator


def rows_of(L):
    """non-box rows (a, b) of the float programme: A_ub, then +A_eq, -A_eq."""
    out = [(L["A_ub"][k], float(L["b_ub"][k])) for k in range(L["A_ub"].shape[0])]
    for k in range(L["A_eq"].shape[0]):
        out.append((L["A_eq"][k], float(L["b_eq"][k]))); out.append((-L["A_eq"][k], -float(L["b_eq"][k])))
    return out


def box_of(R, ye, t):
    """lb, ub exactly as build() makes them, without its early return (so an empty box is visible)."""
    G = R.G; et = R.eta
    lb = np.zeros(G.n); ub = np.where(G.y <= ye, et / G.y - 1.0, et / ye - 1.0)
    m = (G.y >= 0.1 * (1 - 1e-12)) & (G.y <= 30 * (1 + 1e-12))
    lb[m] = np.maximum(lb[m], LP.nu_rar(G.y[m]) * 10 ** (-t) - 1.0)
    ub[m] = np.minimum(ub[m], LP.nu_rar(G.y[m]) * 10 ** t - 1.0)
    return np.maximum(lb, 0.0), ub


def farkas(L, lb, ub):
    rows = rows_of(L); n = L["n"]
    m = len(rows)
    sc = np.array([max(np.abs(a).max(), 1e-300) for a, _ in rows])
    A = np.zeros((n + 1, m + 2 * n))
    for k, (a, b) in enumerate(rows):
        A[:n, k] = a / sc[k]; A[n, k] = b / sc[k]
    for i in range(n):
        A[i, m + i] = 1.0; A[n, m + i] = ub[i]           # x_i <= ub_i
        A[i, m + n + i] = -1.0; A[n, m + n + i] = -lb[i]  # -x_i <= -lb_i
    rhs = np.zeros(n + 1); rhs[n] = -1.0
    r = linprog(np.ones(m + 2 * n), A_eq=A, b_eq=rhs, bounds=[(0, None)] * (m + 2 * n), method="highs",
                options={"primal_feasibility_tolerance": 1e-10, "dual_feasibility_tolerance": 1e-10})
    if r.status != 0:
        return None
    return rows, sc, r.x[:m]


def certificate(L, lb, ub):
    f = farkas(L, lb, ub)
    if f is None:
        return None
    rows, sc, lam = f; n = L["n"]
    prog, lams, used = [], [], []
    R = [0] * n
    for k, ((a, b), l) in enumerate(zip(rows, lam)):
        if l <= 0:
            continue
        sk = scale_pow(a)
        aI = {i: int(round(float(v) * sk)) for i, v in enumerate(a) if int(round(float(v) * sk)) != 0}
        Lam = int(round((2 ** TP) * l * (2.0 ** 60) / (sc[k] * sk)))      # multiplier of the integer row aI ~ sk a
        if not aI or Lam == 0:
            continue
        bI = ceil_frac(Fraction(b) * sk)
        prog.append((aI, bI)); lams.append(Lam * D); used.append(k)
        for i, v in aI.items():
            R[i] += Lam * v
    nbox = 0
    for i in range(n):
        if R[i] > 0:      # lower-bound row  -D x_i <= -floor(D lb_i)
            prog.append(({i: -D}, -floor_frac(Fraction(float(lb[i])) * D))); lams.append(R[i]); nbox += 1
        elif R[i] < 0:    # upper-bound row  D x_i <= ceil(D ub_i)
            prog.append(({i: D}, ceil_frac(Fraction(float(ub[i])) * D))); lams.append(-R[i]); nbox += 1
    acc = [0] * n
    for (aI, _), l in zip(prog, lams):
        for i, v in aI.items():
            acc[i] += l * v
    assert all(v == 0 for v in acc), "residual not cancelled"
    assert all(l >= 0 for l in lams)
    lamB = sum(l * b for (_, b), l in zip(prog, lams))
    return dict(n=n, prog=prog, lams=lams, lamB=lamB, used_rows=used, n_box=nbox, n_rows=len(prog))


def with_box(cert, lb, ub):
    """the same rows and multipliers with the box rows' bounds recomputed (twin)."""
    prog = []
    for aI, b in cert["prog"]:
        if len(aI) == 1 and abs(next(iter(aI.values()))) == D:
            i, v = next(iter(aI.items()))
            b = -floor_frac(Fraction(float(lb[i])) * D) if v < 0 else ceil_frac(Fraction(float(ub[i])) * D)
        prog.append((aI, b))
    lamB = sum(l * b for (_, b), l in zip(prog, cert["lams"]))
    return dict(cert, prog=prog, lamB=lamB)


def lean_file(name, cert, ye, foot, note):
    def row(aI):
        return "[" + ", ".join(f"({i}, {v})" for i, v in sorted(aI.items())) + "]"
    n = cert["n"]
    L = [HDR, "end KLP2\n", f"namespace {name}\nopen KLP2\n", "set_option maxRecDepth 1000000", "set_option maxHeartbeats 0",
         f"-- {note}", f"-- footing {foot}, class B1, t = 0.05 dex, y_e = {ye!r}; {cert['n_rows']} rows listed ({cert['n_box']} box rows)",
         f"def cD : List ℤ := List.replicate {n} 0",
         "def prog : List (Row × ℤ) := [\n  " + ",\n  ".join(f"({row(a)}, {b})" for a, b in cert["prog"]) + "]",
         f"def lams : List ℤ := [{', '.join(str(v) for v in cert['lams'])}]",
         f"theorem c_len : cD.length = {n} := by decide +kernel",
         "theorem c_nn : lams.all (fun l => decide (0 ≤ l)) = true := by decide +kernel",
         f"theorem c_idx : prog.all (fun c => c.1.all (fun p => decide (p.1 < {n}))) = true := by decide +kernel",
         f"theorem c_zero : accum cD (lams.zip prog) = List.replicate {n} 0 := by decide +kernel",
         f"theorem c_val : lamB (lams.zip prog) = {cert['lamB']} := by decide +kernel",
         f"""/-- certified under the stated inputs: no real x satisfies every listed row (Farkas: the non-negative combination of the
rows has zero left-hand side and right-hand side {cert['lamB']}). -/
theorem infeasible (x : ℕ → ℝ) (h : ∀ c ∈ prog, ev c.1 x ≤ (c.2 : ℝ)) : False := by
  have hw := weak_duality {n} cD prog lams x c_len c_nn c_idx c_zero h
  have h0 : dot cD 0 x = 0 := dot_replicate_zero {n} 0 x
  rw [c_val, h0] at hw
  norm_num at hw
#print axioms infeasible
end {name}
"""]
    return "\n".join(L)


def t_feas(R, ye, lo=0.05, hi=0.5):
    def feas(t):
        L = LP.build(R, ye, CLS, "C", t=t)
        return L is not None and LP.solve(L)["status"] == 0
    if not feas(hi):
        return None
    for _ in range(12):
        mid = 0.5 * (lo + hi)
        if feas(mid):
            hi = mid
        else:
            lo = mid
        if hi - lo < 0.001:
            break
    return hi


def main():
    out = {}
    feet = sys.argv[1:] or ["canonical", "alt"]
    for foot in feet:
        R = K.resp(foot)
        lo, hi = LP.ye_band_interval(R.eta, T0)
        grid = np.geomspace(lo, hi, 41)
        rec = []
        for i, ye in enumerate(grid):
            lb, ub = box_of(R, ye, T0)
            L = LP.build(R, ye, CLS, "C", t=T0)
            s_ = LP.solve(L) if L is not None else None
            fl = "box empty" if L is None else ("FEASIBLE" if s_["status"] == 0 else f"infeasible (status {s_['status']})")
            tf = t_feas(R, ye)
            if L is None:
                k = int(np.argmax(lb - ub))
                cert = dict(n=R.G.n, prog=[({k: D}, ceil_frac(Fraction(float(ub[k])) * D)), ({k: -D}, -floor_frac(Fraction(float(lb[k])) * D))],
                            lams=[1, 1], used_rows=[], n_box=2, n_rows=2)
                cert["lamB"] = sum(l * b for (_, b), l in zip(cert["prog"], cert["lams"]))
            else:
                cert = certificate(L, lb, ub)
            name = f"KLP2_C005_{foot[:3]}_{i:02d}"
            row = dict(i=i, ye=float(ye), float_status=fl, t_feas=tf, file=f"lean/{name}.lean")
            if cert is None or cert["lamB"] >= 0:
                row["certificate"] = "NONE (Farkas LP failed or lamB >= 0)"
            else:
                open(os.path.join(LEAN, name + ".lean"), "w").write(
                    lean_file(name, cert, float(ye), foot, f"KLP2 Question C infeasibility, grid point {i} of 41"))
                row.update(certificate="written", n_rows=cert["n_rows"], n_box=cert["n_box"], lamB_sign=-1,
                           lamB_digits=len(str(abs(cert["lamB"]))))
                row["_cert"] = cert; row["_L"] = (lb, ub)
            rec.append(row)
            print(f"{foot} {i:02d} y_e {ye:.5f}: float {fl}; t_feas {tf}; certificate {row['certificate']}" +
                  (f" ({row['n_rows']} rows, {row['n_box']} box)" if 'n_rows' in row else ""), flush=True)
        R.save()
        # twin at the y_e nearest feasibility
        cand = [r for r in rec if r.get("certificate") == "written" and r["t_feas"] is not None]
        tw = min(cand, key=lambda r: r["t_feas"])
        tt = round(tw["t_feas"] + 0.01, 4)
        lb2, ub2 = box_of(R, tw["ye"], tt)
        L2 = LP.build(R, tw["ye"], CLS, "C", t=tt)
        fl2 = L2 is not None and LP.solve(L2)["status"] == 0
        twin = with_box(tw["_cert"], lb2, ub2)
        name = f"KLP2_C005_{foot[:3]}_TWIN"
        open(os.path.join(LEAN, name + ".lean"), "w").write(
            lean_file(name, twin, tw["ye"], foot, f"PLANTED TWIN: grid point {tw['i']} with the band widened to t = {tt} (float programme feasible: {fl2}); must fail to compile"))
        print(f"{foot} TWIN at grid point {tw['i']} (t_feas {tw['t_feas']:.4f}): band t = {tt}, float feasible {fl2}, recomputed lamB sign "
              f"{'negative' if twin['lamB'] < 0 else 'non-negative'}", flush=True)
        for r in rec:
            r.pop("_cert", None); r.pop("_L", None)
        out[foot] = dict(grid=rec, twin=dict(i=tw["i"], ye=tw["ye"], t=tt, float_feasible=bool(fl2), lamB_negative=bool(twin["lamB"] < 0),
                                             file=f"lean/{name}.lean"),
                         nearest=sorted(((r["t_feas"], r["i"]) for r in rec if r["t_feas"] is not None))[:5])
    prev = json.load(open(os.path.join(K.HERE, "lean_cert.json"))) if os.path.exists(os.path.join(K.HERE, "lean_cert.json")) else {}
    prev.update(out)
    json.dump(prev, open(os.path.join(K.HERE, "lean_cert.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
