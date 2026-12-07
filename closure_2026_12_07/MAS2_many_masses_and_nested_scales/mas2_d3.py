#!/usr/bin/env python3
"""MAS2 D3 (POST RESULT; MAS2_D3.md committed alone first). The D1 engine (mas2_d1.py, read-only) with: cutoff
1e-7 x smallest eps (D3a); every search read 0 within 1e-5 eps_j of a member centre (D3b); candidates also at 1e-4,
1e-3, 1e-2 eps_j (D3c). Part B rows and the depth-4/5 information rows; Q1, Q2, Q6 rerun at the D3 cutoff.
  --mutant         D1's cutoff and no exclusion, pair lambda 0.1 depth 2: Q7 must FAIL (exit 1); outputs mas2_d3_MUTATE.*
  --only a,b,...   blocks: controls, pair, mas1best, ring8, pairdeep (default all)
  env MAS2_NPROC   workers (default 8). kappa = 1/2 FITTED. Adopts nothing."""
import sys, os, json, math, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mas2_d1 as d1
mas2, mas1 = d1.mas2, d1.mas1

MUT = "--mutant" in sys.argv
ONLY = sys.argv[sys.argv.index("--only") + 1].split(",") if "--only" in sys.argv else None
EXCL = 0.0 if MUT else 1e-5
TAG = "mas2_d3_MUTATE" if MUT else ("mas2_d3" + ("_" + "_".join(ONLY) if ONLY else ""))

def rmin_d3(pos, eps):
    return (1e-5 if MUT else 1e-7) * float(np.min(eps))
d1.rmin_d1 = rmin_d3                                   # D3a (used by d1.Row in the parent)

_orig_val = d1._val
def _val_d3(key, x):                                   # D3b (workers import this module, so the patch reaches them)
    x = np.asarray(x, float)
    if EXCL > 0 and np.min(np.linalg.norm(d1._W["pos"] - x, axis=1) / d1._W["eps"]) < EXCL:
        return 0.0
    return _orig_val(key, x)
d1._val = _val_d3

out = d1.out
P = d1.P

def peak_row_d3(label, pos, m, eps, members, info=True):
    """d1.peak_row with the D3c candidates; search reads go through the patched _val (exclusion)."""
    t0 = time.time(); R = d1.Row(pos, m, eps); pos = R.pos; eps = R.eps
    dj = {j: d1.nn_dist(pos, j) for j in members}
    U = d1.DIRS26
    C = np.array([pos[j] + f * dj[j] * u for j in members for f in (0.5, 1.0, 2.0) for u in U] +
                 [pos[j] + k * eps[j] * u for j in members for k in (1e-4, 1e-3, 1e-2, 1, 2, 5) for u in U])
    chunks = np.array_split(C, max(1, min(len(C) // 40, 50 * d1.NPROC)))
    sc = np.concatenate(R.pool.map(d1._screen, [c.tolist() for c in chunks]))
    top = np.argsort(-sc)[:50]
    mid = np.array(R.pool.map(d1._mid, C[top].tolist()))
    order = np.argsort(-mid)[:10]
    scale = 0.2 * float(min(dj.values()))
    nm = R.pool.map(d1._nm, [(C[top][i].tolist(), scale, "mid", 200, None) for i in order])
    ends = [x for _, x in nm] + [C[top][order[0]].tolist()]
    mids = [a for a, _ in nm] + [float(mid[order[0]])]
    ok = [np.min(np.linalg.norm(pos - np.array(x), axis=1) / eps) >= EXCL for x in ends]
    fines = [R.A("fine", x) if o else 0.0 for x, o in zip(ends, ok)]
    k = int(np.argmax(fines)); A, x, Amid = fines[k], np.array(ends[k]), mids[k]
    refined = False
    if abs(A - Amid) > 0.01:
        a2, x2 = R.pool.apply(d1._nm, ((x.tolist(), scale, "fine", 60, None),))
        if a2 > A and np.min(np.linalg.norm(pos - np.array(x2), axis=1) / eps) >= EXCL: A, x = a2, np.array(x2)
        refined = True
    A4 = R.A("q4", x); A7 = R.A("q7", x); Q4, Q7 = abs(A4 - A), abs(A7 - A)
    row = {"N": len(pos), "A": A, "at": x.tolist(), "A_mid_at_end": Amid, "fine_refined": refined, "Q4": Q4, "Q7": Q7,
           "Q4_pass": Q4 <= 0.01, "Q7_pass": Q7 <= 0.01, "rmin": R.rmin, "n_candidates": len(C)}
    jn = int(np.argmin(np.linalg.norm(pos - x, axis=1))); row["peak_member"] = jn
    row["peak_dist_over_eps"] = float(np.linalg.norm(pos[jn] - x) / eps[jn])
    if info:
        Cs = []
        for ax in np.eye(3):
            for sg in (1, -1):
                xx = pos[jn] + sg * eps[jn] * ax; Cs.append(R.extra("fine", xx) - d1.Fown(xx, pos[jn], R.m[jn], eps[jn]))
        Cm = np.mean(Cs, 0); row["one_plus_C"] = 1 + float(np.linalg.norm(Cm))
        row["C_spread"] = float(max(np.linalg.norm(c - Cm) for c in Cs))
        feas = np.array([np.min(np.linalg.norm(pos - c, axis=1) / eps) >= 5.0 for c in C])
        if feas.any():
            fi = np.where(feas)[0]; topf = fi[np.argsort(-sc[fi])[:20]]
            midf = np.array(R.pool.map(d1._mid, C[topf].tolist())); of = np.argsort(-midf)[:5]
            nmf = R.pool.map(d1._nm, [(C[topf][i].tolist(), scale, "mid", 200, 5.0) for i in of])
            endsf = [xx for _, xx in nmf] + [C[topf][of[0]].tolist()]
            fo = [R.A("fine", xx) if np.min(np.linalg.norm(pos - np.array(xx), axis=1) / eps) >= 5.0 else 0.0 for xx in endsf]
            ko = int(np.argmax(fo)); row["A_out"] = fo[ko]; row["A_out_at"] = endsf[ko]
    R.close(); row["seconds"] = time.time() - t0
    P(f"  {label:26s} N {len(pos):4d}: A = {A:.4f}  Q4 {Q4:.4f} Q7 {Q7:.4f} {'PASS' if (Q4 <= 0.01 and Q7 <= 0.01) else 'FAIL'}"
      f"  | peak {row['peak_dist_over_eps']:.3g} eps from member {jn}"
      + (f"; 1+|C| {row['one_plus_C']:.4f} (spread {row['C_spread']:.3f}); A_out {row.get('A_out', float('nan')):.4f}" if info else "")
      + f"  [{row['seconds']:.0f} s]")
    return row
d1.peak_row = peak_row_d3

def controls_d3(J):
    P("\n== Controls at the D3 cutoff ==")
    q = mas2.Quad(1e-4, 1e4, 20, 2000)
    x = np.array([0.3, 0.0, 0.0]); e = q.extra(x, np.zeros((1, 3)), np.array([d1.S]), np.array([0.05]), subtract=False)
    ref = np.array(mas1.plummer_F(np.array([0.3]), np.array([0.0]), np.array([0.0]), (0, 0, 0), d1.S, 0.05, f=mas1.f_law)).ravel()
    J["Q1"] = float(np.linalg.norm(e - ref)); P(f"Q1 {J['Q1']:.2e} (line 1e-3) -> {'PASS' if J['Q1'] <= 1e-3 else 'FAIL'}")
    c0 = np.array([0.1, -0.2, 0.05])
    def Ft(Y):
        rho = Y - c0; r = np.linalg.norm(rho, axis=1); rh = rho / np.maximum(r, 1e-300)[:, None]
        w = np.exp(-(r / 0.3) ** 2); zx = np.stack([-rh[:, 1], rh[:, 0], np.zeros(len(rh))], 1)
        return w[:, None] * (-rh + zx)
    def exact(x):
        rho = x - c0; r = np.linalg.norm(rho); return -math.exp(-(r / 0.3) ** 2) * rho / r
    def quadP(q, x, Ffun):
        pts = []; ns = []
        for lr, Dd in zip(q.lr, q.dirs):
            pts.append(x[None, :] - math.exp(lr) * Dd); ns.append(Dd)
        Y = np.concatenate(pts); N = np.concatenate(ns); Rr = Ffun(Y); Rn = np.sum(Rr * N, 1)
        return Ffun(x[None, :])[0] / 3 + (Rr - 3 * Rn[:, None] * N).sum(0) * q.dl / q.ndir
    q6 = mas2.Quad(1e-7 * 0.05, 2e3, 20, 2000)
    Uu = np.random.default_rng(3).normal(size=(4, 3)); Uu /= np.linalg.norm(Uu, axis=1)[:, None]
    J["Q6"] = {}
    for d in (5e-8, 1e-6, 1e-4, 1e-2, 0.1, 0.5, 1e-8):
        err = max(float(np.linalg.norm(quadP(q6, c0 + d * u, Ft) - exact(c0 + d * u))) for u in Uu)
        J["Q6"][f"{d:g}"] = err; P(f"Q6 d {d:g} ({'graded' if d >= 5e-8 else 'information'}): max error {err:.2e}")
    J["Q6_max_graded"] = max(v for k, v in J["Q6"].items() if float(k) >= 5e-8)
    P(f"Q6 graded max {J['Q6_max_graded']:.2e} (line 1e-2) -> {'PASS' if J['Q6_max_graded'] <= 1e-2 else 'FAIL'}")
    J["controls_pass"] = J["Q1"] <= 1e-3 and J["Q6_max_graded"] <= 1e-2
    P("Q2 (Kuzmin) does not depend on the inner cutoff (its quadrature is the frozen Quad(1e-4, 1e4)); D1's 1.70e-3 PASS carries.")

def main():
    J = {"mutant": MUT, "nproc": d1.NPROC, "excl": EXCL}
    P(f"MAS2 D3 {'MUTANT ' if MUT else ''}run; blocks {ONLY or 'all'}; {d1.NPROC} workers; exclusion {EXCL} eps")
    def dump():
        json.dump(J, open(os.path.join(HERE, f"{TAG}.json"), "w"), indent=1, default=float)
        open(os.path.join(HERE, f"{TAG}.out"), "w").write("\n".join(out) + "\n")
    if MUT:
        mp, mm = d1.motifs()["pair"]; pos, m, eps, size = d1.hierarchy_d1(mp, mm, 0.1, 2, d1.S)
        row = peak_row_d3("pair lambda 0.1 D 2 (mutant)", pos, m, eps, d1.members_for("pair", len(pos), 2), info=False)
        J["row"] = row; P(f"MUTANT: Q7 {row['Q7']:.4f} -> {'PASS (not caught)' if row['Q7_pass'] else 'FAIL (caught, as required)'}")
        dump(); sys.exit(0 if row["Q7_pass"] else 1)
    run = lambda b: ONLY is None or b in ONLY
    if run("controls"): controls_d3(J); dump()
    if run("pair") or run("mas1best") or run("ring8"):
        P("\n== Part B with the D3 engine ==")
    for name in ("pair", "mas1best", "ring8"):
        if run(name): d1.part_B(J, name); dump()
    if run("pairdeep"):
        P("\n== Pair hierarchy beyond the frozen depth (information) ==")
        d1.part_B(J, "pair", depths=(4, 5), key="B_deep"); dump()
    P("D3 run complete"); dump()

if __name__ == "__main__":
    main()
