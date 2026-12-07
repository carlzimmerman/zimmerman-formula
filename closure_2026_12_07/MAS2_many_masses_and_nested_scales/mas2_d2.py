#!/usr/bin/env python3
"""MAS2 D2 (POST RESULT; MAS2_D2.md committed alone first): is D1's failed Q3' case (Part A s1e4 N 32 best) the grid's?
FFT engine v2 at n 96 / 160 / 224 (L 4) against the D1 quadrature (with its Q4 and Q7 ladders) on the grid points the
three grids share (coordinates odd multiples of 1/8), within 0.5 of member 0 and >= 2 eps from every member.
Case (i), MAS1 E0 best, beside as information. env MAS2_NPROC workers (default 4). kappa = 1/2 FITTED. Adopts nothing."""
import json, os, sys, math, gc
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mas2_d1 as d1                       # the D1 engine (stable f patched in at import)
mas1_d1 = d1.mas1_d1
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)

def lattice_points(pos, eps):
    k = np.arange(-15, 16, 2) / 8.0          # odd multiples of 1/8 in [-1.875, 1.875]
    X, Y, Z = np.meshgrid(k, k, k, indexing="ij"); pts = np.stack([X.ravel(), Y.ravel(), Z.ravel()], 1)
    near = np.linalg.norm(pts - pos[0], axis=1) <= 0.5
    clear = np.array([np.min(np.linalg.norm(pos - p, axis=1)) >= 2 * eps for p in pts])
    return pts[near & clear]

def fft_at(pos, m, eps, n, pts):
    _, _, (X, Y, Z, ex, ey, ez) = mas1_d1.extra_field_v2([tuple(p) for p in pos], m, [eps] * len(pos), None, n, 4.0)
    h = 8.0 / n; vals = []
    for p in pts:
        i, j, k = (int(round(c / h + (n - 1) / 2)) for c in p)
        assert abs(X[i, j, k] - p[0]) < 1e-9 and abs(Y[i, j, k] - p[1]) < 1e-9 and abs(Z[i, j, k] - p[2]) < 1e-9
        vals.append([ex[i, j, k], ey[i, j, k], ez[i, j, k]])
    del X, Y, Z, ex, ey, ez; gc.collect()
    return np.array(vals)

def case(label, pos, m, eps):
    pts = lattice_points(pos, eps)
    P(f"\n{label}: {len(pts)} common grid points within 0.5 of member 0 and >= 2 eps from every member")
    R = d1.Row(pos, m, np.full(len(pos), eps))
    q = np.array([R.extra("fine", p) for p in pts]); q4 = np.array([R.extra("q4", p) for p in pts])
    q7 = np.array([R.extra("q7", p) for p in pts]); R.close()
    lad = float(max(np.max(np.linalg.norm(q4 - q, axis=1)), np.max(np.linalg.norm(q7 - q, axis=1))))
    P(f"  quadrature ladders (Q4, Q7) max change {lad:.4f} (line 0.005)")
    gaps = {}; per = {}
    for n in (96, 160, 224):
        f = fft_at(pos, m, eps, n, pts); g = np.linalg.norm(q - f, axis=1)
        gaps[n] = float(g.max()); per[n] = g.tolist()
        kk = int(np.argmax(g))
        P(f"  n {n:3d} (h {8 / n:.4f}): max |quad - FFT| {g.max():.4f}, median {np.median(g):.4f}; worst at "
          f"{np.round(pts[kk], 4).tolist()} ({np.min(np.linalg.norm(pos - pts[kk], axis=1)) / eps:.2f} eps from the nearest member)")
    mono = gaps[96] > gaps[160] > gaps[224]
    word = "GRID-LIMITED" if (mono and gaps[224] <= 0.03 and lad <= 0.005) else "QUADRATURE NOT CONFIRMED"
    P(f"  Gap(96 / 160 / 224) = {gaps[96]:.4f} / {gaps[160]:.4f} / {gaps[224]:.4f}; falls at each step: {mono} -> {word}")
    return {"n_points": len(pts), "points": pts.tolist(), "gaps": gaps, "per_point": per, "ladder_max": lad,
            "monotone": mono, "reading": word, "quad": np.linalg.norm(q, axis=1).tolist()}

def main():
    J = {}
    P("MAS2 D2 run")
    A_ = json.load(open(os.path.join(HERE, "mas2_A.json")))["A"]["s1e4_N32"]
    J["iii"] = case("(iii) Part A s1e4 N 32 best, eps 0.05 (graded)", np.array(A_["pos"]), np.array(A_["m"]), 0.05)
    D1 = json.load(open(os.path.join(HERE, "..", "MAS1_mass_arrangement_search", "mas1_d1.json")))
    c = D1["E0"]["cfg"]
    J["i"] = case("(i) MAS1 E0 best, eps 0.05 (information)", np.array(c["pos"]), np.array(c["m"]), 0.05)
    P(f"\nD2 READING (case iii): {J['iii']['reading']}")
    json.dump(J, open(os.path.join(HERE, "mas2_d2.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "mas2_d2.out"), "w").write("\n".join(out) + "\n")

if __name__ == "__main__":
    main()
