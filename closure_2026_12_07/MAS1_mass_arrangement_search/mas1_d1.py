#!/usr/bin/env python3
"""MAS1 D1 (POST RESULT, not blind). See MAS1_D1.md (committed alone first, c7527fbd1c).
Engine v2: each member's own near field S_j = F_Pl(m_j, eps_j) - F_Pl(m_j, 0.5) is removed analytically before the FFT
and added back; E0 also removes F_Pl(M, COM, 0.5). Search re-run from the frozen seed. Adopts nothing."""
import json, sys
import numpy as np
import mas1

EPS_BIG = 0.5
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)

def extra_field_v2(pos, m, eps, ge, n, L, sub_center=None, Gc=1.0, a0=1.0):
    X, Y, Z, h = mas1.grid(n, L)
    m = np.asarray(m, dtype=float); mg = Gc * m / a0          # GM/a0 in length^2
    gx, gy, gz = mas1.gN(X, Y, Z, pos, mg, eps)
    if ge is None:
        Fx, Fy, Fz = mas1.Fvec(gx, gy, gz)
    else:
        Fx, Fy, Fz = mas1.Fvec(gx + ge[0], gy + ge[1], gz + ge[2])
        bx, by, bz = mas1.Fvec(np.array(ge[0]), np.array(ge[1]), np.array(ge[2]))
        Fx, Fy, Fz = Fx - bx, Fy - by, Fz - bz
    Ax = np.zeros_like(X); Ay = np.zeros_like(X); Az = np.zeros_like(X)   # analytic curl-free part
    for p, mj, ej in zip(pos, mg, eps):
        s1 = mas1.plummer_F(X, Y, Z, p, mj, ej); s2 = mas1.plummer_F(X, Y, Z, p, mj, EPS_BIG * (L / 4.0 if Gc != 1.0 else 1.0))
        Ax += s1[0] - s2[0]; Ay += s1[1] - s2[1]; Az += s1[2] - s2[2]
    if ge is None:
        M = float(np.sum(mg))
        c = sub_center if sub_center is not None else np.sum(np.array(pos) * mg[:, None], axis=0) / M
        mon = mas1.plummer_F(X, Y, Z, c, M, EPS_BIG * (L / 4.0 if Gc != 1.0 else 1.0))
        Ax += mon[0]; Ay += mon[1]; Az += mon[2]
    px, py, pz = mas1.project(Fx - Ax, Fy - Ay, Fz - Az, h)
    ex, ey, ez = px + Ax, py + Ay, pz + Az
    mag = np.sqrt(ex * ex + ey * ey + ez * ez)
    inner = (np.abs(X) <= L / 2) & (np.abs(Y) <= L / 2) & (np.abs(Z) <= L / 2)
    mm = np.where(inner, mag, -1); i = np.unravel_index(np.argmax(mm), mm.shape)
    return float(mm[i]), (float(X[i]), float(Y[i]), float(Z[i])), (X, Y, Z, ex, ey, ez)

def main():
    R = {}
    # D1a: the frozen K1 with the frozen engine, box ladder at fixed h = 0.125
    errs = {}
    for L, n in ((4.0, 64), (6.0, 96), (8.0, 128)):
        c = (0.4, -0.3, 0.2); s = 100.0
        _, _, (X, Y, Z, ex, ey, ez) = mas1.extra_field([c], np.array([s]), [0.05], None, n, L, sub_center=np.zeros(3))
        rx, ry, rz = mas1.plummer_F(X, Y, Z, c, s, 0.05, f=mas1.f_law)
        r = np.sqrt((X - c[0]) ** 2 + (Y - c[1]) ** 2 + (Z - c[2]) ** 2); sel = (r > 0.05) & (r < 1.5)
        errs[L] = float(np.max(np.sqrt((ex - rx) ** 2 + (ey - ry) ** 2 + (ez - rz) ** 2)[sel]))
        P(f"D1a frozen K1 at L = {L:g} (n {n}): max |d| = {errs[L]:.5f} a0")
    d1a = errs[8.0] <= 0.6 * errs[4.0]
    P(f"D1a truncation diagnosis {'CONFIRMED' if d1a else 'NOT CONFIRMED'} (err(8)/err(4) = {errs[8.0] / errs[4.0]:.3f})")
    R["D1a"] = {"errs": errs, "confirmed": d1a}
    # D1e
    yy = np.logspace(-6, 8, 2001); fb = 1.0 / (np.sqrt(0.25 + 1.0 / yy) + 0.5)
    d1e = bool(fb.max() < 1 and np.all(np.diff(fb) > 0)); R["D1e"] = d1e
    P(f"D1e bound, stable form: max f = {fb.max():.12f}, strictly rising {bool(np.all(np.diff(fb) > 0))} -> {'PASS' if d1e else 'FAIL'}")
    # D1d: K2 is engine-independent (Kuzmin set-up, no members); re-run the frozen K2 code path
    a = 0.5; s = 100.0; X, Y, Z, h = mas1.grid(128, 4.0)
    zs = np.where(Z >= 0, Z + a, Z - a); rr = np.sqrt(X ** 2 + Y ** 2 + zs ** 2)
    gx = -s * X / rr ** 3; gy = -s * Y / rr ** 3; gz = -s * zs / rr ** 3
    Fx, Fy, Fz = mas1.Fvec(gx, gy, gz); mx, my, mz = mas1.plummer_F(X, Y, Z, (0, 0, 0), s, a)
    px, py, pz = mas1.project(Fx - mx, Fy - my, Fz - mz, h)
    sel = (np.abs(Z) >= 0.3) & (np.abs(X) <= 2) & (np.abs(Y) <= 2) & (np.abs(Z) <= 2)
    K2 = float(np.max(np.sqrt((px + mx - Fx) ** 2 + (py + my - Fy) ** 2 + (pz + mz - Fz) ** 2)[sel]))
    P(f"D1d K2 Kuzmin: {K2:.5f} a0 (line 0.03) -> {'PASS' if K2 <= 0.03 else 'FAIL'}"); R["K2"] = K2
    # search under v2, frozen seed and order
    mas1.extra_field = extra_field_v2
    rng = np.random.default_rng(mas1.SEED)
    cases = [("E0", None, 4.0, None)]
    for ft, a0 in mas1.A0.items():
        cases += [(f"E1_{ft}", (mas1.GE1 / a0, 0, 0), 6.0, ft), (f"E1info_{ft}", (mas1.GE1_INFO / a0, 0, 0), 6.0, ft)]
    order = ["E0", "E1_canonical", "E1info_canonical", "E1_alt", "E1info_alt"]
    cases = sorted(cases, key=lambda c: order.index(c[0]))
    for lab, ge, L, ft in cases:
        P(f"\n== {lab} (v2) ==")
        r = mas1.run_case(lab, ge, L, rng)
        by = {}
        for row in r["family_rows"]:
            by.setdefault(f"{row['family']}/{row['axis']}", []).append(row["A"])
        for k, v in by.items():
            P(f"  {k:9s} " + " ".join(f"{x:.3f}" for x in v))
        P(f"  free: best draw {r['free_draw_top']:.3f}, climbed {r['free_best_coarse']:.3f}; best = {r['best_kind']} {r['best_desc']}")
        cfg = r["_cfg"]; eps = cfg["eps"] if isinstance(cfg["eps"], list) else [cfg["eps"]] * len(cfg["m"])
        pos, mm_ = cfg["pos"], np.array(cfg["m"])
        A96, A128 = r["A_96"], r["A_max_fine"]
        A160 = extra_field_v2(pos, mm_, eps, ge, 160, L)[0]
        if ge is None:
            Ab_a = extra_field_v2(pos, mm_, eps, ge, 96, 4.0)[0]; Ab_b = extra_field_v2(pos, mm_, eps, ge, 192, 8.0)[0]
        else:
            Ab_a = extra_field_v2(pos, mm_, eps, ge, 96, 6.0)[0]; Ab_b = extra_field_v2(pos, mm_, eps, ge, 128, 8.0)[0]
        d1b = abs(A160 - A128); d1c = abs(Ab_b - Ab_a)
        P(f"  D1b grid ladder A(96/128/160) = {A96:.4f} / {A128:.4f} / {A160:.4f}: |d| {d1b:.4f} -> {'PASS' if d1b <= 0.03 else 'FAIL'}")
        P(f"  D1c box ladder A(L {'4' if ge is None else '6'}) {Ab_a:.4f} vs A(L 8) {Ab_b:.4f}: |d| {d1c:.4f} -> {'PASS' if d1c <= 0.03 else 'FAIL'}")
        rec = {k: v for k, v in r.items() if k != "_cfg"}
        rec.update({"A160": A160, "D1b": d1b, "D1c": d1c, "cfg": {"pos": [list(map(float, p)) for p in pos], "m": list(map(float, mm_)), "eps": list(map(float, eps))}})
        if ge is None:
            Asi = {}
            for f2, a0 in mas1.A0.items():
                G_, Rk = 6.674e-11, 3.0857e19
                Asi[f2] = extra_field_v2([tuple(np.array(p) * Rk) for p in pos], mm_ * a0 * Rk ** 2 / G_, [e * Rk for e in eps], None, 64, 4.0 * Rk, Gc=G_, a0=a0)[0]
            A64 = extra_field_v2(pos, mm_, eps, None, 64, 4.0)[0]
            K5 = max(abs(Asi["canonical"] - Asi["alt"]), abs(Asi["canonical"] - A64)); rec["K5"] = K5
            P(f"  D1d K5 footing (SI, R = 1 kpc) max diff {K5:.2e} (line 1e-12) -> {"PASS" if K5 <= 1e-12 else "FAIL"}")
        R[lab] = rec
    P("\n== WORDS via D1 (POST RESULT) ==")
    for ft, a0 in mas1.A0.items():
        for lab in ("E0", f"E1_{ft}"):
            r = R[lab]; ok = r["D1b"] <= 0.03 and r["D1c"] <= 0.03 and K2 <= 0.03 and R["E0"].get("K5", 0) <= 1e-12
            A = max(r["A_max_fine"], r["A160"])
            w = ("CAPPED AT ORDER a0" if A <= 2 else ("SHAPE-AMPLIFIED, MODEST" if A <= 10 else "SHAPE-AMPLIFIED, LARGE")) if ok else "GRADER FAILED (D1)"
            P(f"  {ft:9s} {lab[:2]}: {w}  A_max {A:.3f} a0 = {A * a0:.3e} m/s^2  ({r['best_kind']} {r['best_desc']})")
            R.setdefault("words", {})[f"{ft}_{lab[:2]}"] = w
    for lab in ("E1info_canonical", "E1info_alt"):
        P(f"  info {lab}: A_max {max(R[lab]['A_max_fine'], R[lab]['A160']):.3f} a0; D1b {R[lab]['D1b']:.4f}, D1c {R[lab]['D1c']:.4f}")
    json.dump(R, open("mas1_d1.json", "w"), indent=1, default=float)
    open("mas1_d1.out", "w").write("\n".join(out) + "\n")

if __name__ == "__main__":
    main()
