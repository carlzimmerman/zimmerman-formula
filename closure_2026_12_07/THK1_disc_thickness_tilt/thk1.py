#!/usr/bin/env python3
"""THK1: exact AQUAL SPARC grade with thicker discs. Criteria THK1_CRITERIA.md (88a1970ec7), committed alone first.
QX8's loader, components, solver and parts read-only; SPD1's grader read-only. kappa = 1/2 FITTED; not theory closed.

Run from the repo root:
  OMP_NUM_THREADS=1 nice -n 15 python3 closure_2026_12_07/THK1_disc_thickness_tilt/thk1.py solve --workers 6
  OMP_NUM_THREADS=1 nice -n 15 python3 closure_2026_12_07/THK1_disc_thickness_tilt/thk1.py grade [--mutate]
"""
import os, sys, json, time
import numpy as np
import scipy.sparse.linalg as spla

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(REPO, "closure_2026_11_06", "QX8_sparc_exact_field"))
sys.path.insert(0, os.path.join(REPO, "closure_2026_12_07", "SPD1_sparc_primary_distances"))
import qx8 as Q8                                                   # noqa: E402
import spd1 as SP                                                  # noqa: E402
A = Q8.A
PARTS = os.path.join(HERE, "parts")
FOOT = dict(canonical=9.3603e-11, alt=1.1312e-10)
ZG_THICK = 0.40
K1_IDX = (0, 60, 120)


def zd_qx8(q):
    return 0.196 * max(q["meta"]["Rdisk"], 0.05) ** 0.633


def thickness(q, presc):
    """(z_g, z_d) for prescription 'qx8', 'P1', 'P2', 'P3'."""
    zg = ZG_THICK if presc in ("P1", "P3") else 0.15
    zd = zd_qx8(q)
    if presc in ("P2", "P3") and 0 < q["meta"]["Vflat"] < 100:
        zd = max(zd, 0.30 * max(q["meta"]["Rdisk"], 0.05))
    return zg, zd


def components(q, g, dep, zg, zd):
    zg0 = Q8.ZG
    try:
        Q8.ZG = zg                                                  # QX8's components read the module's ZG at call time
        c = Q8.components(q, g, dep)
    finally:
        Q8.ZG = zg0
    if abs(zd - zd_qx8(q)) > 0:                                     # stellar disc at the new z_d (QX8's components_zd2 logic)
        R = q["R"]; Rd = max(q["meta"]["Rdisk"], 0.05)
        SB = np.asarray(q["SBd"], float) * 1e6; pos = SB > 0
        if pos.sum() >= 2:
            lR, lS = R[pos], np.log(SB[pos])
            def Sig(Rx):
                inner = np.interp(Rx, lR, lS, left=lS[0], right=lS[-1]); out = lS[-1] - (Rx - lR[-1]) / Rd
                v = np.where(Rx <= lR[-1], inner, out)
                return np.where(Rx <= lR[-1] + 6 * Rd, np.exp(v), 0.0)
            Md = dep(lambda Rx, z: Sig(Rx) * np.exp(-np.abs(z) / zd) / (2 * zd))
            lu = spla.splu(A.assemble(g, np.zeros((g.nr, g.nt)), 1.0, True).tocsc())
            c["Md"] = Md; c["v2"]["disk"] = Q8.vc2(g, lu.solve(4 * np.pi * A.G * Md.ravel()).reshape(g.nr, g.nt), R)
    return c


def solve_one(task):
    tag, foot, presc, gi, ladder = task
    out = os.path.join(PARTS, tag, f"{gi:03d}.npz")
    if os.path.exists(out):
        return out
    q = Q8.load_sparc()[gi]; a0 = A.a0_kpc(FOOT[foot]); zg, zd = thickness(q, presc); t0 = time.time()
    g = Q8.grid_for(q, Q8.GRID); comp = components(q, g, Q8.Dep(g), zg, zd)
    T, res, its, nneg = Q8.exact_T(q, g, comp, a0, Q8.NODES)
    rec = dict(T=T, res=np.array(res), nneg=nneg, zg=zg, zd=zd, dt=time.time() - t0)
    if ladder:
        gL = Q8.grid_for(q, Q8.LADDER); compL = components(q, gL, Q8.Dep(gL), zg, zd)
        rec["T_ladder"] = Q8.exact_T(q, gL, compL, a0, Q8.NODES)[0]
    os.makedirs(os.path.dirname(out), exist_ok=True)
    np.savez(out + ".tmp.npz", **{k: np.asarray(v) for k, v in rec.items()}); os.replace(out + ".tmp.npz", out)
    return out


def tasks():
    G = Q8.load_sparc(); n = len(G); sub = set(Q8.subset_idx(n))
    T = []
    for foot in FOOT:
        T += [(f"P3_{foot}", foot, "P3", i, foot == "canonical" and i in sub) for i in range(n)]
        T += [(f"k1_{foot}", foot, "qx8", i, False) for i in K1_IDX]
    T += [("P1_canonical", "canonical", "P1", i, False) for i in range(n)]
    T += [("P2_canonical", "canonical", "P2", i, False) for i in range(n) if 0 < G[i]["meta"]["Vflat"] < 100]
    T.sort(key=lambda t: -len(G[t[3]]["R"]) - (1000 if t[4] else 0))
    return T


def run_solve(workers):
    from multiprocessing import Pool
    T = tasks(); t0 = time.time()
    with Pool(workers) as p:
        for k, _ in enumerate(p.imap_unordered(solve_one, T), 1):
            if k % 20 == 0 or k == len(T):
                print(f"{k}/{len(T)} parts [{time.time() - t0:.0f} s]", flush=True)
    print("ALLDONE", flush=True)


def run_grade(mutate):
    tag = "_MUTATE" if mutate else ""
    OUT = []; P = lambda s="": (print(s, flush=True), OUT.append(str(s)))
    P(f"THK1 exact AQUAL SPARC with thicker discs{' -- MUTATE' if mutate else ''}. kappa = 1/2 FITTED; not theory closed; footings never pooled.")
    G = Q8.load_sparc(); n = len(G)
    q11 = json.load(open(os.path.join(REPO, "closure_2026_11_06", "QX11_fg1_tilt_exact", "qx11.json")))
    RES = dict(lane="THK1", criteria="88a1970ec7", mutate=mutate, footings={}); ok_all = True
    LT = lambda tag, i: np.load(os.path.join(PARTS, tag, f"{i:03d}.npz"))["T"]
    for foot, a0 in FOOT.items():
        P(f"\n=== {foot} (a0 {a0:.4e})")
        T0 = [np.load(os.path.join(Q8.PARTS, foot, f"{i:03d}.npz"))["T"] for i in range(n)]
        T3 = [LT(f"P3_{foot}", i) for i in range(n)]
        if mutate:
            r = SP.grade_set(G, T3, a0, range(n), True, np.random.default_rng(SP.SEED))
            b = abs(r["t_ex"]) > SP.LINE_T; ok_all &= b
            P(f"MUTATE planted tilt on P3: t {r['t_ex']:+.3f} -> {'BITES' if b else 'DOES NOT BITE'}")
            RES["footings"][foot] = dict(t=r["t_ex"], bites=b); continue
        r0 = SP.grade_set(G, T0, a0, range(n), False, np.random.default_rng(SP.SEED))
        kt3 = abs(r0["t_ex"] - q11["footings"][foot]["tilt_exact"]) <= 1e-9 and abs(r0["S_ex"]["rms"] - q11["footings"][foot]["S_exact"]["rms"]) <= 1e-9
        kt1 = max(float(np.max(np.abs(LT(f"k1_{foot}", i) - T0[i]))) for i in K1_IDX)
        P(f"KT1 own solve path at QX8 thickness vs QX8 parts: max |dT| {kt1:.1e} (1e-6) -> {'PASS' if kt1 <= 1e-6 else 'FAIL'}")
        P(f"KT3 grader on QX8 parts: t {r0['t_ex']:+.6f}, S {r0['S_ex']['rms']:.6f} -> {'PASS' if kt3 else 'FAIL'}")
        ok = kt1 <= 1e-6 and kt3
        if foot == "canonical":
            sub = Q8.subset_idx(n)
            d2 = max(float(np.max(np.abs(np.load(os.path.join(PARTS, "P3_canonical", f"{i:03d}.npz"))["T_ladder"] - T3[i]))) for i in sub)
            kt2 = d2 <= 0.005; ok &= kt2
            P(f"KT2 ladder on P3, {len(sub)} galaxies: max |dT| {d2:.4f} (0.005) -> {'PASS' if kt2 else 'FAIL'}")
        r3 = SP.grade_set(G, T3, a0, range(n), False, np.random.default_rng(SP.SEED))
        P(SP.fmt("P3 thick (gas 0.40 + slow stars)", r3)); P(SP.fmt("QX8 thickness", r0))
        wb = "PASSES" if abs(r3["t_ex"]) <= SP.LINE_T else "FAILS"; wa = "PASSES" if SP.sline(r3["S_ex"]) else "FAILS"
        gt = dict(canonical="FAILS", alt="PASSES")[foot]
        res_ = "RESOLVED" if r3["sd_ex"] < SP.LINE_T / 2 else "NOT RESOLVED"
        P(f"  dt = t(P3) - t(QX8) = {r3['t_ex'] - r0['t_ex']:+.3f}")
        if ok:
            P(f"  G10b ON THICK DISCS {wb}, {res_} ({'HOLDS' if wb == gt else 'FLIPS'}; GTL1 {gt}); G10a ON THICK DISCS {wa}")
        else:
            P("  GRADER FAILED (a control failed)")
        F = dict(P3=r3, QX8=r0, dt=r3["t_ex"] - r0["t_ex"], G10b=wb, G10a=wa, resolved=res_, controls_ok=ok)
        if foot == "canonical":
            T1 = [LT("P1_canonical", i) for i in range(n)]
            T2 = [LT("P2_canonical", i) if 0 < G[i]["meta"]["Vflat"] < 100 else T0[i] for i in range(n)]
            for lab, TT in (("P1 gas 0.40 only (info)", T1), ("P2 slow stars only (info)", T2)):
                rr = SP.grade_set(G, TT, a0, range(n), False, np.random.default_rng(SP.SEED)); P(SP.fmt(lab, rr))
                F[lab.split()[0]] = rr
        RES["footings"][foot] = F
    if mutate:
        RES["mutate_bites"] = ok_all; P(f"\nMUTATE overall: {'BITES' if ok_all else 'DOES NOT BITE'}")
    P("kappa = 1/2 FITTED; not theory closed.")
    json.dump(RES, open(os.path.join(HERE, f"thk1{tag}.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, f"thk1{tag}.out"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    if sys.argv[1] == "solve":
        run_solve(int(sys.argv[sys.argv.index("--workers") + 1]) if "--workers" in sys.argv else 4)
    else:
        run_grade("--mutate" in sys.argv)
