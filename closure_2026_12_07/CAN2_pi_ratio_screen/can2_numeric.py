#!/usr/bin/env python3
"""CAN2 numerics: item 1b (Neon's Pi ~ 2 a0/(K r)), 1c (SPARC first-order shift), 1d (hole size, information),
2a (Cassini Q2 with the frozen local-balance screen, c_k bracket, calibration KC against C6), 2a' (planets), and the
final word (reads can2_symbolic.json). Criteria FROZEN_CRITERIA.md (origin 7755c4b2ec), D1 (origin 0037b3bce0).
Solvers and loaders are read-only imports (ARA2 q2_aqual_new, QX8). kappa = 1/2 FITTED. Footings never pooled.
Adopts nothing. Preemptible: each Cassini solve is cached in parts/.

Run from the repo root:
  OMP_NUM_THREADS=1 nice -n 15 python3 closure_2026_12_07/CAN2_pi_ratio_screen/can2_numeric.py [--mutate]
MUTATE: the Cassini screen is switched off (sigma = 1); 2a must flip to FAILS (exit 1).
"""
import os, sys, json, math, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
MUTATE = "--mutate" in sys.argv
TAG = "_MUTATE" if MUTATE else ""
PARTS = os.path.join(HERE, "parts"); os.makedirs(PARTS, exist_ok=True)
sys.path.insert(0, os.path.join(REPO, "closure_2026_12_03", "ARA2_bare_law_relativistic_action"))
sys.path.insert(0, os.path.join(REPO, "closure_2026_11_06", "QX8_sparc_exact_field"))
import q2_aqual_new as SA        # noqa: E402
import qx8 as Q8                 # noqa: E402

G, C = 6.67430e-11, 299792458.0
PC = 3.0856775814913673e16; KPC = 1e3 * PC; AU = 1.495978707e11
MSUN = 1.98892e30; GMS = SA.GM_SUN
LST = 25 * PC; LEFF = math.sqrt(2) * LST; L6 = 24 * PC
FOOT = dict(canonical=9.3603e-11, alt=1.1312e-10)
GPRIM = 1.778e-10
LINE, PASSLINE = 9.0e-27, 0.9e-27
CKS = (0.1, 1.0, 10.0)
C6MAX = dict(canonical=1.86e-34, alt=1.58e-34)          # C6 README, 24 pc, max over E0-E3
OUT, R, FAILS = [], dict(lane="CAN2", criteria="origin 7755c4b2ec", mutate=MUTATE), []


def P(s=""):
    print(s, flush=True); OUT.append(str(s))


def check(name, ok, detail):
    P(f"  [{'PASS' if ok else 'FAIL'}] {name}: {detail}")
    R.setdefault("controls", {})[name] = dict(ok=bool(ok), detail=detail)
    if not ok:
        FAILS.append(name)


def s_(z):
    z = np.asarray(z, float); z4 = z ** 4
    return np.where(z > 1e75, 1.0, z4 / (1 + z4))


def sp_(z):
    z = np.asarray(z, float)
    return np.where(z > 1e60, 0.0, 4 * z ** 3 / (1 + z ** 4) ** 2)


def lam_fac(z):
    """s + z s'/2 = U_D / (L*^2 D)"""
    return s_(z) + np.asarray(z, float) * sp_(z) / 2


def nu_law(y):
    return 0.5 + np.sqrt(0.25 + 1.0 / y)


# ===================================================================== 1b
def item1b():
    P("\nITEM 1b: Neon's 'Pi ~ 2 a0/(K r) near r_M' on the law's point-mass solution: D r/(2 a0) = x/(x+2) exactly")
    rows = {}
    for rr in (0.01, 0.1, 0.5, 1.0, 2.0, 10.0):
        y = 1 / rr ** 2; x = y / 2 + math.sqrt(y * y / 4 + y)
        p = x / (1 + x); pprime = -2 * y / (rr * (x * x + 2 * x))
        val = (rr * pprime + 2 * p) / 2
        rows[rr] = val
        P(f"  r/r_M {rr:6.2f}: D r/(2 a0) = {val:.4f} (closed form x/(x+2) = {x / (x + 2):.4f})")
    if 0.7 <= rows[1.0] <= 1.3:
        wd = "HOLDS AT r_M"
    elif all(0.9 <= rows[q] <= 1.1 for q in (0.01, 0.1)):
        wd = "HOLDS ONLY FOR r << r_M"
    else:
        wd = "DOES NOT HOLD"
    P(f"  -> 1b: {wd} (at r_M the ratio is {rows[1.0]:.3f})")
    R["1b"] = dict(word=wd, rows={str(k): v for k, v in rows.items()})
    return wd


# ===================================================================== 1c / 1d SPARC
def load_points():
    Gs = Q8.load_sparc()
    gals = []
    for q in Gs:
        Rk = np.asarray(q["R"], float); Vo = np.asarray(q["Vobs"], float)
        vb2 = np.sign(q["Vgas"]) * q["Vgas"] ** 2 + 0.5 * q["Vdisk"] ** 2 + 0.7 * q["Vbul"] ** 2
        Rm = Rk * KPC
        gN = vb2 * 1e6 / np.where(Rm > 0, Rm, np.nan)
        sel = (Vo > 0) & (Rk > 0) & (gN > 0)
        if sel.sum() < 3:
            continue
        zd = 0.196 * max(q["meta"]["Rdisk"], 0.05) ** 0.633 * KPC
        SB = 0.5 * np.asarray(q["SBd"], float) + 0.7 * np.asarray(q["SBb"], float)
        rhos = np.maximum(SB, 0) * MSUN / PC ** 2 / (2 * zd)
        gals.append(dict(name=q["name"], R=Rm[sel], gN=gN[sel], rhos=rhos[sel], SBd=np.asarray(q["SBd"], float)[sel]))
    return gals


def shift_for(gal, a0, Lst):
    Rm, gN, rhos = gal["R"], gal["gN"], gal["rhos"]
    lr = np.log(Rm)
    nu = nu_law(gN / a0); g = nu * gN; p0 = a0 * g / (a0 + g)
    dnu = np.gradient(nu, lr) / Rm
    D = (nu - 1) * 4 * math.pi * G * rhos + dnu * gN
    z = Lst * np.abs(D) / p0
    UD = Lst ** 2 * D * lam_fac(z)
    Up = -(Lst ** 2 / 2) * D ** 2 * sp_(z) * z / p0
    dUD = np.gradient(UD, lr) / Rm
    hp = a0 ** 2 / (a0 - p0) ** 2 - 1
    dg = (dUD - Up) / hp
    Delta = np.log10(np.maximum(1 + dg / g, 1e-300))
    return Delta, z, D, p0


def item1c():
    P("\nITEM 1c: SPARC first-order shift (QX8 loader, Ud 0.5 / Ub 0.7, CAN1's rho_*; QUMOND midplane D)")
    gals = load_points()
    SBall = np.concatenate([g_["SBd"] for g_ in gals])
    t1, t2 = np.quantile(SBall, [1 / 3, 2 / 3])
    npts = len(SBall)
    P(f"  points {npts} in {len(gals)} galaxies; SBdisk tercile edges {t1:.2f} / {t2:.2f}")
    words = {}
    for foot, a0 in FOOT.items():
        Ds, zs, Dd, pp = [], [], [], []
        for g_ in gals:
            d_, z_, D_, p_ = shift_for(g_, a0, LST)
            Ds.append(d_); zs.append(z_); Dd.append(D_); pp.append(p_)
        Dl = np.concatenate(Ds); zl = np.concatenate(zs)
        terc = np.where(SBall <= t1, 0, np.where(SBall <= t2, 1, 2))
        med_t = [float(np.median(Dl[terc == j])) for j in range(3)]
        mx = float(np.max(np.abs(Dl)))
        wd = "LAW KEPT" if mx <= 0.010 else ("LAW MOVED" if max(abs(v) for v in med_t) >= 0.020 else "SMALL SHIFT")
        words[foot] = wd
        P(f"  {foot}: z_P median {np.median(zl):.3e} p95 {np.quantile(zl, .95):.3e} max {np.max(zl):.3e}; Delta median "
          f"{np.median(Dl):+.2e} p05 {np.quantile(Dl, .05):+.2e} p95 {np.quantile(Dl, .95):+.2e} max|D| {mx:.2e} dex; "
          f"terciles {med_t[0]:+.1e} / {med_t[1]:+.1e} / {med_t[2]:+.1e} -> {wd}")
        for nm in ("CamB", "UGC04305"):
            for i_, g_ in enumerate(gals):
                if g_["name"] == nm:
                    P(f"    {nm} innermost 3 points (R kpc {', '.join(f'{v / KPC:.2f}' for v in g_['R'][:3])}): Delta "
                      f"{', '.join(f'{v:+.2e}' for v in Ds[i_][:3])} dex; z_P {', '.join(f'{v:.2e}' for v in zs[i_][:3])}")
        R.setdefault("1c", {})[foot] = dict(word=wd, median=float(np.median(Dl)), p05=float(np.quantile(Dl, .05)),
                                            p95=float(np.quantile(Dl, .95)), maxabs=mx, terciles=med_t,
                                            z_median=float(np.median(zl)), z_max=float(np.max(zl)))
        if foot == "canonical":
            pmed = float(np.median(np.concatenate(pp)))
            dh = (LST * G * MSUN / pmed) ** (1 / 3)
            P(f"  1d (information): hole radius d_h = (L* G M / p_gal)^(1/3) for 1 Msun at median p_gal {pmed:.2e} m/s^2: "
              f"{dh / PC:.3f} pc; holes do not enter the word (frozen reading: div(grad Phi - p) = K rho exact, far "
              f"field fixed by the mass alone at linear order)")
            R["1d"] = dict(p_gal_median=pmed, d_h_pc=dh / PC)
    # K1: L* = 0 gives Delta = 0
    k1 = 0.0
    for g_ in gals:
        d_, *_ = shift_for(g_, FOOT["canonical"], 0.0)
        k1 = max(k1, float(np.max(np.abs(d_))))
    check("K1", k1 <= 1e-12, f"L* = 0 (U = 0) gives Delta = 0 at every SPARC point: max |Delta| {k1:.1e}")
    R["1c_words"] = words
    return words


# ===================================================================== 2a Cassini
GD = SA.Grid()


def face_sets():
    return dict(r=(GD.rf[1:-1][:, None] * np.ones((1, GD.nt)), np.ones((GD.ns - 1, 1)) * GD.c[None, :]),
                t=(GD.r[:, None] * np.ones((1, GD.nt - 1)), np.ones((GD.ns, 1)) * np.cos(GD.tf[1:-1])[None, :]))


def unscreened(rr, cc, eta):
    """QUMOND on f = r-hat/r^2 - eta z-hat (units r_M, a0): |p0| and D0."""
    ss = np.sqrt(np.maximum(1 - cc ** 2, 0))
    f2 = 1 / rr ** 4 + eta ** 2 - 2 * eta * cc / rr ** 2
    y = np.sqrt(f2)
    dr_f2 = -4 / rr ** 5 + 4 * eta * cc / rr ** 3
    dt_f2 = 2 * eta * ss / rr ** 2
    dr_y = dr_f2 / (2 * y); dt_y = dt_f2 / (2 * y)
    fr = 1 / rr ** 2 - eta * cc; ft = eta * ss
    nu = nu_law(y)
    dnu = -1.0 / (2 * y ** 2 * np.sqrt(0.25 + 1.0 / y))
    D0 = dnu * (fr * dr_y + ft * dt_y / rr)
    p0 = nu * y / (1 + nu * y)
    return np.abs(D0), p0


def sigma_balance(rr, D0, p0, Lr, ck, quadratic=False):
    """sigma (1 + ck Lambda(sigma) / r^2) = 1, Lambda = Lr^2 (s + z s'/2), z = Lr sigma D0 / p0 (Lr = L*/r_M)."""
    if quadratic:
        return 1.0 / (1.0 + ck * (Lr ** 2 / 2) / rr ** 2)
    lo = np.full(rr.shape, -80.0); hi = np.zeros(rr.shape)
    for _ in range(120):
        mid = 0.5 * (lo + hi); sg = np.exp(mid)
        z = Lr * sg * D0 / p0
        f = sg * (1 + ck * Lr ** 2 * lam_fac(z) / rr ** 2) - 1
        hi = np.where(f > 0, mid, hi); lo = np.where(f > 0, lo, mid)
    return np.exp(0.5 * (lo + hi))


def mu_from_sigma(sig_r, sig_t):
    mu1 = lambda x: np.asarray(x, float) / (1 + np.asarray(x, float))

    def f(x):
        x = np.asarray(x, float)
        if x.shape == sig_r.shape:
            S = sig_r
        elif x.shape == sig_t.shape:
            S = sig_t
        else:
            S = 1.0
        return 1.0 - S * (1.0 - mu1(x))
    return f


def solve_q2(key, foot, ck=None, mode="cand", flat=None):
    fn = os.path.join(PARTS, f"q2_{key}{TAG}.json")
    if os.path.exists(fn):
        return json.load(open(fn))
    a0 = FOOT[foot]; eta = GPRIM / a0; rM = math.sqrt(GMS / a0)
    fs = face_sets(); sig = {}
    for nm, (rr, cc) in fs.items():
        if flat is not None:
            sig[nm] = np.full(rr.shape, float(flat))
        elif MUTATE and mode == "cand":
            sig[nm] = np.ones(rr.shape)
        else:
            D0, p0 = unscreened(rr, cc, eta)
            Lr = (LST if mode == "cand" else L6) / rM
            sig[nm] = sigma_balance(rr, D0, p0, Lr, ck, quadratic=(mode == "quad"))
    t0 = time.time()
    u, it, du, _, _ = SA.solve(GD, mu_from_sigma(sig["r"], sig["t"]), eta)
    q, spr = SA.quadrupole(GD, u)
    rec = dict(key=key, foot=foot, ck=ck, mode=mode, flat=flat, qzz=float(q), spread=float(spr),
               Q2=float(abs(SA.q2_si(q, a0))), iters=int(it), du=float(du), sec=round(time.time() - t0, 1),
               sigma_min=float(min(np.min(v) for v in sig.values())),
               sigma_at_rM=float(np.interp(1.0, GD.rf[1:-1], sig["r"][:, GD.nt // 2])))
    json.dump(rec, open(fn, "w"), indent=1)
    return rec


def item2a():
    P("\nITEM 2a: Cassini Q2 at 1.778e-10, frozen local-balance screen through mu_eff = 1 - sigma (1 - mu_1)")
    res = {}
    for foot, ref in (("canonical", 3.114e-26), ("alt", 3.480e-26)):
        rec = solve_q2(f"K2_{foot}", foot, flat=1.0)
        check(f"K2_{foot}", abs(rec["Q2"] / ref - 1) <= 1e-3, f"sigma = 1: Q2 {rec['Q2']:.4e} vs CQ2X1 / CAN1 {ref:.3e}")
        res[f"K2_{foot}"] = rec
    rec = solve_q2("K3_canonical", "canonical", flat=0.0)
    check("K3", abs(rec["qzz"]) <= 1e-6, f"sigma = 0 (Newton): |q_zz| {abs(rec['qzz']):.2e}")
    res["K3"] = rec
    if not MUTATE:
        kc = True; txt = []
        for foot in FOOT:
            for ck in CKS:
                rq = solve_q2(f"KC_{foot}_c{ck}", foot, ck=ck, mode="quad")
                res[f"KC_{foot}_c{ck}"] = rq
                kc &= rq["Q2"] >= C6MAX[foot]
                txt.append(f"{foot} c_k {ck}: {rq['Q2']:.2e}")
        check("KC", kc, "frozen method on C6's quadratic stiffness (24 pc) >= C6's solved max 1.86e-34 / 1.58e-34: "
              + "; ".join(txt))
    words = {}
    for foot in FOOT:
        qs = []
        for ck in CKS:
            rec = solve_q2(f"cand_{foot}_c{ck}", foot, ck=ck, mode="cand")
            res[f"cand_{foot}_c{ck}"] = rec; qs.append(rec["Q2"])
            P(f"  {foot} c_k {ck:5.1f}: |Q2| {rec['Q2']:.3e} s^-2 ({rec['Q2'] / LINE:.2e} of the line); sigma at r_M "
              f"(equator) {rec['sigma_at_rM']:.2e}, min {rec['sigma_min']:.2e}; {rec['iters']} its")
        qmax, qmin = max(qs), min(qs)
        words[foot] = "PASSES" if qmax <= PASSLINE else ("FAILS" if qmin >= LINE else "NOT DECIDED")
        hh = C6MAX[foot] * (24 / 35.36) ** 3
        P(f"  {foot}: word uses the largest Q2 {qmax:.3e} -> {words[foot]}; Neon's ~1e-4 of the line: measured "
          f"{qmax / LINE:.1e}; hedgehog branch carried from C6 (L*_eff 35.36 pc): ~{hh:.1e}")
        R.setdefault("2a_hedgehog", {})[foot] = hh
    if "KC" in FAILS:
        P("  GRADER FAILED (KC): the 2a word is NOT EVALUABLE")
        words = {k: "NOT EVALUABLE (KC)" for k in words}
    R["2a"] = res; R["2a_words"] = words
    return words


def item2tail():
    P("\nITEM 2a': planetary tail (Sun alone, local balance at c_k = 0.1, the weakest screen)")
    ok = True; out = {}
    for foot, a0 in FOOT.items():
        for pl, rau, bound, c6frac in (("Mars", 1.524, 1.4e-15, 0.173), ("Saturn", 9.537, 7.0e-15, 0.035)):
            r_ = rau * AU; y = GMS / r_ ** 2 / a0; x = y / 2 + math.sqrt(y * y / 4 + y)
            p0 = a0 * x / (1 + x); D0 = 2 * a0 * x / ((x + 2) * r_)
            sg = float(sigma_balance(np.array([r_]), np.array([D0]), np.array([p0]), LST, 0.1)[0]) if not MUTATE else 1.0
            xx = y + sg
            for _ in range(20):
                xx = y + sg * xx / (1 + xx)
            dg = a0 * sg * xx / (1 + xx)
            hh = c6frac * bound * (24 / 35.36) ** 2
            ok &= dg <= bound
            out[f"{foot}|{pl}"] = dict(sigma=sg, dg=dg, bound=bound, hedgehog_carried=hh)
            P(f"  {foot} {pl}: sigma {sg:.2e}, delta g {dg:.2e} vs {bound:.1e} m/s^2; hedgehog branch (C6 x (24/35.36)^2) "
              f"~{hh:.1e}")
    wd = "PASSES" if ok else "FAILS"
    P(f"  -> 2a': {wd}")
    R["2tail"] = dict(word=wd, rows=out)
    return wd


def main():
    t0 = time.time()
    P(f"CAN2 numerics{' -- MUTATE (Cassini screen off)' if MUTATE else ''}. kappa = 1/2 FITTED; footings never pooled; "
      f"adopts nothing. L* = 25 pc; s(z) = z^4/(1+z^4)")
    for foot, a0 in FOOT.items():
        rM = math.sqrt(GMS / a0)
        P(f"  {foot}: r_M = {rM / AU:.0f} AU = {rM / PC:.4f} pc; L*/r_M = {LST / rM:.0f}; eta = {GPRIM / a0:.3f}")
    w1b = item1b()
    w1c = item1c() if not MUTATE else {}
    wt = item2tail()
    w2a = item2a()
    # ---------------------------------------------------------------- final word
    symf = os.path.join(HERE, "can2_symbolic.json")
    sym = json.load(open(symf)) if os.path.exists(symf) else {}
    if not MUTATE and sym:
        w1a = sym["1a"]["word"]; w3 = sym["3"]["word"]; w4 = sym["4"]["word"]; w7 = sym["7"]["word"]
        g9 = "CARRIES G9 (alpha1 = alpha2 = 0 as form B)" if sym["4a"]["identity"] else "OPEN"
        if w1a.startswith("REPRODUCES") and all(v == "LAW KEPT" for v in w1c.values()):
            i1 = "PASSES"
        elif w1a.startswith("REPRODUCES") and not any(v == "LAW MOVED" for v in w1c.values()):
            i1 = "PASSES WITH A SHIFT"
        else:
            i1 = "FAILS AT 1"
        if all(v == "PASSES" for v in w2a.values()) and wt == "PASSES" and g9.startswith("CARRIES"):
            i2 = "PASSES"
        elif any(v == "FAILS" for v in w2a.values()) or wt == "FAILS":
            i2 = "FAILS AT 2"
        else:
            i2 = "NOT DECIDED"
        items = [("1", i1, i1.startswith("PASSES")), ("2", i2, i2 == "PASSES"), ("3", w3, w3.endswith("HOLDS")),
                 ("4", w4, w4 == "PASSES"), ("7", w7, w7.startswith("PASSES"))]
        failing = [f"{n} ({wd})" for n, wd, ok in items if not ok]
        final = ("CANDIDATE PASSES ITEMS 1-4 AND 7, STILL NEEDING RULES 5/6" if not failing else
                 f"FAILS AT {failing[0].split(' ')[0]}" + (f" (also: {', '.join(failing[1:])})" if len(failing) > 1 else ""))
        P(f"\nITEM WORDS: 1 {i1} (1a {w1a}; 1b {w1b}; 1c {w1c}); 2 {i2} (2a {w2a}; 2a' {wt}; 2b {g9}); 3 {w3}; 4 {w4}; 7 {w7}")
        P(f"FINAL WORD: {final}")
        R["final"] = dict(word=final, items={n: wd for n, wd, _ in items}, g9=g9, failing=failing)
    R["fails"] = FAILS; R["seconds"] = round(time.time() - t0, 1)
    P(f"\ncontrols failed: {FAILS if FAILS else 'none'}; {R['seconds']} s")
    json.dump(R, open(os.path.join(HERE, f"can2_numeric{TAG}.json"), "w"), indent=1, default=str)
    open(os.path.join(HERE, f"can2_numeric{TAG}.out"), "w").write("\n".join(OUT) + "\n")
    flipped = MUTATE and any(v != "PASSES" for v in w2a.values())
    sys.exit(1 if (FAILS or flipped) else 0)


if __name__ == "__main__":
    main()
