#!/usr/bin/env python3
"""CAN1 numerics: item 1d (S at galaxy scales on SPARC), item 2a (Cassini Q2 with a frozen screen on ARA2's solver),
2a' (planetary tail), 2b (alpha1 order), 2c (LLR / binary-pulsar order). Criteria FROZEN_CRITERIA.md (local 1031709dee,
origin d423dc23a7), committed alone before any number. Solvers and loaders are read-only imports. kappa = 1/2 FITTED.
Footings never pooled. Adopts nothing. Preemptible: each Cassini solve is cached in parts/ as it lands.

Run from the repo root:
  OMP_NUM_THREADS=1 nice -n 15 python3 closure_2026_12_07/CAN1_candidate_covariant_action/can1_numeric.py [--mutate]
MUTATE (m2): the screen is inverted, S -> 1 - S, in 1d and 2a; K2 / K3 must FAIL (exit 1).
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
LST = 25 * PC
FOOT = dict(canonical=9.3603e-11, alt=1.1312e-10)
GPRIM = 1.778e-10
LINE, PASSLINE = 9.0e-27, 0.9e-27
ZH = 1.0 / math.sqrt(math.log(2.0))
OUT, R, FAILS = [], dict(lane="CAN1", criteria="1031709dee (origin d423dc23a7)", mutate=MUTATE), []


def P(s=""):
    print(s, flush=True); OUT.append(str(s))


def check(name, ok, detail):
    P(f"  [{'PASS' if ok else 'FAIL'}] {name}: {detail}")
    R.setdefault("controls", {})[name] = dict(ok=bool(ok), detail=detail)
    if not ok:
        FAILS.append(name)


def S_of(z, n=2):
    z = np.maximum(np.asarray(z, float), 1e-300)
    s = -np.expm1(-z ** (-float(n)))
    return 1.0 - s if MUTATE else s


# ===================================================================== item 1d: SPARC
def item1d():
    P("\nITEM 1d: the screen at galaxy scales on SPARC (175 galaxies, QX8 loader; Ud 0.5, Ub 0.7)")
    Gs = Q8.load_sparc()
    rows = []
    for q in Gs:
        Rk = np.asarray(q["R"], float); Vo = np.asarray(q["Vobs"], float)
        ok = (Vo > 0) & (Rk > 0)
        if ok.sum() < 2:
            continue
        Rm = Rk * KPC
        vb2 = np.sign(q["Vgas"]) * q["Vgas"] ** 2 + 0.5 * q["Vdisk"] ** 2 + 0.7 * q["Vbul"] ** 2
        gN = vb2 * 1e6 / Rm; go = (Vo * 1e3) ** 2 / Rm
        zd = 0.196 * max(q["meta"]["Rdisk"], 0.05) ** 0.633 * KPC
        SB = 0.5 * np.asarray(q["SBd"], float) + 0.7 * np.asarray(q["SBb"], float)     # Msun / pc^2
        rhos = np.maximum(SB, 0) * MSUN / PC ** 2 / (2 * zd)                              # kg / m^3
        lr = np.log(Rm)
        dg = np.gradient(go[ok], lr[ok]) / Rm[ok]
        sel = ok & (gN > 0)
        idx = np.where(ok)[0]
        dgf = np.full(len(Rk), np.nan); dgf[idx] = dg
        for i in np.where(sel)[0]:
            rows.append((q["name"], gN[i], go[i], Rm[i], dgf[i], rhos[i], float(q["SBd"][i])))
    name = np.array([r_[0] for r_ in rows]); gN = np.array([r_[1] for r_ in rows]); go = np.array([r_[2] for r_ in rows])
    Rm = np.array([r_[3] for r_ in rows]); dg = np.array([r_[4] for r_ in rows]); rhos = np.array([r_[5] for r_ in rows])
    SBd = np.array([r_[6] for r_ in rows])
    T = np.sqrt(dg ** 2 + (go / Rm) ** 2 + (4 * math.pi * G * rhos) ** 2)
    t1, t2 = np.quantile(SBd, [1 / 3, 2 / 3])
    terc = np.where(SBd <= t1, 0, np.where(SBd <= t2, 1, 2))
    P(f"  points {len(gN)} in {len(set(name))} galaxies; SBdisk tercile edges {t1:.2f} / {t2:.2f} Lsun/pc^2")
    out = {}
    for fam in ("A", "B"):
        if fam == "A":
            z = LST ** 2 * T / C ** 2
            f = (4 * math.pi / 3) * (math.sqrt(6) / ZH) * LST ** 2 * G * rhos / C ** 2
        else:
            z = LST * T / go
            f = (4 * math.pi / 3) * (math.sqrt(6) / ZH) * LST * G * rhos / go
        f = np.minimum(f, 1.0)
        Sg = S_of(z)
        out[fam] = {"z_med": float(np.median(z)), "z_max": float(np.max(z)), "S_min": float(np.min(Sg)),
                    "f_med": float(np.median(f)), "f_p95": float(np.quantile(f, 0.95)), "f_max": float(np.max(f))}
        P(f"  family {fam}: z median {np.median(z):.3e} max {np.max(z):.3e}; S_gal min {np.min(Sg):.6f}; "
          f"hole fraction f median {np.median(f):.3e} p95 {np.quantile(f, .95):.3e} max {np.max(f):.3e}")
        for foot, a0 in FOOT.items():
            y = gN / a0
            xl = y / 2 + np.sqrt(y * y / 4 + y)
            for kf in (3.0, 2.4):
                def mu_cg(x):
                    ms = 1 - Sg / (1 + x)
                    return ms * (1 + kf * f * (1 - ms) / (1 + 2 * ms - f * (1 - ms)))
                lo = np.log(np.maximum(y * 1e-3, 1e-12)); hi = np.log(xl * 10 + 10)
                for _ in range(200):
                    mid = 0.5 * (lo + hi); xm = np.exp(mid)
                    big = xm * mu_cg(xm) > y
                    hi = np.where(big, mid, hi); lo = np.where(big, lo, mid)
                xn = np.exp(0.5 * (lo + hi))
                D = np.log10(xn / xl)
                med_t = [float(np.median(D[terc == j])) for j in range(3)]
                rec = dict(median=float(np.median(D)), p05=float(np.quantile(D, .05)), p95=float(np.quantile(D, .95)),
                           maxabs=float(np.max(np.abs(D))), terciles=med_t)
                if kf == 3.0:
                    if rec["maxabs"] <= 0.010:
                        wd = "LAW KEPT"
                    elif max(abs(v) for v in med_t) >= 0.020:
                        wd = "LAW MOVED"
                    else:
                        wd = "SMALL SHIFT"
                    rec["word"] = wd
                out[fam][f"{foot}_k{kf}"] = rec
                P(f"    {foot} kappa_f {kf}: Delta median {rec['median']:+.4f} p05 {rec['p05']:+.4f} p95 {rec['p95']:+.4f} "
                  f"max|D| {rec['maxabs']:.4f} dex; tercile medians (low/mid/high SB) "
                  f"{med_t[0]:+.4f} / {med_t[1]:+.4f} / {med_t[2]:+.4f}" + (f" -> {rec['word']}" if kf == 3.0 else ""))
    # K5: S = 1, f = 0 returns the law
    y = gN / FOOT["canonical"]; xl = y / 2 + np.sqrt(y * y / 4 + y)
    k5 = float(np.max(np.abs(np.log10((xl * (xl / (1 + xl))) / y)))) if not MUTATE else float("nan")
    Sone = S_of(np.zeros_like(y) + 1e-200)         # S at z -> 0 is 1 (MUTATE: 0)
    k5b = float(np.max(np.abs(Sone - 1.0)))
    check("K5", (k5 <= 1e-12) and (k5b <= 1e-12),
          f"S = 1, f = 0 returns the law at every point: max |Delta| {k5:.1e}; S(z -> 0) - 1 = {k5b:.1e}")
    R["1d"] = out
    return out


# ===================================================================== item 2a: Cassini
GD = SA.Grid()


def screened_mu(fam, a0, eta, n=2, flat=None):
    rM = math.sqrt(GMS / a0)
    mu1 = lambda x: np.asarray(x, float) / (1 + np.asarray(x, float))

    def zfield(Rr, Cc):
        hess = math.sqrt(6) / Rr ** 3                                    # units a0 / r_M
        if fam == "A":
            return LST ** 2 * hess * a0 / rM / C ** 2
        grad = np.sqrt(1 / Rr ** 4 + eta ** 2 - 2 * eta * Cc / Rr ** 2)
        return (LST / rM) * hess / grad

    def f(x):
        x = np.asarray(x, float)
        if flat is not None:
            S = flat if not MUTATE else 1.0 - flat
        elif x.shape == (GD.ns - 1, GD.nt):
            S = S_of(zfield(GD.rf[1:-1][:, None], GD.c[None, :]), n)
        elif x.shape == (GD.ns, GD.nt - 1):
            S = S_of(zfield(GD.r[:, None], np.cos(GD.tf[1:-1])[None, :]), n)
        else:
            S = 1.0                                                     # outer boundary: unscreened
        return 1.0 - S * (1.0 - mu1(x))
    return f


def solve_q2(key, fam, foot, n=2, flat=None):
    fn = os.path.join(PARTS, f"q2_{key}{TAG}.json")
    if os.path.exists(fn):
        return json.load(open(fn))
    a0 = FOOT[foot]; eta = GPRIM / a0
    t0 = time.time()
    u, it, du, _, _ = SA.solve(GD, screened_mu(fam, a0, eta, n, flat), eta)
    q, sp_ = SA.quadrupole(GD, u)
    rec = dict(key=key, fam=fam, foot=foot, n=n, flat=flat, qzz=float(q), spread=float(sp_), Q2=float(abs(SA.q2_si(q, a0))),
               iters=int(it), du=float(du), sec=round(time.time() - t0, 1))
    json.dump(rec, open(fn, "w"), indent=1)
    return rec


def item2a():
    P("\nITEM 2a: Cassini Q2 at 1.778e-10 (ARA2 solver, frozen screen on Newton + uniform external field)")
    res = {}
    # controls
    for foot, ref, qref in (("canonical", 3.114e-26, 0.2642), ("alt", 3.480e-26, 0.2221)):
        rec = solve_q2(f"K2_{foot}", "A", foot, flat=1.0)
        ok = abs(abs(rec["qzz"]) / qref - 1) <= 1e-3 and abs(rec["Q2"] / ref - 1) <= 1e-3
        check(f"K2_{foot}", ok, f"S = 1: q_zz {abs(rec['qzz']):.4f} vs {qref}; Q2 {rec['Q2']:.4e} vs {ref:.3e}")
        res[f"K2_{foot}"] = rec
    rec = solve_q2("K3_canonical", "A", "canonical", flat=0.0)
    check("K3", abs(rec["qzz"]) <= 1e-6, f"S = 0 (Newton): |q_zz| {abs(rec['qzz']):.2e}")
    res["K3"] = rec
    words = {}
    for fam in ("A", "B"):
        for foot in FOOT:
            rec = solve_q2(f"{fam}_{foot}_n2", fam, foot, n=2)
            Q = rec["Q2"]
            wd = "PASSES" if Q <= PASSLINE else ("FAILS" if Q >= LINE else "NOT DECIDED")
            words[(fam, foot)] = wd
            res[f"{fam}_{foot}_n2"] = dict(rec, word=wd)
            P(f"  family {fam} {foot}: |Q2| {Q:.3e} s^-2 ({Q / LINE:.3e} of the 9.0e-27 line; harmonic spread "
              f"{rec['spread']:.1e}; {rec['iters']} its) -> {wd}")
            rec4 = solve_q2(f"{fam}_{foot}_n4", fam, foot, n=4)
            res[f"{fam}_{foot}_n4"] = rec4
            P(f"    (info, n = 4: |Q2| {rec4['Q2']:.3e})")
    R["2a"] = {k: v for k, v in res.items()}
    R["2a_words"] = {f"{a}|{b}": w for (a, b), w in words.items()}
    return words


# ===================================================================== 2a' / 2b / 2c
def zpoint(fam, GM, r, gext=0.0):
    hess = math.sqrt(6) * GM / r ** 3
    if fam == "A":
        return LST ** 2 * hess / C ** 2
    return LST * hess / (GM / r ** 2 + gext)


def items2bc():
    P("\nITEM 2a' (planetary tail), 2b (alpha1 order), 2c (LLR / binary pulsar order)")
    out = {}
    tails_ok = {}
    for fam in ("A", "B"):
        for foot, a0 in FOOT.items():
            rr = {}
            for pl, rau, bound in (("Mars", 1.524, 1.4e-15), ("Saturn", 9.537, 7.0e-15)):
                r_ = rau * AU; gN = GMS / r_ ** 2; y = gN / a0
                S = float(S_of(zpoint(fam, GMS, r_)))
                x = y + S                                                # x - y = S x / (1+x), x ~ y >> 1
                for _ in range(5):
                    x = y + S * x / (1 + x)
                dg = a0 * S * x / (1 + x)
                rr[pl] = dict(S=S, dg=dg, bound=bound, ok=bool(dg <= bound))
            tails_ok[(fam, foot)] = all(v["ok"] for v in rr.values())
            r1 = AU; x1 = GMS / r1 ** 2 / a0; S1 = float(S_of(zpoint(fam, GMS, r1)))
            eta1 = 2 * S1 / (1 + x1) ** 2
            al1 = 4 * eta1
            dns_GM = G * 2.8 * MSUN; dsep = 1e9
            xd = dns_GM / dsep ** 2 / a0; Sd = float(S_of(zpoint(fam, dns_GM, dsep)))
            etad = 2 * Sd / (1 + xd) ** 2
            out[f"{fam}|{foot}"] = dict(tails=rr, S_1AU=S1, eta_1AU=eta1, alpha1=al1, alpha1_ok=bool(al1 <= 1e-4),
                                        alpha2_word=("ALPHA2 UNDEFINED, NONZERO eta" if eta1 > 1e-20 else "CARRIES G9's beta = 0 STATUS"),
                                        eta_DNS=etad, S_DNS=Sd)
            P(f"  {fam} {foot}: Mars dg {rr['Mars']['dg']:.2e} (S {rr['Mars']['S']:.2e}) / 1.4e-15; Saturn dg "
              f"{rr['Saturn']['dg']:.2e} (S {rr['Saturn']['S']:.2e}) / 7.0e-15 -> {'PASSES' if tails_ok[(fam, foot)] else 'FAILS'}")
            P(f"     1 AU: S {S1:.2e}, eta_eff {eta1:.2e}, |alpha1| {al1:.2e} (line 1e-4) -> "
              f"{'PASSES' if al1 <= 1e-4 else 'FAILS'}; alpha2: {out[f'{fam}|{foot}']['alpha2_word']}")
            ratio1 = 1e-5 / max(4 * etad, 1e-300)
            P(f"     double neutron star (1e9 m, 2.8 Msun): S {Sd:.2e}, eta_eff {etad:.2e}; alpha1-hat line 1e-5 / "
              f"(4 eta) = {ratio1:.1e} -> {'BELOW BY >= 10^3' if ratio1 >= 1e3 else ('BELOW' if ratio1 >= 1 else 'ABOVE')}")
    # alpha term inside a neutron star
    l = 38.6e-6
    ns = 2 * math.pi * G * l ** 2 * 5e17 / C ** 2
    P(f"  alpha term in neutron-star structure: 2 pi G alpha rho / c^2 = {ns:.2e} at l = 38.6 um, rho 5e17 kg/m^3")
    out["ns_alpha"] = ns
    R["2bc"] = out
    R["2a_tails"] = {f"{a}|{b}": v for (a, b), v in tails_ok.items()}
    return out, tails_ok


def main():
    t0 = time.time()
    P(f"CAN1 numerics{' -- MUTATE (S -> 1 - S)' if MUTATE else ''}. kappa = 1/2 FITTED; footings never pooled; adopts nothing.")
    P(f"S(z) = 1 - exp(-z^-2); z_h = {ZH:.4f}; L* = 25 pc; A: z = L*^2 |Hess|/c^2; B: z = L* |Hess| / |grad Phi_N|")
    for fam in ("A", "B"):
        rs = (math.sqrt(6) * LST ** 2 * GMS / C ** 2 / ZH) ** (1 / 3) if fam == "A" else None
        if fam == "A":
            P(f"  family A: S = 1/2 at r = {rs / AU:.1f} AU around the Sun ({rs / math.sqrt(GMS / FOOT['canonical']):.4f} r_M canonical)")
        else:
            d3 = math.sqrt(6) * LST * GMS / (GPRIM * ZH)
            P(f"  family B: S = 1/2 at ~{d3 ** (1 / 3) / PC:.3f} pc around the Sun in a 1.778e-10 field "
              f"({d3 ** (1 / 3) / math.sqrt(GMS / FOOT['canonical']):.2f} r_M canonical)")
    item1d()
    items2bc()
    item2a()
    R["fails"] = FAILS; R["seconds"] = round(time.time() - t0, 1)
    P(f"\ncontrols failed: {FAILS if FAILS else 'none'}; {R['seconds']} s")
    json.dump(R, open(os.path.join(HERE, f"can1_numeric{TAG}.json"), "w"), indent=1, default=str)
    open(os.path.join(HERE, f"can1_numeric{TAG}.out"), "w").write("\n".join(OUT) + "\n")
    sys.exit(1 if FAILS else 0)


if __name__ == "__main__":
    main()
