#!/usr/bin/env python3
"""CQ2X1: the unscreened standing law's Cassini EFE quadrupole (exact AQUAL), Neon's pincer, and the SPARC side on
SPD1's grader. Criteria: FROZEN_CRITERIA.md (3f2bc12238), committed alone before any number. Solvers and grader are
read-only imports. kappa = 1/2 FITTED. Footings never pooled. Adopts nothing.

Run from the repo root:
  OMP_NUM_THREADS=1 nice -n 15 python3 closure_2026_12_07/CQ2X1_cassini_efe_quadrupole/cq2x1.py
  OMP_NUM_THREADS=1 nice -n 15 python3 closure_2026_12_07/CQ2X1_cassini_efe_quadrupole/cq2x1.py --mutate
"""
import os, sys, json, math, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
MUTATE = "--mutate" in sys.argv
sys.path.insert(0, os.path.join(REPO, "closure_2026_12_03", "ARA2_bare_law_relativistic_action"))
sys.path.insert(0, os.path.join(REPO, "qwen_claude_field_theory", "theory_2026"))
sys.path.insert(0, os.path.join(REPO, "closure_2026_12_07", "SPD1_sparc_primary_distances"))
import q2_aqual_new as SA            # noqa: E402  primary solver (ARA2)
import aqual_solver_2026 as SB       # noqa: E402  second calculation (f24's solver)
import spd1 as SPD                   # noqa: E402  SPD1 grader pieces (QX8 loader etc.)
Q8 = SPD.Q8

FOOT = dict(canonical=9.3603e-11, alt=1.1312e-10)
GPRIM = 1.778e-10
GNEON = 2.03 * FOOT["canonical"]
GINFO = {"primary 1.778e-10": GPRIM, "Neon e=2.03 (1.9001e-10)": GNEON, "2.078e-10": 2.078e-10, "2.32e-10": 2.32e-10}
HEES_C, HEES_S = 3.0e-27, 3.0e-27
LINE = HEES_C + 2 * HEES_S            # 9.0e-27
PARK = 5.2e-27
AU, YR = 1.495978707e11, 3.15576e7

OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))

# ------------------------------------------------------------------ kernels (AQUAL mu(x), x = |g|/a0)
def mutated(f):
    return (lambda x: f(np.asarray(x, float) / 2.0)) if MUTATE else f

def mu_n(n):
    def f(x):
        x = np.asarray(x, float); lx = np.log(np.maximum(x, 1e-300))
        return np.exp(lx - np.logaddexp(0.0, n * lx) / n)
    return mutated(f)

def mu_cut(uc, p):
    def f(x):
        x = np.asarray(x, float)
        return 1.0 - np.exp(-(x / uc) ** p) / (1.0 + x)
    return mutated(f)

def mu_newton(x):
    return np.ones_like(np.asarray(x, float))

def well_posed(mufun):
    x = np.logspace(-6, 6, 20001); y = x * mufun(x)
    return bool(np.all(np.diff(y) > 0) and np.all(mufun(x) > 0))

# ------------------------------------------------------------------ solvers
GD = SA.Grid()
def qA(mufun, eta, Gd=None):
    Gd = Gd or GD
    u, it, du, _, _ = SA.solve(Gd, mufun, eta)
    q, sp = SA.quadrupole(Gd, u)
    return abs(q), it, du, sp

GB = None
def qB(mufun, eta):
    global GB
    GB = GB or SB.Grid(1e-4, 1e4, 512, 128)
    u, phi, it, du = SB.solve(GB, mufun, eta, itmax=400, relax=0.5)
    _, _, c2 = SB.multipoles(GB, u, eta)
    return abs(2.0 * c2), it, du

def Q2(q, a0):
    return SA.q2_si(q, a0)

# ------------------------------------------------------------------ SPARC grader (SPD1 grade_set, generalised in nu)
def nu_table(mufun):
    """Return nu(gN, a0) with x mu(x) = y solved by Newton in ln x to machine precision (seeded by a table)."""
    lxt = np.linspace(math.log(1e-9), math.log(1e9), 40001)
    lyt = lxt + np.log(mufun(np.exp(lxt)))
    if not np.all(np.diff(lyt) > 0):
        return None
    def nu(gN, a0):
        y = np.maximum(np.asarray(gN, float), 1e-300) / a0
        ly = np.log(y)
        lx = np.interp(ly, lyt, lxt)
        for _ in range(8):
            h = 1e-6
            f = lx + np.log(mufun(np.exp(lx))) - ly
            fp = 1.0 + (np.log(mufun(np.exp(lx + h))) - np.log(mufun(np.exp(lx - h)))) / (2 * h)
            lx = lx - f / fp
        return np.exp(lx - ly)
    return nu

def grade_k(G, Ts, a0, nufun, rng):
    rows, fl, fe = [], [], []
    for i in range(len(G)):
        q, Tn = G[i], Ts[i]; m = q["meta"]
        lgl = np.log10(np.maximum(nufun(q["GB"], a0) * q["GB"], 1e-300))
        Tf = np.array([np.interp(SPD.lU, SPD.lN, Tn[:, j]) for j in range(Tn.shape[1])])
        rl = Q8.fit_one(q, lgl); re_ = Q8.fit_one(q, lgl + Tf); fl.append(rl); fe.append(re_)
        rows.append(dict(Vflat=m["Vflat"], good=bool(m["Q"] <= 2 and m["Inc"] >= 30),
                         U_law=float(SPD.UPS[rl[2]]), U_ex=float(SPD.UPS[re_[2]])))
    out = dict(S_law=Q8.pooled(fl), S_ex=Q8.pooled(fe))
    for key, uk in (("law", "U_law"), ("ex", "U_ex")):
        lo = np.array([p[uk] for p in rows if p["good"] and 0 < p["Vflat"] < 100])
        hi = np.array([p[uk] for p in rows if p["good"] and p["Vflat"] > 150])
        out[f"t_{key}"] = float(np.median(lo) - np.median(hi))
    return out

def g10a(S):
    return bool(S["rms"] <= SPD.LINE_S and 0.50 <= S["U_median"] <= 0.80)

def neon_shift(mufun):
    nu1 = nu_table(mu_n(1)); nuk = nu_table(mufun)
    y = np.logspace(-2, 1, 2001)
    return float(np.max(np.abs(np.log10(nuk(y, 1.0)) - np.log10(nu1(y, 1.0)))))

# ------------------------------------------------------------------ main
def main():
    t0 = time.time(); R = dict(lane="CQ2X1", criteria="3f2bc12238", mutate=MUTATE, controls={}, rows=[], sparc={})
    tag = " -- MUTATE (mu evaluated at x/2 in solver and grader)" if MUTATE else ""
    P(f"CQ2X1 unscreened standing law Q2 (exact AQUAL){tag}. kappa = 1/2 FITTED; footings never pooled; adopts nothing.")
    P(f"bound: Hees 2014 (3 +- 3)e-27 s^-2 1 sigma; line 9.0e-27; Park 2s 5.2e-27 beside")
    C = {}
    mu1 = mu_n(1)
    # C1
    q, *_ = qA(mu_newton, 2.0); C["C1"] = q <= 1e-6
    P(f"C1 Newton |q_zz| {q:.2e} (line 1e-6) -> {'PASS' if C['C1'] else 'FAIL'}")
    # C2
    ok = True; s = []
    for f, ref in (("canonical", 0.2642), ("alt", 0.2221)):
        q, *_ = qA(mu1, GPRIM / FOOT[f]); rel = abs(q / ref - 1); ok &= rel <= 1e-3; s.append(f"{f} {q:.4f} vs {ref} ({rel:.1e})")
    C["C2"] = bool(ok); P(f"C2 ARA3 reproduction: {'; '.join(s)} -> {'PASS' if ok else 'FAIL'}")
    # C3
    ok = True; s = []
    for eta, ref in ((1.0, 0.10), (1.5, 0.12), (2.0, 0.12), (3.0, 0.12)):
        q, *_ = qA(mu_n(2), eta); rel = abs(q / ref - 1); ok &= rel <= 0.10; s.append(f"eta {eta}: {q:.4f} vs {ref} ({rel*100:.1f} %)")
    C["C3"] = bool(ok); P(f"C3 Milgrom 2009 Table 1 exact AQUAL mu_2: {'; '.join(s)} -> {'PASS' if ok else 'FAIL'}")
    if MUTATE:
        Gs = SPD.galaxies(False); T0 = [SPD.load_T("canonical", i, False) for i in range(len(Gs))]
        r = grade_k(Gs, T0, FOOT["canonical"], nu_table(mu1), np.random.default_rng(SPD.SEED))
        k = abs(r["t_ex"] - 0.170) <= 1e-9 and abs(r["S_ex"]["rms"] - 0.056047) <= 1e-6
        C["K-S1"] = bool(k); P(f"K-S1 (canonical) t_ex {r['t_ex']:+.6f}, S_ex {r['S_ex']['rms']:.6f} -> {'PASS' if k else 'FAIL'}")
        R["controls"] = C
        bit = (not C["C2"]) and (not C["C3"]) and (not C["K-S1"])
        P(f"MUTATE twin: C2, C3, K-S1 all FAIL -> {'BITES' if bit else 'DOES NOT BITE'}")
        fin(R, t0); return 1
    # C4
    ok = True; s = []
    for eta in (3.0, 5.0):
        q, *_ = qA(mu_n(40), eta); ref = eta ** -3.5 / 30; rel = abs(q / ref - 1); ok &= rel <= 0.25
        s.append(f"eta {eta}: {q:.3e} vs {ref:.3e} ({rel*100:.1f} %)")
    C["C4"] = bool(ok); P(f"C4 Milgrom Eq. 26 large-eta limit (mu_40 for mu_inf): {'; '.join(s)} -> {'PASS' if ok else 'FAIL'}")
    # C5
    qs = [qA(mu1, e)[0] for e in (0.1, 0.5, 1.0)]
    C["C5"] = bool(qs[0] < qs[1] < qs[2]); P(f"C5 deep-MOND direction mu_1: |q| at eta 0.1, 0.5, 1 = {qs[0]:.4f}, {qs[1]:.4f}, {qs[2]:.4f} -> {'PASS' if C['C5'] else 'FAIL'}")
    # C6
    ok = True; lad = {}
    for f, a0 in FOOT.items():
        qq = [qA(mu1, GPRIM / a0, SA.Grid(ns=ns, nt=nt, lmax=lm))[0] for ns, nt, lm in ((150, 48, 16), (300, 96, 24), (450, 144, 24))]
        d1, d2 = abs(qq[1] / qq[2] - 1), abs(qq[1] / qq[2] - 1)
        ok &= d1 <= 0.02 and d2 <= 0.02; lad[f] = qq
        P(f"C6 ladder {f}: {qq[0]:.4f} / {qq[1]:.4f} / {qq[2]:.4f}; top two {d1*100:.2f} %, production vs finest {d2*100:.2f} %")
    C["C6"] = bool(ok); P(f"C6 -> {'PASS' if ok else 'FAIL'}")
    # C7
    ok = True; sb = {}
    for f, a0 in FOOT.items():
        qa_ = qA(mu1, GPRIM / a0)[0]; qb_, it, du = qB(mu1, GPRIM / a0); rel = abs(qb_ / qa_ - 1); ok &= rel <= 0.05; sb[f] = qb_
        P(f"C7 second calculation {f}: S-B {qb_:.4f} vs S-A {qa_:.4f} ({rel*100:.2f} %; {it} it, change {du:.0e}); Q2 S-B {Q2(qb_, a0):.3e}")
    C["C7"] = bool(ok); P(f"C7 -> {'PASS' if ok else 'FAIL'}")
    R["controls"] = C; R["ladder"] = lad; R["S_B"] = sb
    grader_ok = all(C[k] for k in ("C1", "C2", "C3", "C4", "C5", "C6", "C7"))

    # ---- production: n family and cutoff family
    P("\n" + f"{'footing':9s} {'kernel':22s} {'field':26s} {'eta':>7s} {'|q_zz|':>8s} {'|Q2| s^-2':>10s} {'sig(+3)':>8s} {'sig(-3)':>8s} {'/Park':>6s}")
    fams = [(f"mu_{n}", mu_n(n)) for n in (1, 2, 3, 4, 5, 10)]
    for p in (2, 1):
        for uc in (3, 5, 10):
            fams.append((f"cut p{p} u_c {uc}", mu_cut(uc, p)))
    KER = {}
    for name, f in fams:
        wp = well_posed(f); KER[name] = dict(f=f, wp=wp)
        if not wp:
            P(f"  {name}: NOT WELL-POSED (x mu not increasing), not solved"); continue
        for foot, a0 in FOOT.items():
            fields = GINFO if name.startswith("mu_") else {k: GINFO[k] for k in ("primary 1.778e-10", "Neon e=2.03 (1.9001e-10)")}
            for gname, ge in fields.items():
                q, it, du, sp = qA(f, ge / a0); Qv = Q2(q, a0)
                row = dict(kernel=name, footing=foot, field=gname, g_ext=ge, eta=ge / a0, qzz=q, Q2=Qv,
                           sig_eq12=(Qv - HEES_C) / HEES_S, sig_tab1=(Qv + HEES_C) / HEES_S, over_park=Qv / PARK,
                           cassini_pass=bool(Qv <= LINE), it=it, change=du, spread=sp)
                R["rows"].append(row)
                P(f"{foot:9s} {name:22s} {gname:26s} {ge/a0:7.4f} {q:8.4f} {Qv:10.3e} {row['sig_eq12']:+8.1f} {row['sig_tab1']:+8.1f} {Qv/PARK:6.2f}")

    # ---- words
    P("")
    W = {}
    for foot in FOOT:
        r = [x for x in R["rows"] if x["kernel"] == "mu_1" and x["footing"] == foot and x["g_ext"] == GPRIM][0]
        w = "GRADER FAILED" if not grader_ok else ("STANDING LAW Q2 PASSES CASSINI" if r["Q2"] <= LINE else "STANDING LAW Q2 FAILS CASSINI")
        W[foot] = w; P(f"WORD [{foot}]: {w}  (|Q2| {r['Q2']:.3e} s^-2 = {r['Q2']/LINE:.2f}x the Hees 2-sigma line, {r['sig_eq12']:+.1f} sigma on Eq. 12)")
    R["words"] = W

    # ---- C8 Neon cross-checks
    P("\nC8 Neon cross-checks (information):")
    def row(k, foot, g):
        return [x for x in R["rows"] if x["kernel"] == k and x["footing"] == foot and abs(x["g_ext"] - g) < 1e-15][0]
    r1 = row("mu_1", "canonical", GNEON); ok1 = abs(r1["Q2"] / 3.33e-26 - 1) <= 0.05
    P(f"  standing law e 2.03 canonical: {r1['Q2']:.3e} vs Neon 3.33e-26 ({(r1['Q2']/3.33e-26-1)*100:+.1f} %) -> {'REPRODUCED' if ok1 else 'NOT REPRODUCED'}")
    C8 = dict(standing=ok1)
    for n, ref, sg in ((3, 8.1e-27, 1.7), (4, 4.8e-27, 0.6)):
        r = row(f"mu_{n}", "canonical", GNEON); okn = abs(r["Q2"] - ref) <= 1.0e-27; C8[f"mu_{n}"] = okn
        P(f"  mu_{n} e 2.03 canonical: {r['Q2']:.3e} ({r['sig_eq12']:+.2f} sigma) vs Neon {ref:.1e} (+{sg} sigma) -> {'REPRODUCED' if okn else 'NOT REPRODUCED'}")
    a, e, Pyr = 9.5826 * AU, 0.0565, 29.457
    n_ = 2 * math.pi / (Pyr * YR)
    for foot, a0 in FOOT.items():
        w = -math.sqrt(1 - e * e) * a0 / (n_ * a) * 100 * YR * 180 / math.pi * 3600e3
        if foot == "canonical":
            oks = abs(w / -6322 - 1) <= 0.02; C8["saturn"] = oks
            P(f"  Saturn d varpi/dt, constant inward a0 [{foot}]: {w:.0f} mas/cy vs Neon -6322 ({(w/-6322-1)*100:+.1f} %) -> {'REPRODUCED' if oks else 'NOT REPRODUCED'}; Hees 2014 Eq. 16 bound (0.43 +- 0.43) mas/cy")
        else:
            P(f"  Saturn d varpi/dt [{foot}]: {w:.0f} mas/cy")
        R.setdefault("saturn_mas_cy", {})[foot] = w
    R["C8"] = C8

    # ---- SPARC side
    P("\nSPARC side on SPD1's grade_set (footing a0 fixed, 175 galaxies, catalogue distances; S_ex uses the standing law's T, BORROWED-T)")
    Gs = SPD.galaxies(False); n = len(Gs)
    KS = {}
    for foot, a0 in FOOT.items():
        T0 = [SPD.load_T(foot, i, False) for i in range(n)]
        base = grade_k(Gs, T0, a0, nu_table(mu1), np.random.default_rng(SPD.SEED))
        ref_S = dict(canonical=0.056047, alt=0.055826)[foot]; ref_t = dict(canonical=0.170, alt=0.090)[foot]
        ks = abs(base["t_ex"] - ref_t) <= 1e-9 and abs(base["S_ex"]["rms"] - ref_S) <= 5e-7
        KS[foot] = bool(ks)
        P(f"K-S1 [{foot}] mu_1: t_ex {base['t_ex']:+.6f} (SPD1 {ref_t:+.3f}), S_ex {base['S_ex']['rms']:.6f} (SPD1 {ref_S}) -> {'PASS' if ks else 'FAIL'}")
        P(f"  {'kernel':22s} {'S_law':>7s} {'U':>5s} {'G10a':>6s} {'dS_law':>8s} {'t_law':>7s} {'S_ex(BT)':>9s} {'U':>5s} {'dS_ex':>8s} {'t_ex':>7s} {'Neon dmax':>9s} {'Cassini':>8s}")
        R["sparc"][foot] = {}
        for name, k in KER.items():
            if not k["wp"]:
                continue
            nuf = nu_table(k["f"])
            r = base if name == "mu_1" else grade_k(Gs, T0, a0, nuf, np.random.default_rng(SPD.SEED))
            rowq = [x for x in R["rows"] if x["kernel"] == name and x["footing"] == foot and x["g_ext"] == GPRIM][0]
            d = dict(S_law=r["S_law"], S_ex=r["S_ex"], t_law=r["t_law"], t_ex=r["t_ex"], G10a_law=g10a(r["S_law"]), G10a_ex=g10a(r["S_ex"]),
                     dS_law=r["S_law"]["rms"] - base["S_law"]["rms"], dS_ex=r["S_ex"]["rms"] - base["S_ex"]["rms"],
                     neon_dmax=neon_shift(k["f"]), cassini_pass=rowq["cassini_pass"], Q2=rowq["Q2"])
            R["sparc"][foot][name] = d
            P(f"  {name:22s} {d['S_law']['rms']:7.4f} {d['S_law']['U_median']:5.2f} {'PASS' if d['G10a_law'] else 'FAIL':>6s} {d['dS_law']:+8.4f} {d['t_law']:+7.3f} "
              f"{d['S_ex']['rms']:9.4f} {d['S_ex']['U_median']:5.2f} {d['dS_ex']:+8.4f} {d['t_ex']:+7.3f} {d['neon_dmax']:9.3f} {'pass' if d['cassini_pass'] else 'FAIL':>8s}")
        cp = [nm for nm, d in R["sparc"][foot].items() if d["cassini_pass"]]
        surv = [nm for nm in cp if R["sparc"][foot][nm]["G10a_law"]]
        word = ("SPARC GRADER FAILED" if not ks else ("PINCER HOLDS ON THIS GRADER" if not surv else "PINCER DOES NOT HOLD ON THIS GRADER"))
        R["sparc"][foot]["_pincer"] = dict(cassini_pass=cp, g10a_survivors=surv, word=word)
        P(f"PINCER [{foot}]: Cassini-passing {cp}; of these passing G10a on S_law: {surv} -> {word}")
    R["K_S1"] = KS
    fin(R, t0)
    return 0 if (grader_ok and all(KS.values())) else 1

def fin(R, t0):
    P(f"\nruntime {time.time() - t0:.0f} s")
    suf = "_MUTATE" if MUTATE else ""
    with open(os.path.join(HERE, f"cq2x1{suf}.json"), "w") as fh:
        json.dump(R, fh, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o))
    with open(os.path.join(HERE, f"cq2x1{suf}.out"), "w") as fh:
        fh.write("\n".join(OUT) + "\n")

if __name__ == "__main__":
    rc = main()
    P(f"rc={rc}")
    sys.exit(rc)
