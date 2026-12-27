#!/usr/bin/env python3
"""K19: two statements of the flagship paper about data, checked. Rules: FROZEN_CRITERIA_K19.md.

A. Does the scatter of the radial-acceleration relation exclude one draw of a0 per galaxy? A draw is planted in the
   real SPARC galaxies and read back with the record's own grader (QX8's rules, as re-programmed in
   qwen_4_push/AGENTS_2026_12_12/QW7_RAR_EVIDENCE/scripts/rar_qx8_convention.py).
B. Where do 1/2 and its rivals stand against the current measured kappa (CFG493)?

Run: python3 kappa19_data_side.py            exit 0 if every check passes (the words are results, not checks)
     KAPPA19_MUTATE=1 python3 kappa19_data_side.py    U_d held in the graded branch; exit 1 when the sabotage bites
"""
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
DATA = os.path.join(REPO, "real_research", "data", "sparc_data")
MUTATE = os.environ.get("KAPPA19_MUTATE") == "1"
KMS2 = 1e6 / 3.0856775814913673e19
A0 = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}
OBS_W = {"canonical": 0.054088, "alt": 0.053718}      # rar_qx8_convention.out, weighted
OBS_E = {"canonical": 0.151412, "alt": 0.156644}      # the same grader, every point equal
SENS = 0.075831                                       # kappa4_pg_uniformity.out, sample-averaged sensitivity
UPS = np.round(np.arange(0.30, 1.2001, 0.01), 2)
NSKY, SEED = 200, 20261226
CHECKS, OUT = [], {"mutate": MUTATE}


def check(name, ok, detail):
    CHECKS.append((name, bool(ok), detail))
    print("  [%s] %s   %s" % ("PASS" if ok else "FAIL", name, detail))


def law(gb, a0):
    return 0.5 * gb + np.sqrt(0.25 * gb * gb + a0 * np.maximum(gb, 0.0))


def load():
    gals = []
    for f in sorted(x for x in os.listdir(DATA) if x.endswith("_rotmod.dat")):
        d = np.loadtxt(os.path.join(DATA, f), comments="#")
        r, V, eV, Vg, Vd, Vb = (d[:, i] for i in range(6))
        if len(r) < 3 or not (r > 0).all():
            assert len(r) < 3, f
            continue
        gals.append(dict(go=KMS2 * V ** 2 / r, gas=KMS2 * np.sign(Vg) * Vg ** 2 / r, disk=KMS2 * Vd ** 2 / r,
                         bul=KMS2 * Vb ** 2 / r, w=(np.clip(V, 1, None) / np.clip(eV, 1, None)) ** 2,
                         ev=np.clip(eV, 1, None) / np.clip(V, 1, None)))
    for g in gals:
        g["gb"] = g["gas"][None, :] + UPS[:, None] * (g["disk"][None, :] + 1.4 * g["bul"][None, :])
    return gals


def grade(g, lgo, good, llaw, weighted, hold=None):
    """Least mean square over the U grid. Returns (sum of weights, sum of w r^2, index of U)."""
    ok = (g["gb"] > 0) & good[None, :]
    R = np.where(ok, lgo[None, :] - llaw, 0.0)
    W = np.where(ok, g["w"][None, :] if weighted else 1.0, 0.0)
    sw, sr = W.sum(1), (W * R * R).sum(1)
    j = int(np.argmin(sr / np.maximum(sw, 1e-300))) if hold is None else hold
    return sw[j], sr[j], j


def pooled(rows):
    a = np.array([(r[0], r[1]) for r in rows])
    return math.sqrt(a[:, 1].sum() / a[:, 0].sum())


def part_a(gals):
    print("\nA. ONE DRAW OF a0 PER GALAXY, PLANTED IN %d SPARC GALAXIES, %d SKIES" % (len(gals), NSKY))
    words = {}
    for foot, a0 in A0.items():
        print("\n%s" % foot)
        for g in gals:
            g["good"] = g["go"] > 0
            g["lgo"] = np.log10(np.where(g["good"], g["go"], 1.0))
            g["llaw"] = np.log10(np.where(g["gb"] > 0, law(g["gb"], a0), 1.0))
        base_w = [grade(g, g["lgo"], g["good"], g["llaw"], True) for g in gals]
        base_e = [grade(g, g["lgo"], g["good"], g["llaw"], False) for g in gals]
        sw, se = pooled(base_w), pooled(base_e)
        check("KA1 the grader gives the record's numbers back", abs(sw - OBS_W[foot]) < 2e-6 and abs(se - OBS_E[foot]) < 2e-6,
              "weighted %.6f (%.6f), equal %.6f (%.6f)" % (sw, OBS_W[foot], se, OBS_E[foot]))
        rng = np.random.default_rng(SEED)
        res = {k: [] for k in ("w", "e", "wn", "en", "held_e")}
        for s in range(-1, NSKY):
            x = np.ones(len(gals)) if s < 0 else np.linalg.norm(rng.standard_normal((len(gals), 3)), axis=1) / math.sqrt(3)
            xc = x / math.exp(np.log(x).mean()) if s >= 0 else x
            rw, re, rwn, ren, rh = [], [], [], [], []
            for i, g in enumerate(gals):
                jw, je = base_w[i][2], base_e[i][2]
                for (jj, rows, noisy, wt) in ((jw, rw, rwn, True), (je, re, ren, False)):
                    gb = g["gb"][jj]
                    good = (gb > 0) & g["good"]
                    lg = np.where(good, np.log10(np.where(good, law(np.where(good, gb, 1.0), a0 * x[i]), 1.0)), 0.0)
                    rows.append(grade(g, lg, good, g["llaw"], wt, hold=jj if (MUTATE and s >= 0) else None))
                    if s >= 0:
                        v = np.clip(1.0 + g["ev"] * rng.standard_normal(len(gb)), 0.05, None)
                        noisy.append(grade(g, lg + 2 * np.log10(v), good, g["llaw"], wt, hold=jj if MUTATE else None))
                if s >= 0:
                    gb = g["gb"][je]
                    good = (gb > 0) & g["good"]
                    lg = np.where(good, np.log10(np.where(good, law(np.where(good, gb, 1.0), a0 * xc[i]), 1.0)), 0.0)
                    rh.append(grade(g, lg, good, g["llaw"], False, hold=je))
            if s < 0:
                check("KA2 no draw, no scatter", pooled(rw) < 1e-6 and pooled(re) < 1e-6, "%.1e / %.1e dex" % (pooled(rw), pooled(re)))
                continue
            for k, rows in (("w", rw), ("e", re), ("wn", rwn), ("en", ren), ("held_e", rh)):
                res[k].append(pooled(rows))
        q = {k: np.percentile(v, [5, 50, 95]) for k, v in res.items()}
        check("KA3 star masses held, log a0 centred: K4's 0.0758 dex to 10 per cent", abs(q["held_e"][1] / SENS - 1) < 0.10,
              "%.4f dex" % q["held_e"][1])
        above = float(np.mean(np.array(res["w"]) > OBS_W[foot]))
        above_e = float(np.mean(np.array(res["e"]) > OBS_E[foot]))
        word = "THE EXCLUSION STANDS" if above >= 0.95 else "THE EXCLUSION FALLS"
        words[foot] = word
        lab = "star masses HELD (sabotage)" if MUTATE else "star masses fitted again, as the grader does"
        print("  %s" % lab)
        print("  error-weighted: a draw leaves %.4f dex [%.4f, %.4f], no noise; observed %.6f; above it in %.0f of 100 skies"
              % (q["w"][1], q["w"][0], q["w"][2], OBS_W[foot], 100 * above))
        print("  the same with the quoted speed errors: %.4f [%.4f, %.4f]; above the observed in %.0f of 100"
              % (q["wn"][1], q["wn"][0], q["wn"][2], 100 * float(np.mean(np.array(res["wn"]) > OBS_W[foot]))))
        print("  every point equal: a draw leaves %.4f [%.4f, %.4f], no noise; observed %.6f; above it in %.0f of 100"
              % (q["e"][1], q["e"][0], q["e"][2], OBS_E[foot], 100 * above_e))
        print("  the same with the quoted speed errors: %.4f [%.4f, %.4f]" % (q["en"][1], q["en"][0], q["en"][2]))
        print("  WORD, %s: %s" % (foot, word))
        OUT[foot] = dict(observed_weighted=sw, observed_equal=se, word=word, share_above_weighted=above,
                         share_above_weighted_noise=float(np.mean(np.array(res["wn"]) > OBS_W[foot])),
                         share_above_equal=above_e, **{k: [float(z) for z in v] for k, v in q.items()})
    ln = math.log(10)
    sd = math.sqrt(math.pi ** 2 / 8 - 1) / ln
    joint = "THE EXCLUSION STANDS" if all(w.endswith("STANDS") for w in words.values()) else "THE EXCLUSION FALLS"
    print("\nA draw per galaxy means a scatter of log a0 of %.4f dex. Measured galaxy by galaxy: 0.176 dex (SB2), 0.19 +- 0.03 in the"
          "\npaper it repeats (arXiv:2612.25635): %.1f errors from it." % (sd, (sd - 0.19) / 0.03))
    print("JOINT WORD: %s" % joint)
    OUT.update(joint=joint, sd_log_a0=sd)


def part_b():
    print("\nB. THE MEASURED KAPPA (CFG493) AND THE CANDIDATES OF K11")
    c = json.load(open(os.path.join(REPO, "campaign_fresh_gravity", "CFG493_kappa_combined", "cfg493_kappa_combined_results.json")))["combined"]
    s = c["sigma"]
    k11 = json.load(open(os.path.join(HERE, "kappa11_results.json")))["rows"]
    rows = [(r["name"], float(r["value"])) for r in k11]
    assert len(rows) == 11
    OUT["B"] = {}
    for foot in A0:
        k, dk = c[foot]["kappa"], c[foot]["sigma"]
        pull = lambda v: math.log10(v / k) / s
        for name, v in (("1/2", 0.5), ("1/sqrt(pi)", 1 / math.sqrt(math.pi))):
            check("KA4 CFG493's own pull of %s, %s" % (name, foot), abs(pull(v) - c[foot]["pulls"][name]) < 1e-3,
                  "%.4f (%.4f)" % (pull(v), c[foot]["pulls"][name]))
        ps = {n: pull(v) for n, v in rows}
        ps["kappa = pi (Unruh matching)"] = pull(math.pi)
        within = sum(1 for n, _ in rows if abs(ps[n]) < 2)
        print("  %s: kappa = %.3f +- %.3f, alpha = 2 kappa = %.2f +- %.2f; error of a0 %.1f per cent" % (foot, k, dk, 2 * k, 2 * dk, 100 * s * math.log(10)))
        for n, p in sorted(ps.items(), key=lambda t: t[1]):
            print("      %-34s %+.2f" % (n, p))
        print("      within 2: %d of 11" % within)
        OUT["B"][foot] = dict(kappa=k, sigma=dk, alpha=2 * k, alpha_sigma=2 * dk, pulls=ps, within2=within)


def main():
    gals = load()
    part_a(gals)
    part_b()
    if MUTATE:
        n = json.load(open(os.path.join(HERE, "kappa19_results.json")))
        for foot in A0:
            up = OUT[foot]["w"][1] / n[foot]["w"][1]
            check("SABOTAGE star masses held: the planted scatter rises by at least a quarter, %s" % foot, not up >= 1.25,
                  "x %.2f (a FAIL here means the sabotage bites)" % up)
    bad = [c for c in CHECKS if not c[1]]
    print("\nK19: %d of %d checks pass" % (len(CHECKS) - len(bad), len(CHECKS)))
    OUT["checks"] = [dict(name=a, ok=b, detail=d) for a, b, d in CHECKS]
    with open(os.path.join(HERE, "kappa19_results%s.json" % ("_MUTATE" if MUTATE else "")), "w") as fh:
        json.dump(OUT, fh, indent=1)
        fh.write("\n")
    print("Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
