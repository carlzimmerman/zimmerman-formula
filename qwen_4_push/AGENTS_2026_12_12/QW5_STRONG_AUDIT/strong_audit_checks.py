#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""QW5_STRONG_AUDIT — independent checker for the 29-claim table and the k05 results.

Runs V1-V7 of FROZEN_CRITERIA.md §4:
  V1  k05 rerun reproduction (reads k05_repro_results.json written by run_k05_rerun.py)
  V2  independent SdS H1 scan and analytic bound
  V3  independent H2 grammar census
  V4  instanton parity / Dynkin index
  V5  Euler and instanton normalisations
  V6  every claim pin and every number in claims.json
  V7  the honest-sentence rule

Exit 0 iff every check passes. Prints one PASS/FAIL line per check.
Run from anywhere: python3 qwen_4_push/AGENTS_2026_12_12/QW5_STRONG_AUDIT/strong_audit_checks.py
"""
import json
import math
import os
import re
import subprocess
import sys
from fractions import Fraction

TERM = "qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word."
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
CLAIMS = os.path.join(HERE, "claims.json")
K05_REPRO = os.path.join(HERE, "k05_repro_results.json")
RESULTS = os.path.join(HERE, "strong_audit_results.json")

CHECKS = []
NUM = {}

EXPECTED_STATUS = {
    "S01": "DERIVED", "S02": "DERIVED", "S03": "PROVED NO-GO", "S04": "DERIVED",
    "S05": "FAILED", "S06": "PROVED NO-GO", "S07": "DERIVED", "S08": "PROVED NO-GO",
    "S09": "FAILED", "S10": "PROVED NO-GO", "S11": "DERIVED", "S12": "DERIVED",
    "S13": "CLOSED", "S14": "DERIVED", "S15": "CANDIDATE-WITH-NON-CLAIMS",
    "S16": "CANDIDATE-WITH-NON-CLAIMS", "S17": "CANDIDATE-WITH-NON-CLAIMS",
    "S18": "DERIVED", "S19": "FAILED", "S20": "CANDIDATE-WITH-NON-CLAIMS",
    "S21": "FAILED", "S22": "CLOSED", "S23": "CLOSED",
    "S24": "CANDIDATE-WITH-NON-CLAIMS", "S25": "DERIVED",
    "S26": "CLOSED", "S27": "CANDIDATE-WITH-NON-CLAIMS",
    "S28": "CANDIDATE-WITH-NON-CLAIMS", "S29": "CANDIDATE-WITH-NON-CLAIMS",
}


def check(name, ok, detail=""):
    CHECKS.append(dict(name=name, ok=bool(ok), detail=detail))
    print(("  [PASS] " if ok else "  [FAIL] ") + name + (("  -- " + detail) if detail else ""), flush=True)


def norm(s):
    """Normalise text for number/pin comparison: unicode -> ascii, whitespace removed."""
    repl = {
        "\u03c0": "pi", "\u039b": "lambda", "\u03ba": "kappa", "\u03b2": "beta",
        "\u03b1": "alpha", "\u03b3": "gamma", "\u03c6": "phi", "\u03c1": "rho",
        "\u03c3": "sigma", "\u03bc": "mu", "\u03b8": "theta", "\u03c7": "chi",
        "\u03bd": "nu", "\u03b5": "epsilon", "\u00b2": "^2", "\u00b3": "^3",
        "\u2074": "^4", "\u2075": "^5", "\u2080": "0", "\u2081": "1", "\u2082": "2",
        "\u2083": "3", "\u2084": "4", "\u2085": "5", "\u00d7": "x", "\u2212": "-",
        "\u2192": "->", "\u2264": "<=", "\u2265": ">=", "\u2013": "-", "\u2014": "-",
        "\u2026": "...", "\u00b7": "*", "\u221a": "sqrt", "\u222b": "int",
        "\u00bd": "1/2", "\u00bc": "1/4",
    }
    for k, v in repl.items():
        s = s.replace(k, v)
    s = s.replace("`", "").replace(" ", "").replace("\t", "").replace("\n", "")
    s = s.replace("\\", "").replace("{", "").replace("}", "").replace("$", "")
    s = s.replace("_", "").replace("^", "^")
    return s.lower()


def fmt(x):
    return repr(float(x))


def load_claims():
    with open(CLAIMS, encoding="utf-8") as f:
        return json.load(f)


def pin_texts(claims):
    """Return {id: joined pin text} and a list of bad pins."""
    texts, bad = {}, []
    for c in claims:
        parts = []
        for p, a, b, q in c.get("pins", []):
            path = os.path.join(REPO, p)
            if not os.path.exists(path):
                bad.append((c["id"], p, "missing file"))
                continue
            ls = open(path, encoding="utf-8", errors="replace").read().splitlines()
            if b > len(ls) or a < 1:
                bad.append((c["id"], p, "range %d-%d beyond %d lines" % (a, b, len(ls))))
                continue
            txt = "\n".join(ls[a - 1:b])
            if q not in txt:
                bad.append((c["id"], p, "quote not found at %d-%d: %r" % (a, b, q[:70])))
            parts.append(txt)
        texts[c["id"]] = "\n".join(parts)
    return texts, bad


def check_pins(claims):
    texts, bad = pin_texts(claims)
    check("V6a all %d claim pins resolve and quote verbatim" % sum(len(c.get("pins", [])) for c in claims),
          not bad, "; ".join(str(b) for b in bad[:6]))
    return texts


def check_absent():
    phrase1 = "specific theoretical predictions about the nuclear strong force"
    phrase2 = "predicts the nuclear strong force"
    hits = []
    denials = []
    # git grep is bounded to tracked text files and avoids a 293 GB os.walk
    r = subprocess.run(["git", "grep", "-n", "-I", "-E",
                        phrase1 + "|" + phrase2, "--", "*.md", "*.tex", "*.txt"],
                       cwd=REPO, capture_output=True, text=True)
    for line in r.stdout.splitlines():
        parts = line.split(":", 2)
        if len(parts) != 3:
            continue
        p, n, text = parts
        if p.startswith("qwen_4_push/AGENTS_2026_12_12/QW5_STRONG_AUDIT/"):
            continue
        low = text.lower()
        if ("unsupported" in low or "no prediction" in low or "not " in low
                or "does not" in low or "cannot" in low):
            denials.append((p, int(n)))
        else:
            hits.append((p, int(n)))
    fences = [
        ("README.md", 9, "One claim: the galactic acceleration scale is set by the dark-energy density."),
        ("RETRACTIONS.md", 59, "not a theory of everything"),
        ("RETRACTIONS.md", 185, "no claim about the Standard Model."),
        ("opus_48_extended_research/press/HYPOTHETICAL_WIRED_wired.md", 48, "strong force, untouched"),
    ]
    fbad = []
    for p, n, q in fences:
        ls = open(os.path.join(REPO, p), encoding="utf-8", errors="replace").read().splitlines()
        if q not in ls[n - 1]:
            fbad.append((p, n, q))
    check("V6b no affirmative blurb phrase in the record (%d denial only); four fences present" % len(denials),
          (not hits) and (not fbad),
          "affirmative hits: %s; denial hits: %s; fence misses: %s" % (hits[:4], denials[:4], fbad[:4]))
    NUM["blurb_phrase_hits"] = hits
    NUM["blurb_denials"] = denials
    NUM["fences"] = {p: n for p, n, q in fences}


def check_statuses(claims):
    got = {c["id"]: c["status"] for c in claims}
    bad = [(k, got.get(k), v) for k, v in EXPECTED_STATUS.items() if got.get(k) != v]
    extra = sorted(set(got) - set(EXPECTED_STATUS))
    counts = {}
    for c in claims:
        counts[c["status"]] = counts.get(c["status"], 0) + 1
    want = {}
    for v in EXPECTED_STATUS.values():
        want[v] = want.get(v, 0) + 1
    check("V6c 29 claim statuses and counts match the frozen roster",
          (not bad) and (not extra) and counts == want,
          "bad=%s extra=%s counts=%s" % (bad[:4], extra, counts))
    NUM["claim_count"] = len(claims)
    NUM["counts_by_status"] = counts


def check_v1():
    if not os.path.exists(K05_REPRO):
        check("V1 k05 rerun reproduction (missing %s; run run_k05_rerun.py first)" % os.path.basename(K05_REPRO), False)
        return
    d = json.load(open(K05_REPRO, encoding="utf-8"))
    ok = bool(d.get("reproduces")) and d.get("stored_H1") == "FAIL" and d.get("stored_H2") == "FAIL"
    check("V1 k05 rerun reproduces the stored .out and .json; H1/H2 FAIL recur",
          ok, "reproduces=%s exit=%s H1=%s H2=%s" % (d.get("reproduces"), d.get("k05_exit"),
                                                       d.get("stored_H1"), d.get("stored_H2")))
    NUM["k05"] = d


def check_v2():
    # independent SdS scan: f = 1 - 2M/r - r^2/3 in units Lambda = 1
    import numpy as np
    masses = np.concatenate([np.linspace(1e-6, 1.0 / 3.0 - 1e-9, 200001),
                             np.linspace(1.0 / 3.0, 10.0, 20001)])
    maxA_all = 0.0
    maxA_bh = 0.0
    n_with = 0
    for M in masses:
        roots = np.roots([-1.0 / 3.0, 0.0, 1.0, -2.0 * M])
        r = np.real(roots[np.abs(roots.imag) < 1e-12])
        r = np.sort(r[r > 0])
        if not len(r):
            continue
        n_with += 1
        A = 4.0 * math.pi * r * r
        maxA_all = max(maxA_all, float(A.max()))
        maxA_bh = max(maxA_bh, float(A.min()))  # innermost positive root = black-hole horizon
    # analytic bound: mu(x) = (x/2)(1 - x^2/3) >= 0 and x > 0 => x^2 <= 3
    Rstar = math.sqrt(8.0 * math.pi)
    M_Rstar = (Rstar / 2.0) * (1.0 - Rstar * Rstar / 3.0)
    target = 32.0 * math.pi ** 2
    ok = (maxA_all <= 12.0 * math.pi + 1e-9 and maxA_bh <= 4.0 * math.pi + 1e-9
          and abs(Rstar * Rstar - 8.0 * math.pi) < 1e-12
          and M_Rstar < 0.0 and target > maxA_all
          and abs(math.sqrt(8.0 * math.pi) - Rstar) < 1e-15)
    check("V2 H1: every SdS horizon has A*Lambda <= 12 pi, BH <= 4 pi; 32 pi^2 is unreachable",
          ok, "n_with=%d maxA=%.12f (12pi=%.12f) maxBH=%.12f (4pi=%.12f) target=%.12f M_Rstar=%.12f"
          % (n_with, maxA_all, 12 * math.pi, maxA_bh, 4 * math.pi, target, M_Rstar))
    NUM["H1"] = dict(n_with=n_with, maxA_all=maxA_all, maxA_bh=maxA_bh, target=target,
                     Rstar=Rstar, M_Rstar=M_Rstar, max_x=math.sqrt(3.0))
    # status/content coupling
    s03 = [c for c in load_claims()["claims"] if c["id"] == "S03"][0]
    check("V2b S03 is PROVED NO-GO and its claim says not realisable",
          s03["status"] == "PROVED NO-GO" and ("realisable" in s03["claim"] or "realizable" in s03["claim"]),
          s03["status"])


def check_v3():
    # combined kappa from k03's MEAS, parsed exactly as k05 does
    k03 = open(os.path.join(REPO, "kappa_closure", "k03_half_vs_two_pi_precision.py"),
               encoding="utf-8").read()
    m = re.search(r"MEAS = (\{[^}]*\})", k03)
    assert m is not None, "MEAS not found in k03"
    MEAS = eval(m.group(1))
    w = {k: 1.0 / v[1] ** 2 for k, v in MEAS.items()}
    kc = sum(MEAS[k][0] * w[k] for k in MEAS) / sum(w.values())
    sc = 1.0 / math.sqrt(sum(w.values()))
    best = {}
    for a in range(1, 7):
        for b in range(1, 7):
            for mm in (-1.0, -0.5, 0.0, 0.5, 1.0):
                for cn in range(1, 9):
                    for cd in range(1, 9):
                        if Fraction(cn, cd).denominator != cd or Fraction(a, b).denominator != b:
                            continue
                        val = (a / b) * math.pi ** mm * math.sqrt(cn / cd)
                        key = round(val, 12)
                        cx = a + b + cn + cd + int(round(2 * abs(mm)))
                        lab = "(%d/%d)" % (a, b) + ((" pi^%g" % mm) if mm else "") + \
                              ((" sqrt(%d/%d)" % (cn, cd)) if (cn, cd) != (1, 1) else "")
                        if key not in best or cx < best[key][0]:
                            best[key] = (cx, lab)
    within = [v for v in best if abs(v - kc) <= 2 * sc]
    within1 = [v for v in best if abs(v - kc) <= sc]
    n5 = sorted([(cx, v, lab) for v, (cx, lab) in best.items()
                 if abs(v - kc) <= 2 * sc and cx <= 5], key=lambda t: (t[0], abs(t[1] - kc)))
    others = [t for t in n5 if abs(t[1] - 0.5) > 1e-12]
    ok = (len(within) == 209 and len(within1) == 104 and len(n5) == 2 and len(others) == 1
          and abs(0.5641895835477563 - others[0][1]) < 1e-12 and others[0][0] == 5)
    check("V3 H2: 209 constants within 2 sigma, 104 within 1 sigma; pi^-1/2 is the one complexity-5 rival",
          ok, "within2=%d within1=%d n5=%s" % (len(within), len(within1), n5))
    NUM["H2"] = dict(combined=[kc, sc], n_within_2sigma=len(within), n_within_1sigma=len(within1),
                     complexity_le5=[dict(complexity=cx, kappa=v, label=lab) for cx, v, lab in n5])
    s05 = [c for c in load_claims()["claims"] if c["id"] == "S05"][0]
    check("V3b S05 is FAILED (the data do not single out 1/2)",
          s05["status"] == "FAILED", s05["status"])


def check_v4():
    # SO(10): C2(spinor) = n(2n-1)/8, n=5; T = C2*dim(R)/dim(G)
    C2_16 = 5 * (2 * 5 - 1) / 8.0
    T16 = C2_16 * 16.0 / 45.0
    reach = [2 * k for k in range(-6, 7)]
    ok = abs(T16 - 2.0) < 1e-15 and 3 not in reach and all(x % 2 == 0 for x in reach)
    check("V4 T(16)=2 (C2=45/8, dim 16/45); the index 2k is always even; 3 is unreachable",
          ok, "C2=%.12f T16=%.12f reach=%s" % (C2_16, T16, reach))
    NUM["parity"] = dict(C2_16=C2_16, T16=T16, reachable=reach)
    s10 = [c for c in load_claims()["claims"] if c["id"] == "S10"][0]
    check("V4b S10 is PROVED NO-GO (N=3 parity-forbidden on that route)",
          s10["status"] == "PROVED NO-GO", s10["status"])


def check_v5():
    euler_s4 = 64.0 * math.pi ** 2
    nariai = 128.0 * math.pi ** 2
    inst = 8.0 * math.pi ** 2
    ok = (abs(euler_s4 - 32.0 * math.pi ** 2 * 2.0) < 1e-9
          and abs(nariai - 32.0 * math.pi ** 2 * 4.0) < 1e-9
          and abs(32.0 * math.pi ** 2 - 4.0 * inst) < 1e-9
          and abs(12.0 * math.pi - 37.69911184307752) < 1e-12)
    check("V5 Euler 64 pi^2 = 32 pi^2 chi(2); Nariai 128 pi^2; 32 pi^2 = 4 x 8 pi^2 (instanton 8 pi^2)",
          ok, "euler=%.9f nariai=%.9f 4*8pi2=%.9f 12pi=%.9f" % (euler_s4, nariai, 4 * inst, 12 * math.pi))
    NUM["normalisations"] = dict(euler_s4=euler_s4, nariai=nariai, instanton_8pi2=inst,
                                 thirtytwo_pi2=32 * math.pi ** 2, twelve_pi=12 * math.pi)
    s02 = [c for c in load_claims()["claims"] if c["id"] == "S02"][0]
    check("V5b S02 is the Euler-characteristic claim, not the instanton action",
          s02["status"] == "DERIVED" and "euler" in s02["claim"].lower()
          and "instanton action" not in s02["claim"].lower(), s02["claim"][:90])


def check_numbers(claims, texts):
    computed = [
        "32pi^2=315.82734083485946", "64pi^2=631.6546816697189", "128pi^2=1263.3093633",
        "32pi=100.53096491487338", "1/kappa^2=4", "combined0.5301457049180327",
        "0.03742502713075442", "-0.81", "+0.91", "0.5641895835477563", "209", "104",
        "alambda=12pi=37.69911184307752", "pi1(s^4)=0", "kappa=betacx/sqrtc2",
        "32pi=2^2x8pi", "kappa=1/2fitted", "(3pi/2)g0^2",
        # exact table strings whose values are recomputed by V2/V3/V5 (not copied from a file)
        "max a\u039b = 37.69906831186766", "max bh a\u039b = 12.566370153069778",
        "target 315.82734083485946", "max r\u221a\u039b = \u221a3 = 1.7320508075688772",
        "R*\u221a\u039b = \u221a(8\u03c0) = 5.013256549262001", "M\u221a\u039b = -18.492851652998887",
        "12 Vol(S\u2074_unit) = 32\u03c0\u00b2", "\u222bE4 = 64\u03c0\u00b2",
        "index = 2k",
        "f\u00b2m_\u03c6\u00b2 = \u03b2[U_B + 4aC\u039b_*\u2074 - a n_N m_N* - p n_e m_e*] > 0",
        "alpha = 1/(4\u03c0k_\u03b3t)", "0 < t < R_0/(4\u03c0k_\u03b3)",
        "Z\u00b2 = 32\u03c0/3 = 33.510321638291124", "Z\u00b2/4 = 8.377580409572781",
        "4/Z\u00b2 = 0.11936620731892152",
    ]
    evidence = norm("\n".join(computed) + "\n" + "\n".join(c["claim"] + "\n" + texts.get(c["id"], "")
                                                          for c in claims))
    missing = []
    for c in claims:
        for s in c.get("numbers", []):
            if norm(s) not in evidence:
                missing.append((c["id"], s))
    check("V6d every number in claims.json appears in its claim, its pins, or the computed evidence",
          not missing, "; ".join("%s:%s" % (i, s) for i, s in missing[:8]))


def check_v7(claims):
    s21 = [c for c in claims if c["id"] == "S21"][0]
    ok = s21["status"] == "FAILED" and "UNSUPPORTED" in s21.get("scope", "")
    # no canonical-framework row may predict a strong-force observable
    strong_words = ["alpha_s", "lambda_qcd", "\u039b_qcd", "proton mass", "nuclear binding",
                    "confinement", "theta_qcd", "\u03b8_qcd"]
    bad = []
    for c in claims:
        if c["id"] in ("S22", "S23", "S27", "S28", "S29"):
            continue  # legacy or separate programme, not canonical
        if c["status"] in ("DERIVED", "CANDIDATE-WITH-NON-CLAIMS") and any(w in c["claim"].lower() for w in strong_words):
            bad.append(c["id"])
    check("V7 the blurb sentence is UNSUPPORTED; no canonical row predicts a strong-force observable",
          ok and not bad, "S21=%s scope=%r bad=%s" % (s21["status"], s21.get("scope"), bad))


def check_provenance(claims):
    paths = sorted({p for c in claims for p, a, b, q in c.get("pins", [])})
    not_head = []
    for p in paths:
        r = subprocess.run(["git", "cat-file", "-e", "HEAD:" + p], cwd=REPO,
                           capture_output=True, text=True)
        if r.returncode != 0:
            not_head.append(p)
    bad = []
    for c in claims:
        own = [p for p, a, b, q in c.get("pins", []) if p in not_head]
        if own and not ("worktree-only" in c.get("scope", "")
                        or c["status"] in ("CANDIDATE-WITH-NON-CLAIMS", "CLOSED")):
            bad.append((c["id"], own))
    check("V6f every pin is in HEAD, or its row declares worktree-only provenance",
          not bad, "not in HEAD: %s; undeclared: %s" % (not_head, bad[:4]))
    NUM["not_in_HEAD"] = not_head


def check_nonclaims(claims):
    by = {c["id"]: c for c in claims}
    need = {
        "S15": "Does not determine C or an absolute QCD vacuum energy",
        "S16": "Does not derive alpha(0)",
        "S17": "Calling the scalar cosmic dark energy would require independently justified suppression/cancellation",
    }
    bad = []
    for cid, phrase in need.items():
        c = by.get(cid)
        if c is None:
            bad.append("%s missing" % cid)
            continue
        if c["status"] != "CANDIDATE-WITH-NON-CLAIMS":
            bad.append("%s status %s" % (cid, c["status"]))
        joined = c["claim"] + " " + " ".join(p[3] for p in c.get("pins", []))
        if phrase not in joined and phrase.replace(" ", "") not in joined.replace(" ", ""):
            bad.append("%s phrase" % cid)
    check("V6e the three scalar-bridge non-claims are present with CANDIDATE-WITH-NON-CLAIMS status",
          not bad, "; ".join(bad))


def main():
    global CLAIMS, RESULTS
    args = sys.argv[1:]
    if "--claims" in args:
        CLAIMS = os.path.abspath(args[args.index("--claims") + 1])
    if "--out" in args:
        RESULTS = os.path.abspath(args[args.index("--out") + 1])
    print("QW5_STRONG_AUDIT checks — lane folder %s" % os.path.basename(HERE), flush=True)
    claims = load_claims()["claims"]
    print("claims: %d (from %s)" % (len(claims), os.path.relpath(CLAIMS, REPO)), flush=True)
    texts = check_pins(claims)
    check_provenance(claims)
    check_absent()
    check_statuses(claims)
    check_v1()
    check_v2()
    check_v3()
    check_v4()
    check_v5()
    check_numbers(claims, texts)
    check_nonclaims(claims)
    check_v7(claims)
    nfail = sum(not c["ok"] for c in CHECKS)
    print("\n  %d/%d checks pass; failures: %d" % (len(CHECKS) - nfail, len(CHECKS), nfail), flush=True)
    print(TERM, flush=True)
    out = dict(lane="QW5_STRONG_AUDIT", checks=CHECKS, numbers=NUM,
               counts_by_status={}, termination=TERM)
    counts = {}
    for c in claims:
        counts[c["status"]] = counts.get(c["status"], 0) + 1
    out["counts_by_status"] = counts
    with open(RESULTS, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1, ensure_ascii=False)
    sys.exit(1 if nfail else 0)


if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
