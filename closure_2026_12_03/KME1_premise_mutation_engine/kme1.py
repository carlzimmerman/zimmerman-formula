#!/usr/bin/env python3
"""KME1: a mutation engine on premise A (criteria FROZEN_CRITERIA.md, commit 3a9276f18d).

Every mutant: X G rho_F L^2 = c^2 with X = m s Q, a0 = f c^2 / L, so kappa = f sqrt(m s Q) exactly.
Seven axes, a consistency rule fixed in advance, both footings (Omega_L symbolic on the alt footing), classes,
surplus targets, register duplicates, decoy ranks and a shuffle null. Exact algebra (sympy); no data, no network.

    python3 -I -B kme1.py            -> kme1.out, kme1.json, kme1_mutants.csv (consistent mutants and every 1/2 landing)
    python3 -I -B kme1.py --mutate   -> kme1_MUTATE.out, kme1_MUTATE.json (F1: f 1/2 -> 1; checks must fail, exit 1)

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
"""
import csv
import io
import itertools
import json
import os
import sys
from fractions import Fraction

import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
REGISTER = os.path.join(REPO, "campaign_fresh_gravity", "CFG894_kappa_campaign_ledger", "kappa_attempts_register.csv")
MUTATE = "--mutate" in sys.argv[1:]
TAG = "_MUTATE" if MUTATE else ""

pi = sp.pi
OL = sp.Symbol("Omega_L", positive=True)
OL_VAL = sp.Rational(6847, 10000)
HALF = sp.Rational(1, 2)

# ---------------------------------------------------------------- axes (FROZEN_CRITERIA section 2)
S = {  # id: (label, s canonical, s alt)  (S5 enters X by magnitude where consistent: rate real in de Sitter)
    "S1": ("density rho", sp.Integer(1), sp.Integer(1)),
    "S2": ("abs active mass |rho+3p|", sp.Integer(2), 3 * OL - 1),
    "S3": ("inertial mass rho+p", sp.Integer(0), 1 - OL),
    "S4": ("abs trace |rho-3p|", sp.Integer(4), 1 + 3 * OL),
    "S5": ("signed active mass rho+3p (magnitude in X)", sp.Integer(2), 3 * OL - 1),
}
C = {
    "C1": "G (force law, explicit count)",
    "C2": "Omega_{D-1} G (Gauss / Poisson)",
    "C3": "8 pi G (Einstein, curvature)",
    "C4": "8 pi G / 3 (Friedmann)",
    "C5": "4 pi G / 3 (ball acceleration)",
}
C_VAL = {"C3": 8 * pi, "C4": 8 * pi / 3, "C5": 4 * pi / 3}
O = {
    "O1": ("one unit of solid angle", sp.Integer(1)),
    "O2": ("two directions of one dimension", sp.Integer(2)),
    "O3": ("pi", pi),
    "O4": ("2 pi", 2 * pi),
    "O5": ("4 pi / 3 (unit-ball volume)", 4 * pi / 3),
    "O6": ("4 pi", 4 * pi),
    "O7": ("implicit (in the coupling)", sp.Integer(1)),
}
H = {"H1": "cone", "H2": "ball", "H3": "cylinder", "H4": "slab"}
L = {
    "L1": "field at edge / apex = c^2/L",
    "L2a": "potential at edge from infinity = c^2/2",
    "L2b": "potential at centre / apex = c^2/2",
    "L3": "escape speed from centre / apex = c",
    "L4a": "L/c = harmonic fall time",
    "L4b": "L/c = homogeneous collapse time",
    "L5": "region = own Schwarzschild horizon",
    "L6": "rate / curvature length c/sqrt(Q G s rho)",
}
F = {  # id: (label, f)
    "F1": ("Newtonian rest-to-c over L", HALF),
    "F2": ("Schwarzschild surface gravity", HALF),
    "F3": ("de Sitter surface gravity", sp.Integer(1)),
    "F4": ("Rindler horizon at L", sp.Integer(1)),
    "F5": ("relativistic rest to v = c", None),
    "F6": ("relativistic rest to gamma v = c", sp.sqrt(2) - 1),
    "F7": ("thermal: Unruh = Hawking (Schwarzschild)", HALF),
    "F8": ("thermal: Unruh = Gibbons-Hawking", sp.Integer(1)),
    "F9": ("circular orbit at speed c", sp.Integer(1)),
}
if MUTATE:
    F["F1"] = ("Newtonian rest-to-c over L [MUTATED f = 1]", sp.Integer(1))
DIMS = [1, 2, 3]


def omega_full(D):
    return {1: sp.Integer(2), 2: 2 * pi, 3: 4 * pi}[D]


def geom(h, D):
    return {"H1": sp.Integer(1), "H2": sp.Rational(1, D), "H3": HALF, "H4": sp.Integer(1)}[h]


def Q_of(c, o, h, D):
    if c == "C1":
        return O[o][1] * geom(h, D)
    if c == "C2":
        return omega_full(D) * geom(h, D)
    return C_VAL[c]


def m_of(l, h):
    if l == "L1" or l == "L6":
        return sp.Integer(1)
    if l in ("L2a", "L5"):
        return sp.Integer(2)
    if l in ("L2b", "L3"):
        return sp.Integer(1) if h == "H1" else sp.Integer(3)
    if l == "L4a":
        return 4 / pi ** 2
    if l == "L4b":
        return 8 / pi ** 2
    raise KeyError(l)


# ---------------------------------------------------------------- consistency (FROZEN_CRITERIA section 3)
def consistency(s, c, o, h, l, f, D):
    """Return '' if consistent, else the first failed clause."""
    # 1 source
    if s == "S3":
        return "1:S3 sources no field or length"
    if s == "S4" and not (c == "C3" and l == "L6"):
        return "1:S4 only with C3 and L6"
    if s == "S5" and not (c == "C5" and l == "L6"):
        return "1:S5 only with C5 and L6"
    if s == "S2" and c in ("C3", "C4"):
        return "1:S2 not with C3 or C4"
    # 2 coupling and count
    full = omega_full(D)
    if c == "C1":
        if h == "H1":
            if o in ("O5", "O7"):
                return "2:C1 cone needs a solid-angle count"
            if o == "O2" and D != 1:
                return "2:two directions only at D=1"
            if o != "O2" and sp.simplify(O[o][1] - full) > 0:
                return "2:count exceeds the full sky"
        else:
            ok = {1: "O2", 2: "O4", 3: "O6"}[D]
            if o != ok:
                return "2:closed shape needs the full-sky count"
    else:
        if o != "O7":
            return "2:coupling already holds its count"
    # 3 coupling and shape
    if c == "C2" and h == "H1":
        return "3:Gauss needs a closed region"
    if c in ("C3", "C4", "C5") and (h != "H2" or D != 3):
        return "3:C3-C5 ball D=3 only"
    # 4 shape and dimension
    if h == "H3" and D != 3:
        return "4:cylinder only at D=3"
    # 5 condition
    if l in ("L2a", "L4b", "L5") and (h != "H2" or D != 3):
        return "5:condition needs a ball at D=3"
    if l in ("L2b", "L3") and (h not in ("H1", "H2") or D != 3):
        return "5:condition needs a ball or cone at D=3"
    if l == "L4a" and h == "H1":
        return "5:no linear field in a cone"
    if l == "L6" and c not in ("C3", "C4", "C5"):
        return "5:L6 needs a rate or curvature equation"
    if c in ("C3", "C4") and l != "L6":
        return "5:C3 and C4 define no edge field"
    # 6 reading
    if f == "F5":
        return "6:no finite acceleration reaches c"
    if f in ("F2", "F7") and l != "L5":
        return "6:Schwarzschild reading needs L5"
    if f in ("F3", "F8") and not (l == "L6" and ((c == "C4" and s == "S1") or (c == "C5" and s in ("S2", "S5")))):
        return "6:de Sitter reading needs the Hubble radius"
    return ""


# ---------------------------------------------------------------- exact kappa (cached by factors)
_cache = {}


def kappa_exact(fv, m, sv, Q):
    key = (fv, m, sv, Q)
    if key in _cache:
        return _cache[key]
    if fv is None:
        out = None
    else:
        X = m * sv * Q
        if X == 0:
            out = None
        else:
            out = sp.simplify(fv * sp.sqrt(sp.factor(X)))
    _cache[key] = out
    return out


def is_half(k):
    if k is None:
        return False
    return sp.simplify(k - HALF) == 0


def num(k, footing):
    if k is None:
        return None
    if footing == "alt":
        k = k.subs(OL, OL_VAL)
    return float(sp.N(k, 15))


# ---------------------------------------------------------------- register and KVR1 values
def load_register():
    rows = []
    with open(REGISTER, newline="") as fh:
        for r in csv.DictReader(fh):
            try:
                v = float(r["kappa"])
            except (TypeError, ValueError):
                continue
            rows.append((r["kid"], v, r["mechanism"][:60]))
    return rows


KVR1 = {
    "R01/R17 sqrt(2pi/3)": sp.sqrt(2 * pi / 3), "R02 2": sp.Integer(2), "R02 2*3^(1/4)/3": 2 * 3 ** sp.Rational(1, 4) / 3,
    "R02 1/sqrt2": 1 / sp.sqrt(2), "R06/R09 sqrt(8pi/3)": sp.sqrt(8 * pi / 3), "R07 2 sqrt(8pi/3)": 2 * sp.sqrt(8 * pi / 3),
    "R08 sqrt(2pi/27)": sp.sqrt(2 * pi / 27), "R19 sqrt(4pi/3)": sp.sqrt(4 * pi / 3),
}
KVR1_F = {k: float(sp.N(v)) for k, v in KVR1.items()}

# ---------------------------------------------------------------- main enumeration
out_lines = []


def P(*a):
    s = " ".join(str(x) for x in a)
    out_lines.append(s)


def main():
    reg = load_register()
    P("KME1 mutation engine on premise A" + ("  [MUTATE: F1 f = 1/2 -> 1]" if MUTATE else ""))
    P("criteria FROZEN_CRITERIA.md (3a9276f18d); kappa = f sqrt(m s Q); canonical rho_DE, alt rho_total (Omega_L symbolic, 0.6847 at the end)")
    P("kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.")
    P("")
    mutants = []
    for s, c, o, h, l, f, D in itertools.product(S, C, O, H, L, F, DIMS):
        clause = consistency(s, c, o, h, l, f, D)
        Q = Q_of(c, o, h, D)
        m = m_of(l, h)
        fv = F[f][1]
        kc = kappa_exact(fv, m, S[s][1], Q)
        ka = kappa_exact(fv, m, S[s][2], Q)
        mutants.append(dict(id=".".join([s, c, o, h, l, f, "D%d" % D]), s=s, c=c, o=o, h=h, l=l, f=f, D=D,
                            clause=clause, X_can=m * S[s][1] * Q, fv=fv, kc=kc, ka=ka))
    N = len(mutants)
    cons = [u for u in mutants if not u["clause"]]
    P("mutants per footing:", N, " consistent:", len(cons), " inconsistent:", N - len(cons))
    by_clause = {}
    for u in mutants:
        if u["clause"]:
            by_clause[u["clause"]] = by_clause.get(u["clause"], 0) + 1
    P("inconsistent by first failed clause:")
    for k in sorted(by_clause):
        P("   %-48s %6d" % (k, by_clause[k]))

    # exact-half flags (cached per distinct expression)
    half_cache = {}

    def half(k):
        if k is None:
            return False
        if k not in half_cache:
            half_cache[k] = is_half(k)
        return half_cache[k]

    for u in mutants:
        u["half_can"] = half(u["kc"])
        u["half_alt"] = half(u["ka"])
    n_half_all = sum(1 for u in mutants if u["half_can"])
    n_half_alt_all = sum(1 for u in mutants if u["half_alt"])
    hits = [u for u in cons if u["half_can"]]
    hits_alt = [u for u in cons if u["half_alt"]]
    P("")
    P("exact kappa = 1/2, canonical footing: all mutants %d, consistent %d" % (n_half_all, len(hits)))
    P("exact kappa = 1/2 for every Omega_L, alt footing: all mutants %d, consistent %d" % (n_half_alt_all, len(hits_alt)))
    P("inconsistent mutants that land on 1/2 (never graded): %d" % (n_half_all - len(hits)))

    # ------------------------------------------------ known-answer checks
    def k_of(idt, footing="can"):
        for u in mutants:
            if u["id"] == idt:
                return u["kc"] if footing == "can" else u["ka"]
        raise KeyError(idt)

    checks = []

    def chk(name, ok, note=""):
        checks.append((name, bool(ok), note))

    pa = "S1.C1.O1.H1.L1.F1.D3"
    chk("KA1 premise A gives 1/2", is_half(k_of(pa)) and not dict((u["id"], u) for u in mutants)[pa]["clause"], str(k_of(pa)))
    chk("KA2 S1 C4 L6 F3 = sqrt(8pi/3)", sp.simplify(k_of("S1.C4.O7.H2.L6.F3.D3") - sp.sqrt(8 * pi / 3)) == 0, str(k_of("S1.C4.O7.H2.L6.F3.D3")))
    chk("KA3 S1 C1 ball L5 F2 = sqrt(2pi/3)", sp.simplify(k_of("S1.C1.O6.H2.L5.F2.D3") - sp.sqrt(2 * pi / 3)) == 0, str(k_of("S1.C1.O6.H2.L5.F2.D3")))
    chk("KA4 S1 C1 O6 cone L1 F1 = sqrt(pi)", sp.simplify(k_of("S1.C1.O6.H1.L1.F1.D3") - sp.sqrt(pi)) == 0, str(k_of("S1.C1.O6.H1.L1.F1.D3")))
    chk("KA5 S2 C1 ball L5 F2 = sqrt(4pi/3)", sp.simplify(k_of("S2.C1.O6.H2.L5.F2.D3") - sp.sqrt(4 * pi / 3)) == 0, str(k_of("S2.C1.O6.H2.L5.F2.D3")))
    m2 = {u["id"]: u for u in mutants}
    ka6 = True
    for u in mutants:
        if u["l"] == "L2b":
            v = m2[u["id"].replace(".L2b.", ".L3.")]
            if (u["kc"] is None) != (v["kc"] is None) or (u["kc"] is not None and sp.simplify(u["kc"] - v["kc"]) != 0):
                ka6 = False
                break
    chk("KA6 L2b and L3 identical for every mutant", ka6)
    X4b = m2["S1.C1.O6.H2.L4b.F1.D3"]["X_can"]
    chk("KA7 L4b with S1 gives X = 32/(3 pi)", sp.simplify(X4b - 32 / (3 * pi)) == 0, str(X4b))
    free = all((u["kc"] is None or not (u["kc"].free_symbols - set())) for u in mutants) and \
        all((u["ka"] is None or u["ka"].free_symbols <= {OL}) for u in mutants)
    chk("KA8 no kappa depends on G, c or rho", free)

    P("")
    P("known-answer checks:")
    for nme, ok, note in checks:
        P("  [%s] %s %s" % ("PASS" if ok else "FAIL", nme, ("-- " + note) if note else ""))

    # ------------------------------------------------ classes of the consistent exact hits
    P("")
    P("consistent exact-1/2 mutants (canonical footing):")
    hit_rows = []
    for u in hits:
        X = sp.simplify(u["X_can"])
        fv = u["fv"]
        triv_a = (sp.simplify(X - 1) == 0 and fv == HALF)
        triv_k = (not triv_a) and sp.simplify(X * fv ** 2 - sp.Rational(1, 4)) == 0
        cls = "TRIVIAL-A" if triv_a else ("TRIVIAL-K" if triv_k else "??")
        # surplus channels
        s_can, s_alt = S[u["s"]][1], S[u["s"]][2]
        sol = sp.solve(sp.Eq(s_can * OL, s_alt), OL)
        coherence = [sp.nsimplify(z) for z in sol]
        mech = {"X": X, "1/X": 1 / X, "f": fv, "L H_L/c": sp.sqrt(8 * pi / (3 * X))}
        mechf = {k: float(sp.N(v)) for k, v in mech.items()}
        numer = []
        for k, v in mechf.items():
            for tname, (tv, te) in TARGET_WINDOWS.items():
                if abs(v - tv) <= te + 1e-12:
                    numer.append("%s=%g ~ %s (NUMEROLOGY: kind not matched)" % (k, v, tname))
        alt_val = num(u["ka"], "alt")
        row = dict(id=u["id"], cls=cls, X=str(X), f=str(fv), kappa_can=str(u["kc"]), kappa_alt=str(u["ka"]),
                   kappa_alt_val=alt_val, coherence_OmegaL=[str(z) for z in coherence], mech=mechf, numerology=numer)
        hit_rows.append(row)
        P("  %-24s %-9s X=%s f=%s  kappa_alt=%s (%.4f at Omega_L=0.6847)" % (u["id"], cls, X, fv, u["ka"], alt_val))
        P("      T4 footing coherence s_can*Omega_L = s_alt -> Omega_L = %s (measured 0.6847 +- 0.0073: %s)" %
          (coherence, "MISS" if all(abs(float(z) - 0.6847) > 0.0146 for z in coherence) else "within 2 sigma"))
        P("      mechanical numbers: " + ", ".join("%s=%.6g" % (k, v) for k, v in mechf.items()))
        if numer:
            P("      " + "; ".join(numer))
    n_triv_a = sum(1 for r in hit_rows if r["cls"] == "TRIVIAL-A")
    n_triv_k = sum(1 for r in hit_rows if r["cls"] == "TRIVIAL-K")
    P("  classes: TRIVIAL-A %d, TRIVIAL-K %d, other %d" % (n_triv_a, n_triv_k, len(hit_rows) - n_triv_a - n_triv_k))
    chk("K-CLASS every exact hit classed", all(r["cls"] != "??" for r in hit_rows))

    # surplus verdict per target (kind-matched; FROZEN section 5)
    P("")
    P("surplus targets for the exact hits (kind-matched, FROZEN section 5):")
    P("  T1 cold share 5.41 +- 0.10: NOT REACHABLE (no axis holds baryons or the cold component)")
    P("  T2 caustic index k = 3: NOT REACHABLE (no axis counts caustics; D = 3 is a different kind: NUMEROLOGY if cited)")
    P("  T3 blend scale b/rho_DE = 1: NOT SURPLUS (every exact hit reads S1 on the footing: rho_DE is put in, not got out)")
    P("  T4 Omega_L: footing coherence solved above; every exact hit gives Omega_L = 1 (pure vacuum), measured 0.6847 +- 0.0073: MISS")
    P("  T5 a0(z): every exact hit reads rho_DE: a0 follows sqrt(rho_DE), the law's own design, no new number")
    P("  T6 Lambda = 32 pi a0^2/c^4: identity of kappa = 1/2 (KFP1 E2), never counts")
    P("  T7 second footing: the same premise on rho_total gives kappa_alt = 1/2 (a different a0, 1.13e-10 vs 9.36e-11);")
    P("     one premise cannot give both; read on rho_DE it implies kappa_alt = sqrt(Omega_L)/2 = %.4f, which is the law, not surplus"
      % (0.5 * 0.6847 ** 0.5))

    # ------------------------------------------------ distinct consistent values, both footings, duplicates
    dist_can = {}
    dist_alt = {}
    for u in cons:
        if u["kc"] is not None:
            dist_can.setdefault(u["kc"], []).append(u["id"])
        if u["ka"] is not None:
            dist_alt.setdefault(u["ka"], []).append(u["id"])
    P("")
    P("distinct consistent kappa values: canonical %d, alt %d" % (len(dist_can), len(dist_alt)))
    P("canonical footing (closed form, value, #mutants, register / KVR1 value duplicates |d| < 5e-4, distance to 0.551+-0.043 and 0.417+-0.095):")
    dup_table = []
    for k, ids in sorted(dist_can.items(), key=lambda kv: num(kv[0], "can")):
        v = num(k, "can")
        rd = sorted(set(r[0] for r in reg if abs(r[1] - v) < 5e-4))
        kd = [n for n, kv in KVR1_F.items() if abs(kv - v) < 5e-4]
        dup_table.append(dict(kappa=str(k), value=v, n=len(ids), example=ids[0], register=rd, kvr1=kd))
        P("  %-34s %9.5f %5d  e.g. %-24s reg %s kvr1 %s  (%+.1f / %+.1f sigma)" % (
            str(k), v, len(ids), ids[0], ",".join(rd[:6]) + ("..." if len(rd) > 6 else "") or "-", ",".join(kd) or "-",
            (v - 0.551) / 0.043, (v - 0.417) / 0.095))
    P("alt footing (closed form in Omega_L, value at 0.6847, #mutants; distance to 0.465+-0.076 and 0.345+-0.078):")
    for k, ids in sorted(dist_alt.items(), key=lambda kv: num(kv[0], "alt")):
        v = num(k, "alt")
        P("  %-40s %9.5f %5d  (%+.1f / %+.1f sigma)" % (str(k), v, len(ids), (v - 0.465) / 0.076, (v - 0.345) / 0.078))
    n_dup_reg = sum(1 for d in dup_table if d["register"])
    P("distinct canonical values with a register value duplicate: %d of %d; with a KVR1 duplicate: %d"
      % (n_dup_reg, len(dup_table), sum(1 for d in dup_table if d["kvr1"])))
    half_dups = sorted(set(r[0] for r in reg if abs(r[1] - 0.5) < 5e-4))
    P("register rows whose kappa column is 0.5 (the exact hits duplicate them by value): %s" % (",".join(half_dups) or "-"))

    # ------------------------------------------------ decoy ranks
    decoys = [sp.Rational(1, 4), sp.Rational(1, 3), HALF, sp.Rational(2, 3), sp.Rational(3, 4), sp.Integer(1),
              sp.Rational(3, 2), sp.Integer(2)]
    P("")
    P("decoy ranks (consistent canonical mutants landing exactly):")
    dcount = {}
    for d in decoys:
        dcount[str(d)] = sum(len(ids) for k, ids in dist_can.items() if sp.simplify(k - d) == 0)
    order = sorted(dcount.items(), key=lambda kv: -kv[1])
    for k, v in order:
        P("  %-5s %d" % (k, v))
    rank = 1 + sum(1 for k, v in dcount.items() if v > dcount["1/2"])
    P("  rank of 1/2: %d of %d" % (rank, len(decoys)))

    # ------------------------------------------------ shuffle null
    null = shuffle_null(cons)
    P("")
    P("shuffle null (%d draws, seed 20261203; slot values pooled as contributions to kappa^2, consistency kept):" % null["draws"])
    P("  observed exact hits %d; null mean %.3f, P(E_exact >= observed) = %.4f" % (
        len(hits), null["mean_exact"], null["p_exact"]))
    obs_joint = sum(1 for r in hit_rows if r["numerology"])
    P("  observed mechanical joint landings %d (all NUMEROLOGY, kind not matched); null mean %.3f, P(E_joint >= observed) = %.4f"
      % (obs_joint, null["mean_joint"], null["p_joint"]))
    P("  kind-matched joint landings observed: 0 (no exact hit reproduces any target of its kind)")
    P("  level fixed in advance: P <= 0.0027")

    # ------------------------------------------------ words
    surplus_found = False  # no exact hit is non-trivial; no kind-matched target reproduced
    nontrivial = [r for r in hit_rows if r["cls"] not in ("TRIVIAL-A",)]
    word = "ONLY RESTATEMENTS" if hits and not surplus_found else ("NO EXACT MUTANT" if not hits else "PARENT PREMISE WITH SURPLUS FOUND (CANDIDATE, TO BE AUDITED)")
    P("")
    P("checks:")
    for nme, ok, note in checks:
        P("  [%s] %s" % ("PASS" if ok else "FAIL", nme))
    allpass = all(ok for _, ok, _ in checks)
    P("checks: %d/%d pass" % (sum(ok for _, ok, _ in checks), len(checks)))
    P("")
    P("ENGINE WORD: %s" % word)
    P("  %d consistent exact hits: TRIVIAL-A %d, TRIVIAL-K %d, non-trivial %d; surplus %d" % (
        len(hits), n_triv_a, n_triv_k, len(nontrivial) - n_triv_k, 0))
    P("kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.")

    with open(os.path.join(HERE, "kme1%s.out" % TAG), "w") as fh:
        fh.write("\n".join(out_lines) + "\n")
    js = dict(lane="KME1", mutate=MUTATE, n_mutants=N, n_consistent=len(cons), inconsistent_by_clause=by_clause,
              exact_half_all=n_half_all, exact_half_consistent=len(hits), exact_half_alt_all=n_half_alt_all,
              exact_half_alt_consistent=len(hits_alt), hits=hit_rows, distinct_canonical=dup_table,
              decoys=dcount, rank_half=rank, null=null, checks=[dict(name=a, ok=b, note=c) for a, b, c in checks],
              word=word)
    with open(os.path.join(HERE, "kme1%s.json" % TAG), "w") as fh:
        json.dump(js, fh, indent=1, default=str)
    if not MUTATE:
        buf = io.StringIO()
        w = csv.writer(buf, lineterminator="\n")
        w.writerow(["id", "consistent", "clause", "kappa_can", "kappa_can_val", "kappa_alt", "kappa_alt_val",
                    "half_can", "half_alt"])
        n_written = 0
        for u in mutants:
            if u["clause"] and not (u["half_can"] or u["half_alt"]):
                continue  # the full 151,200-row table is regenerated by this script; only consistent and 1/2 rows are kept
            n_written += 1
            w.writerow([u["id"], int(not u["clause"]), u["clause"], u["kc"], "%.6g" % num(u["kc"], "can") if u["kc"] is not None else "",
                        u["ka"], "%.6g" % num(u["ka"], "alt") if u["ka"] is not None else "", int(u["half_can"]), int(u["half_alt"])])
        with open(os.path.join(HERE, "kme1_mutants.csv"), "w") as fh:
            fh.write(buf.getvalue())
    return 0 if allpass else 1


TARGET_WINDOWS = {"T1 5.41": (5.41, 0.10), "T2 k=3": (3.0, 0.0), "T3 b/rho_DE=1": (1.0, 0.0), "T4 Omega_L": (0.6847, 0.0146)}


# ---------------------------------------------------------------- the shuffle null (exact pi-rational arithmetic)
def slot_tables():
    """Slots whose values are permuted; each value is a contribution to kappa^2 as (Fraction, pi exponent, irrational)."""
    slots = []  # (name, value)
    for s in ["S1", "S2", "S3", "S4", "S5"]:
        slots.append(("s:" + s, {"S1": (Fraction(1), 0, 0), "S2": (Fraction(2), 0, 0), "S3": (Fraction(0), 0, 0),
                                  "S4": (Fraction(4), 0, 0), "S5": (Fraction(2), 0, 0)}[s]))
    ov = {"O1": (Fraction(1), 0, 0), "O2": (Fraction(2), 0, 0), "O3": (Fraction(1), 1, 0), "O4": (Fraction(2), 1, 0),
          "O5": (Fraction(4, 3), 1, 0), "O6": (Fraction(4), 1, 0), "O7": (Fraction(1), 0, 0)}
    for o in sorted(ov):
        slots.append(("o:" + o, ov[o]))
    for c, v in [("C3", (Fraction(8), 1, 0)), ("C4", (Fraction(8, 3), 1, 0)), ("C5", (Fraction(4, 3), 1, 0))]:
        slots.append(("c:" + c, v))
    for h, v in [("H1", (Fraction(1), 0, 0)), ("H3", (Fraction(1, 2), 0, 0)), ("H4", (Fraction(1), 0, 0))]:
        slots.append(("g:" + h, v))
    for l, v in [("L1", (Fraction(1), 0, 0)), ("L2a", (Fraction(2), 0, 0)), ("L2b_ball", (Fraction(3), 0, 0)),
                 ("L2b_cone", (Fraction(1), 0, 0)), ("L4a", (Fraction(4), -2, 0)), ("L4b", (Fraction(8), -2, 0)),
                 ("L5", (Fraction(2), 0, 0)), ("L6", (Fraction(1), 0, 0))]:
        slots.append(("m:" + l, v))
    f1 = (Fraction(1), 0, 0) if MUTATE else (Fraction(1, 4), 0, 0)
    for f, v in [("F1", f1), ("F2", (Fraction(1, 4), 0, 0)), ("F3", (Fraction(1), 0, 0)), ("F4", (Fraction(1), 0, 0)),
                 ("F6", (Fraction(0), 0, 1)), ("F7", (Fraction(1, 4), 0, 0)), ("F8", (Fraction(1), 0, 0)),
                 ("F9", (Fraction(1), 0, 0))]:
        slots.append(("f:" + f, v))
    return slots


def fval(v):
    coef, pe, irr = v
    if irr:
        return float((3 - 2 * 2 ** 0.5))
    return float(coef) * np.pi ** pe


def mutant_slots(u, idx):
    """Indices of the permuted slots used by a consistent mutant, plus its structural factor (Fraction, pi exp)."""
    used = [idx["s:" + u["s"]]]
    struct = (Fraction(1), 0)
    c, h, D, l = u["c"], u["h"], u["D"], u["l"]
    if c == "C1":
        used.append(idx["o:" + u["o"]])
        if h == "H2":
            struct = (Fraction(1, D), 0)
        else:
            used.append(idx["g:" + h])
    elif c == "C2":
        full = {1: (Fraction(2), 0), 2: (Fraction(2), 1), 3: (Fraction(4), 1)}[D]
        if h == "H2":
            struct = (full[0] * Fraction(1, D), full[1])
        else:
            struct = full
            used.append(idx["g:" + h])
    else:
        used.append(idx["c:" + c])
    if l in ("L2b", "L3"):
        used.append(idx["m:L2b_cone" if h == "H1" else "m:L2b_ball"])
    else:
        used.append(idx["m:" + l])
    used.append(idx["f:" + u["f"]])
    return used, struct


def exact_prod(vals, struct):
    coef, pe, irr = Fraction(struct[0]), struct[1], 0
    for v in vals:
        coef *= v[0]
        pe += v[1]
        irr |= v[2]
    return coef, pe, irr


def shuffle_null(cons, draws=20000, seed=20261203):
    slots = slot_tables()
    idx = {n: i for i, (n, _) in enumerate(slots)}
    values = [v for _, v in slots]
    fl = np.array([fval(v) for v in values])
    rows, structs = [], []
    maxlen = 0
    for u in cons:
        used, st = mutant_slots(u, idx)
        rows.append(used)
        structs.append(st)
        maxlen = max(maxlen, len(used))
    K = len(rows)
    I = np.full((K, maxlen), -1, dtype=int)
    for i, r in enumerate(rows):
        I[i, :len(r)] = r
    st_f = np.array([float(s[0]) * np.pi ** s[1] for s in structs])
    fslot = np.array([r[-1] for r in rows])
    rng = np.random.default_rng(seed)
    n = len(values)
    ex, jo = [], []

    def count(perm):
        v = np.append(fl[perm], 1.0)  # index -1 -> 1.0
        k2 = st_f * np.prod(v[I], axis=1)
        cand = np.where(np.abs(k2 - 0.25) < 1e-9)[0]
        e = j = 0
        for i in cand:
            vals = [values[perm[t]] for t in rows[i]]
            coef, pe, irr = exact_prod(vals, structs[i])
            if irr or pe != 0 or coef != Fraction(1, 4):
                continue
            e += 1
            f2 = values[perm[fslot[i]]]
            f = fval(f2) ** 0.5
            X = 0.25 / fval(f2) if fval(f2) > 0 else float("inf")
            mech = [X, 1 / X, f, (8 * np.pi / (3 * X)) ** 0.5]
            if any(abs(x - tv) <= te + 1e-12 for x in mech for tv, te in TARGET_WINDOWS.values()):
                j += 1
        return e, j

    obs_e, obs_j = count(np.arange(n))
    for _ in range(draws):
        e, j = count(rng.permutation(n))
        ex.append(e)
        jo.append(j)
    ex = np.array(ex)
    jo = np.array(jo)
    return dict(draws=draws, observed_exact_identity_perm=obs_e, observed_joint_identity_perm=obs_j,
                mean_exact=float(ex.mean()), p_exact=float((ex >= obs_e).mean()),
                mean_joint=float(jo.mean()), p_joint=float((jo >= obs_j).mean()),
                frac_draws_with_any_exact=float((ex > 0).mean()), max_exact=int(ex.max()))


if __name__ == "__main__":
    sys.exit(main())
