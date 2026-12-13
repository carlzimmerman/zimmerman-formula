"""QW4 HCK1 JUNCTION — Q1: exact root counting above eta = 1000 (FROZEN_CRITERIA.md section 3).

Graded sets: C1 (S* lead window, 930 points, eta in {100,1000,2000,3000,5000,10000}), C2 (16 binary-corner
states x eta in {1000,3000} x 4 s-corners), C3 (8 theta = 0 states x 4 corners at eta = 3000).
Methods: A certified isolation (Rouche), B exact Schur-Cohn (Mobius + strip certificate), C exact Routh-Hurwitz
cross-check where defined. M4 control on synthetic polynomials; M5 count-claim mutation.
Run: python3 qw4_counts.py [MUTATE]
"""
import sys, json, time
from fractions import Fraction as F
import sympy as sp
import numpy as np

from qw4_core import *
from qw4_pencil import build_symbols, Pencil

MUT = len(sys.argv) > 1 and sys.argv[1] == "MUTATE"
TAG = "_MUTATE" if MUT else ""
LOG = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)

T0 = time.time()
out = {"mutate": MUT, "lane": "QW4_HCK1_JUNCTION", "question": "Q1 exact root counting above eta=1000"}
SYM = build_symbols()
a, Hl, Ht, gam, P0, A0, Q0, th, sE, K, mL, er = [SYM[k] for k in ("a","Hl","Ht","gam","P0","A0","Q0","th","sE","K","mL","er")]
say("== build: the record's L2 (HCK1 A5 hck1_a5.py), sympy, seconds:", round(time.time()-T0, 1))

GRID = dict(a=[sp.Rational(1,2), sp.Rational(2)], Hl=[sp.Rational(1,2), sp.Rational(2)], Ht=[sp.Rational(1)],
            gam=[sp.Rational(1,2), sp.Rational(2)], P0=[sp.Rational(0), sp.Rational(7,10)],
            A0=[sp.Rational(0), sp.Rational(3,10)], Q0=[sp.Rational(4,5), sp.Rational(5,4)])
KEYS = ["a", "Hl", "Ht", "gam", "P0", "A0", "Q0"]

def state_par(vals, theta=1, e=sp.Rational(1,5), mLv=0):
    par = {SYM["sE"]: sp.Rational(1), SYM["K"]: sp.Rational(1), SYM["mL"]: sp.Rational(mLv),
           SYM["th"]: sp.Rational(theta), SYM["er"]: sp.Rational(e)}
    for k, v in zip(KEYS, vals): par[SYM[k]] = sp.Rational(v)
    return par

SSTAR = [sp.Rational(1,2), sp.Rational(2), sp.Rational(1), sp.Rational(2), sp.Rational(7,10),
         sp.Rational(0), sp.Rational(4,5)]

# ---------------------------------------------------------------- M4 control
say("== M4 control: the exact counter on synthetic polynomials of known count")
def poly_from_roots(roots):
    p = [ONE]
    for (re, im), mult in roots:
        f = [GR(-re, -im), ONE]
        for _ in range(mult): p = pmul(p, f)
    return p
cases = [
    ("p1 (deg 6, roots 1, -2, -3+-4i, -5 double)", [((1,0),1), ((-2,0),1), ((-3,4),1), ((-3,-4),1), ((-5,0),2)], 5, 0),
    ("p2 (deg 4, one +-2i pair)", [((1,0),1), ((-3,0),1), ((0,2),1), ((0,-2),1)], 1, 2),
    ("p3 (deg 5, -1 triple, 2 double)", [((-1,0),3), ((2,0),2)], 3, 0),
]
m4ok = True
for name, roots, eneg, eax in cases:
    p = poly_from_roots(roots)
    nA, okA, detA = count_method_A(p, 80)
    nB, eps, certB = count_left_halfplane_exact(p)
    Pn = real_norm_poly(p)
    rhp, degen = routh_rhp(Pn)
    nC = (len(Pn)-1) - rhp if not degen else None
    if eax == 0:
        ok = (nA == eneg) and (nB == eneg) and okA and certB and (nC == 2*eneg)
    else:
        ok = (nA == eneg) and (nB == eneg) and (detA["ambiguous"] == eax) and (not okA) and degen
    m4ok &= ok
    say(f"   {name}: A {nA} (cert {okA}, ambiguous {detA['ambiguous']}) B {nB} (cert {certB}) Routh-left {nC}"
        f" (degenerate {degen}); expect N_- {eneg}, axis {eax} ->", "CONTROL PASS" if ok else "CONTROL FAIL")
say("   M4", "PASS" if m4ok else "FAIL")
out["M4"] = dict(pass_=bool(m4ok))

# ---------------------------------------------------------------- C1
say("== C1: S* lead window (8x13 = 930 points), eta in {100,1000,2000,3000,5000,10000}")
RE = np.linspace(0.05, 1.0, 8); IM = np.linspace(-1.5, 1.5, 13)
def frac(x): return F(float(x)).limit_denominator(10**6)
C1 = {}
penS = Pencil(SYM, state_par(SSTAR, theta=1, e=sp.Rational(1,5)))
nd_S = 3
for etav in (100, 1000, 2000, 3000, 5000, 10000):
    t0 = time.time(); fails = []; n_not3 = 0; n_unc = 0; worst = None
    for re_ in RE:
        for im_ in IM:
            sh = (frac(re_), frac(im_))
            sv = (F(etav)*sh[0], F(etav)*sh[1])
            c = penS.counts(sv, (F(etav), F(0)))
            bad = (c["nB"] != nd_S) or (not c["certB"]) or (c["nA"] != nd_S) or (not c["okA"])
            if c["nB"] != nd_S: n_not3 += 1
            if not (c["certB"] and c["okA"]): n_unc += 1
            if bad and len(fails) < 8:
                fails.append(dict(sh=[float(sh[0]), float(sh[1])], **{k: c[k] for k in ("deg","nA","okA","nB","certB","nC","routh_degenerate")}))
    word = "EXACT COUNT PASS" if (not fails and n_not3 == 0 and n_unc == 0) else "EXACT COUNT FAIL"
    say(f"   eta {etav}: {930} points, nd = {nd_S}, nB != nd: {n_not3}, uncertified: {n_unc}, failures {len(fails)} -> {word}"
        f" [{round(time.time()-t0,1)} s]")
    if fails: say("      first failures:", fails[:3])
    C1[str(etav)] = dict(points=930, nd=nd_S, n_not3=n_not3, n_uncertified=n_unc, n_fail=len(fails),
                         word=word, first_failures=fails)
    if MUT:
        # M5: the planted claim "N_- = nd + 1" must be rejected
        claim = nd_S + 1
        rejected = all(c["nB"] != claim for c in [penS.counts((F(etav)*frac(0.5), F(etav)*frac(0.0)), (F(etav), F(0)))])
        C1[str(etav)]["M5_claim_rejected"] = bool(rejected)
        say(f"      M5 count-claim N_- = nd+1 = {claim}: rejected by exact methods: {rejected}")
out["C1"] = C1

# ---------------------------------------------------------------- C2 / C3
say("== C2: 16 binary-corner states, eta in {1000,3000}, 4 s-corners")
CORNERS = [(F(1,20), F(-3,2)), (F(1,20), F(3,2)), (F(1), F(-3,2)), (F(1), F(3,2))]
C2 = {}
import itertools
for vals in itertools.product(*[GRID[k] for k in KEYS]):
    par = state_par(list(vals), theta=1, e=sp.Rational(1,5))
    pen = Pencil(SYM, par)
    key = "_".join(str(v) for v in vals)
    for etav in (1000, 3000):
        recs = []
        for sh in CORNERS:
            c = pen.counts((F(etav)*sh[0], F(etav)*sh[1]), (F(etav), F(0)))
            recs.append(dict(sh=[str(sh[0]), str(sh[1])], nA=c["nA"], okA=c["okA"], nB=c["nB"], certB=c["certB"],
                             nC=c["nC"], routh_deg=c["routh_degenerate"], deg=c["deg"]))
        C2[f"{key}_eta{etav}"] = recs
badC2 = [k for k, v in C2.items() if any((r["nB"] != 3) or (not r["certB"]) or (r["nA"] != 3) or (not r["okA"]) for r in v)]
say(f"   states 16 x 2 eta x 4 points = 128; states with a failing point: {len(badC2)} ->",
    "C2 EXACT COUNT PASS" if not badC2 else "C2 EXACT COUNT FAIL")
for k in badC2[:4]:
    say("     failing:", k, [r for r in C2[k] if (r["nB"] != 3 or not r["certB"] or not r["okA"])][:1])
out["C2"] = dict(rows=C2, n_states_failing=len(badC2),
                 word=("C2 EXACT COUNT PASS" if not badC2 else "C2 EXACT COUNT FAIL"))

say("== C3: 8 theta = 0 corner states (a, H_l, gamma; P0 = A0 = 0), eta = 3000, 4 s-corners")
C3 = {}; badC3 = []
for vals in itertools.product(GRID["a"], GRID["Hl"], GRID["gam"]):
    base = [vals[0], vals[1], sp.Rational(1), vals[2], sp.Rational(0), sp.Rational(0), sp.Rational(4,5)]
    par = state_par(base, theta=0, e=sp.Rational(1,5))
    pen = Pencil(SYM, par)
    key = "_".join(str(v) for v in vals)
    recs = []
    for sh in CORNERS:
        c = pen.counts((F(3000)*sh[0], F(3000)*sh[1]), (F(3000), F(0)))
        recs.append(dict(sh=[str(sh[0]), str(sh[1])], nA=c["nA"], okA=c["okA"], nB=c["nB"], certB=c["certB"], deg=c["deg"]))
    C3[key] = recs
    if any((r["nB"] != 2) or (not r["certB"]) or (r["nA"] != 2) or (not r["okA"]) for r in recs): badC3.append(key)
say(f"   states 8 x 4 points = 32; nd = 2; states failing: {len(badC3)} ->",
    "C3 EXACT COUNT PASS" if not badC3 else "C3 EXACT COUNT FAIL")
for k in badC3[:4]: say("     failing:", k, C3[k][:2])
out["C3"] = dict(rows=C3, n_states_failing=len(badC3), word=("C3 EXACT COUNT PASS" if not badC3 else "C3 EXACT COUNT FAIL"))

out["seconds"] = time.time()-T0
json.dump(out, open(f"qw4_counts{TAG}.json", "w"), indent=1)
open(f"qw4_counts{TAG}.out", "w").write("\n".join(LOG) + "\n")
say("done", round(time.time()-T0, 1), "s")

# qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
