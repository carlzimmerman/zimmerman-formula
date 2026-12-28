#!/usr/bin/env python3
"""HFA1: the tests T1 to T7 and the known answers of FROZEN_CRITERIA.md.
Usage: python3 -I hfa1.py            (the candidate)
       python3 -I hfa1.py sabotage   (a slope left in the potential: T1 must fail)
Units of 1/(4 pi G), c = 1, a0 = 1, but for T7 (SI). The helper's equation is solved by bisection at 40 digits, never by formula."""
import sys
import mpmath as mp
import sympy as sp

mp.mp.dps = 40
sab = len(sys.argv) > 1 and sys.argv[1] == "sabotage"
c1 = mp.mpf("0.99") if sab else mp.mpf(1)
a0 = mp.mpf(1)
pot = lambda e: a0**2 * (mp.sinh(e) - c1 * e)
dpot = lambda e: a0**2 * (2 * mp.sinh(e / 2)**2 + (1 - c1))          # cosh e - c1, without loss of digits
lag = lambda s, e: mp.exp(-e) * s**2 / 2 + pot(e)
slope = lambda s, e: -mp.exp(-e) * s**2 / 2 + dpot(e)

def bisect(f, lo, hi):
    flo = f(lo); assert flo * f(hi) < 0, "no change of sign"
    for _ in range(140):
        mid = (lo + hi) / 2; fm = f(mid)
        if fm == 0: return mid
        if (fm < 0) == (flo < 0): lo, flo = mid, fm
        else: hi = mid
    return (lo + hi) / 2

up = lambda s: bisect(lambda e: slope(s, e), mp.mpf(0), mp.mpf(60))          # the answer with eta > 0
down = lambda s: bisect(lambda e: slope(s, e), mp.mpf(-60), mp.mpf(0))       # the answer with eta < 0
weight = lambda s, root: mp.diff(lambda z: lag(z, root(z)), s, h=s * mp.mpf(10)**-12)   # slope of the Lagrangian in s
judged = True
def say(name, ok, text): print(f"{name}: {'ok' if ok else 'FAILS'} | {text}")

print("HFA1", "SABOTAGE: potential a0^2 (sinh eta - 0.99 eta)" if sab else "candidate: potential a0^2 (sinh eta - eta)")

# ---- known answers
k1 = abs(mp.diff(lambda z: lag(z, mp.mpf(0)) - pot(mp.mpf(0)), mp.mpf("0.37")) - mp.mpf("0.37"))   # potential taken away, eta = 0
x, n2 = sp.symbols("X eta", positive=True)
gi = sp.symbols("gtt grr gth gph")                    # the inverse metric's diagonal; gtt < 0
f, a = sp.symbols("f a0", positive=True)
Xg = -gi[0] * gi[1] * f**2 / 2                        # X = -F_mn F^mn / 4 = s^2/2
def stress(L, extra=()):                              # T^m_m = -2 g^mm dL/dg^mm + L, the helper held fixed
    return [sp.simplify((-2 * gi[i] * sp.diff(L, gi[i]) + L).subs(extra)) for i in range(4)]
s_ = sp.symbols("s", positive=True)
back = {gi[0]: -s_**2 / (gi[1] * f**2)}               # puts X = s^2/2
k3 = [sp.simplify(t.subs(back) - w) for t, w in zip(stress(Xg), [-s_**2 / 2, -s_**2 / 2, s_**2 / 2, s_**2 / 2])]
if not sab:
    k2 = abs(up(a0) - mp.log(2))
    say("known answer (i)  Maxwell's field, weight = push", k1 < mp.mpf(10)**-30, f"off by {mp.nstr(k1, 3)}")
    say("known answer (ii) root at s = a0 is ln 2", k2 < mp.mpf(10)**-12, f"off by {mp.nstr(k2, 3)}")
    say("known answer (iii) stress of Maxwell's field", all(v == 0 for v in k3), f"differences {k3}")
    judged = k1 < mp.mpf(10)**-30 and k2 < mp.mpf(10)**-12 and all(v == 0 for v in k3)

# ---- T1 the law
at1 = abs(weight(a0, up) / (a0 / 2) - 1)
if sab:
    weak = slope(mp.mpf("0.1"), mp.mpf(0)) > 0 and all(slope(mp.mpf("0.1"), mp.mpf(k) / 10) > 0 for k in range(-600, 601))
    print("SABOTAGE", "BITES" if at1 > mp.mpf(10)**-3 else "DOES NOT BITE", f"| T1 at s = a0: the weight is off by {mp.nstr(at1, 3)} of itself, line 1e-3"
          + (" | at s = 0.1 a0 the helper's equation has no answer at all" if weak else ""))
    sys.exit(0)
grid = [mp.mpf(10)**(mp.mpf(k) / 2) for k in range(-12, 7)]
worst = max(abs(weight(s, up) / (a0 * s / (a0 + s)) - 1) for s in grid)
t1 = worst <= mp.mpf(10)**-8
say("T1 the law", t1, f"weight against a0 s/(a0+s), s/a0 = 1e-6 to 1e3: worst difference {mp.nstr(worst, 3)} of itself; at s = a0 {mp.nstr(at1, 3)}")

# ---- T2 carried over: energy and stress with the helper against NCC1's `field`
Q = a * s_ / (a + s_)
Lpl = sp.integrate(a * x / (a + x), (x, 0, s_))                        # the integral of the weight
en = sp.simplify(s_ * Q - Lpl)
ncc1 = [-en, -en, Lpl, Lpl]                                            # energy, pulled along, pressed across twice (indices one up, one down)
Laux = sp.exp(-n2) * Xg + a**2 * (sp.sinh(n2) - n2)
onshell = {n2: sp.log(1 + s_ / a)}
with_helper = [sp.simplify(t.subs(back).subs(onshell).rewrite(sp.exp)) for t in stress(Laux)]
Lplain = Lpl.subs(s_, sp.sqrt(2 * Xg))
plain = [sp.simplify(t.subs(back)) for t in stress(Lplain)]
d1 = [sp.simplify(u - v) for u, v in zip(with_helper, ncc1)]; d2 = [sp.simplify(u - v) for u, v in zip(plain, ncc1)]
t2 = all(v == 0 for v in d1 + d2)
say("T2 carried over", t2, f"with the helper minus NCC1's field: {d1}; plain field of the same weight minus NCC1's: {d2}; Lagrangian on the law's answer: {sp.simplify(Lpl)}")

# ---- T3 the mirror answer at rest
gs = [mp.mpf(k) / 1000 for k in (1, 10, 100, 300, 500, 700, 900, 990, 999)]
rows = []
for g in gs:
    Qm = weight(g, down); rows.append((g, g - Qm, abs((g - Qm) / (-g**2 / (a0 - g)) - 1), Qm / (a0 * g / (a0 - g)) - 1))
t3 = all(r[1] < 0 for r in rows)
say("T3 mirror at rest", t3, "what ordinary matter must pull with, g - Q(g), for g/a0 = " + ", ".join(f"{mp.nstr(r[0], 3)}: {mp.nstr(r[1], 3)}" for r in rows)
    + f" | against -g^2/(a0-g): worst {mp.nstr(max(r[2] for r in rows), 3)}")
print("   T3 word:", "only the law's answer can rest round ordinary matter (everyday gravity)" if t3 else "TWO ANSWERS AT REST")

# ---- T4 energy at a given own pull D
enh = lambda D, e: mp.exp(e) * D**2 / 2 - pot(e)
esl = lambda D, e: mp.exp(e) * D**2 / 2 - dpot(e)
held = True
for D in (mp.mpf("0.1"), mp.mpf("0.5"), mp.mpf("0.9")):
    es = [mp.mpf(k) / 200 for k in range(-2400, 2401)]
    roots = [bisect(lambda e: esl(D, e), es[i], es[i + 1]) for i in range(len(es) - 1) if esl(D, es[i]) * esl(D, es[i + 1]) < 0]
    kinds = []
    for r in roots:
        bend = (enh(D, r + mp.mpf("1e-6")) - 2 * enh(D, r) + enh(D, r - mp.mpf("1e-6"))) / mp.mpf("1e-12")
        kinds.append((r, "least" if bend > 0 else "greatest", bend))
    law = [k for k in kinds if k[0] > 0]; mir = [k for k in kinds if k[0] < 0]
    held &= len(law) == 1 and law[0][1] == "least"
    far = enh(D, law[0][0] + 8) - enh(D, law[0][0])
    print(f"   T4 D/a0 = {mp.nstr(D, 2)}: {len(roots)} places where the energy is level | law's answer eta = {mp.nstr(law[0][0], 6)} (formula {mp.nstr(-mp.log(1 - D), 6)}): energy {law[0][1]}, bend {mp.nstr(law[0][2], 4)} (-a0 D = {mp.nstr(-D, 4)})"
          f" | mirror eta = {mp.nstr(mir[0][0], 6)}: energy {mir[0][1]}, bend {mp.nstr(mir[0][2], 4)} | 8 beyond the law's answer the energy is lower by {mp.nstr(-far, 4)}")
print("T4 energy: ran | " + "word: " + ("HELD BY ENERGY" if held else "NOT HELD BY ENERGY: the law's answer is where the energy is greatest; the helper must be forbidden to give way"))

# ---- T5 ripples
sp2 = lambda s, root: weight(s, root) / (s * mp.diff(lambda z: weight(z, root), s, h=s * mp.mpf(10)**-8))
r5 = [(s, sp2(s, up), 1 + s) for s in (mp.mpf("0.1"), mp.mpf(1), mp.mpf(10))]
r5m = [(s, sp2(s, down), 1 - s) for s in (mp.mpf("0.1"), mp.mpf("0.5"))]
t5 = all(v[1] > 1 for v in r5)
print("T5 ripples: ran | " + "speed^2 on the law's answer: " + ", ".join(f"s/a0 = {mp.nstr(v[0], 2)}: {mp.nstr(v[1], 8)} (1 + s/a0 = {mp.nstr(v[2], 8)})" for v in r5)
    + " | on the mirror: " + ", ".join(f"{mp.nstr(v[0], 2)}: {mp.nstr(v[1], 8)} (1 - s/a0 = {mp.nstr(v[2], 8)})" for v in r5m))
print("   T5 word:", "OUTRUNS LIGHT without a clock" if t5 else "does not outrun light")

# ---- T6 does the match still go in
print("   T6 (s - k Q)/s^2 at s/a0 = 1e-3, 1e-5, 1e-7; `Equal` asks for a limit 1/a0:")
t6 = True
for k in ("0.5", "0.9", "0.99", "1", "1.01", "2"):
    v = [(s - mp.mpf(k) * weight(s, up)) / s**2 for s in (mp.mpf("1e-3"), mp.mpf("1e-5"), mp.mpf("1e-7"))]
    settles = abs(v[2] - v[1]) < mp.mpf("1e-3")
    t6 &= settles == (k == "1")
    print(f"      k = {k}: " + ", ".join(mp.nstr(z, 6) for z in v) + (" | settles" if settles else " | grows like (1-k)/s: no limit"))
print("T6 the match: ran | " + "word: " + ("THE MATCH STILL GOES IN: only k = 1 has a limit" if t6 else "the match is not needed"))

# ---- T7 an ordinary derivative term, in SI
c, a0si, kpc = mp.mpf(299792458), mp.mpf("1.2e-10"), mp.mpf("3.0857e19")
t7 = True
for goa, rk in ((1, 10), (mp.mpf("0.1"), 30)):
    e = mp.log(1 + goa); r = rk * kpc
    ratio = (c**4 * (e / r)**2 / 2) / (a0si**2 * (mp.sinh(e) - e))       # (c^4 (grad eta)^2/(8 pi G)) / (a0^2 (sinh eta - eta)/(4 pi G))
    t7 &= ratio > 1
    print(f"   T7 g = {mp.nstr(goa, 2)} a0 at {rk} kpc: eta = {mp.nstr(e, 4)}, derivative term over potential = {mp.nstr(ratio, 3)}; c^2/(a0 r) = {mp.nstr(c**2 / (a0si * r), 3)}")
print("T7 derivative term: ran | " + "word: " + ("NO ORDINARY DERIVATIVE TERM: it would hold eta fixed across a galaxy" if t7 else "an ordinary derivative term is harmless"))

print("known answers:", "all met" if judged else "NOT ALL MET: NOT EVALUABLE")
if judged:
    price = [w for w, bad in (("NOT HELD BY ENERGY", not held), ("OUTRUNS LIGHT", t5), ("THE MATCH STILL GOES IN", t6), ("NO ORDINARY DERIVATIVE TERM", t7)) if bad]
    print("WORD:", ("THE LAW FROM A SMOOTH ACTION, AT A PRICE: " + "; ".join(price) + ("" if t3 else "; TWO ANSWERS AT REST")) if (t1 and t2) else "NOT FOUND")
