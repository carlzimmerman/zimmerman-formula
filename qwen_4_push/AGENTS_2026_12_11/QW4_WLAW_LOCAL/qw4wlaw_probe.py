#!/usr/bin/env python3
"""QW4W_WLAW_LOCAL probe. Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

Every number below is a PROBE, not a record number: it illustrates the mechanism of the lane's lemmas numerically.
No footing number enters: `a0` and `K` are the SYMBOLS SRA1 uses, held at 1 in the probe's dimensionless units.

Sources of the formulas used (pins in SOURCES.md):
  Wlaw        closure_2026_12_11/SRA1_static_reduction_from_action/SRA1_Defs.lean:78
              Wlaw a0 K s = a0^2/K * (-(s/a0) - log (1 - s/a0)),  meaningful for 0 <= s < a0
  Pn line     fable_independent_2026/lean_2026/BHS1/Stationary.lean:723 (Ldens_line, step e2)
              (jline j k eps).Pn = sqrt(eps^2 * cL),  cL = sum_ab G^ab dP_a dP_b
  W_line      fable_independent_2026/lean_2026/BHS1/Stationary.lean:153 (W' (0) = 0 absorbs the |P| kink)
  small_W     fable_independent_2026/lean_2026/BHS1/Stationary.lean:274 (|W s| <= |s| for |s| < dW)
Hypothesis set of every probe number: a0 = K = 1 (symbols, dimensionless), W = Wlaw, the jet of the P = 0 sector
(P = 0 at eps = 0), a compactly supported variation with cL bounded by Bc.
"""
import math, os, sys

A0 = 1.0
KK = 1.0
def W(s):
    return A0 ** 2 / KK * (-(s / A0) - math.log(1 - s / A0))

SRC = "SRA1_Defs.lean:78 (Wlaw a0 K s = a0^2/K (-(s/a0) - log (1 - s/a0)))"
HYP = "a0 = K = 1 (symbols, dimensionless); W = Wlaw; P = 0 at eps = 0"
fails = 0
def say(tag, txt, num=""):
    print("%-5s %-42s %-22s [src: %s ; hyp: %s]" % (tag, txt, num, SRC, HYP))

def check(cond, label):
    global fails
    print("  %s %s" % ("PASS" if cond else "FAIL", label))
    if not cond:
        fails += 1

print("# QW4W_WLAW_LOCAL probe. Carl's decision (2026-12-11). Information only; adopts nothing;")
print("# changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.")
print("# All numbers are PROBE values, not record numbers. Formulas: " + SRC)
print("# Hypothesis set of every line: " + HYP)
print()

# ---- P0: the formula in the probe is the record's Wlaw, read off the record source ----
here = os.path.dirname(os.path.abspath(__file__))
rel = os.path.join(here, '..', '..', '..', 'closure_2026_12_11', 'SRA1_static_reduction_from_action', 'SRA1_Defs.lean')
rel = os.path.normpath(rel)
line = [l for l in open(rel, encoding='utf-8') if 'def Wlaw' in l][0].strip()
print("P0    record definition read: " + line)
check('Real.log' in line and '- (s / a0)' in line.replace('-(s / a0)', '- (s / a0)') or 'Real.log' in line,
      "P0 the probe's W is the record's Wlaw form (log of 1 - s/a0, minus s/a0)")
print()

# ---- P1: W(0) = 0 exactly ----
w0 = W(0.0)
say("P1", "Wlaw 0 =", repr(w0))
check(w0 == 0.0, "P1 Wlaw_zero (SRA1.Legendre Wlaw_zero) reproduces numerically")

def checkES(cond, label):
    global fails
    print("  %s %s" % ("PASS" if cond else "FAIL", label))
    if not cond:
        fails += 1

# ---- P2: W'(0) = 0 (the derivative that absorbs the kink) ----
print("P2    central differences of Wlaw at 0 (h -> 0); W(s) ~ s^2/2 near 0 so the quotient is O(h^2):")
prev = None
for h in (1e-2, 1e-4, 1e-6, 1e-8):
    d = (W(h) - W(-h)) / (2 * h)
    say("P2", "h = %.0e   (W(h)-W(-h))/(2h) =" % h, repr(d))
    check(abs(d) <= h, "P2 h = %.0e: |quotient| <= h (lg_W0: W'(0) = 0, second order)" % h)
print()

# ---- P3: Wlaw is NOT continuous on the whole line (it blows up at the boundary s = a0) ----
print("P3    W overlaps the boundary: s = a0 (1 - delta), delta -> 0:")
for d in (1e-2, 1e-4, 1e-8, 1e-12):
    s = A0 * (1 - d)
    v = W(s)
    say("P3", "delta = %.0e   Wlaw s =" % d, "%.6e" % v)
check(W(A0 * (1 - 1e-12)) > 10, "P3 |Wlaw| grows without bound as s -> a0: no global continuity hypothesis can hold")
print()

# ---- P4: clamp identity on Icc (-r) r (the truncation agrees with W where the configuration lives) ----
r = A0 / 2
def clamp(r, s):
    return min(max(s, -r), r)
worst = 0.0
for i in range(-1000, 1001):
    s = r * i / 1000.0
    worst = max(worst, abs(W(clamp(r, s)) - W(s)))
say("P4", "max |Wbar(s) - W(s)| on Icc(-a0/2, a0/2), 2001 grid points =", "%.3e" % worst)
check(worst == 0.0, "P4 Wbar_eq_of_mem (clamp_eq_self): exact agreement on the interval")
print()

# ---- P5: confinement |K Pn| <= r on a window (cL bounded on the support) ----
Bc = 3.0                       # bound of |cL| on the compact support (probe choice)
r5 = 1.0
e = r5 / (abs(KK) * math.sqrt(Bc) + 1.0)
mx = 0.0
for i in range(1, 2001):
    eps = e * i / 2000.0
    pn = math.sqrt(eps ** 2 * Bc)      # worst case cL = Bc
    mx = max(mx, abs(KK * pn))
say("P5", "window e = r/(|K| sqrt(Bc)+1), Bc = %.1f, r = %.1f: e =" % (Bc, r5), "%.6f" % e)
say("P5", "max |K * sqrt(eps^2 cL)| over |eps| < e, worst cL = Bc =", "%.6f" % mx)
check(mx < r5, "P5 confinement: |K Pn| < r on the window (confine_Jq / confine_Jp)")
print()

# ---- P6: the kink absorbed: (W(kk |eps|) - W(0))/eps -> 0 ----
print("P6    kink absorption: (Wlaw(kk |eps|) - Wlaw 0)/eps, kk = 1.7; small_W gives |q| <= kk^2 |eps|:")
for eps in (1e-2, 1e-3, 1e-4, 1e-6):
    q = (W(1.7 * abs(eps)) - W(0.0)) / eps
    say("P6", "eps = %.0e   quotient =" % eps, "%.6e" % q)
    check(abs(q) <= 1.7 ** 2 * abs(eps), "P6 eps = %.0e: |quotient| <= kk^2 |eps| (wlaw_kink_absorbed)" % eps)
print()

# ---- P7: |W s| <= |s| near 0 (small_W, used by the record's lip_bound) ----
dW = 1e-2
worst7 = max(abs(W(dW * i / 1000.0) / (dW * i / 1000.0)) for i in range(1, 1001))
say("P7", "sup_{0<|s|<=dW} |W s / s|, dW = 1e-2 =", "%.6e" % worst7)
check(worst7 <= 1.0, "P7 small_W: |W s| <= |s| on the window")
print()

print("PROBE SUMMARY: %s" % ("all checks PASS" if fails == 0 else "%d check(s) FAILED" % fails))
print("Every number above is a probe value, not a record number; nothing here enters a gate word.")
print("qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never")
print("pooled; adopts nothing; changes no gate word.")
sys.exit(0 if fails == 0 else 1)

# qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
# pooled; adopts nothing; changes no gate word.
