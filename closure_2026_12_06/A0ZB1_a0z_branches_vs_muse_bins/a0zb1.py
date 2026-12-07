"""A0ZB1: a0(z) branches vs Alcock's four digitised MUSE-DARK bins. Criteria: A0ZB1_CRITERIA.md."""
import json, math
from scipy.stats import chi2 as CH
C = 299792458.0; G = 6.67430e-11; H0 = 67.4e3 / 3.0856775814913673e22; OL = 0.6847; OM = 1 - OL
W0, WA = -0.752, -0.86
rc = 3 * H0**2 / (8 * math.pi * G)
A_CAN = 0.5 * C * math.sqrt(G * OL * rc) * 1e10; A_ALT = 0.5 * C * math.sqrt(G * rc) * 1e10
Z = [0.503, 0.825, 1.047, 1.276]; A = [1.990, 2.200, 2.571, 2.710]
BAR = [(0.085 + 0.086) / 2, 0.105, (0.114 + 0.110) / 2, (0.134 + 0.138) / 2]
E = lambda z: math.sqrt(OM * (1 + z)**3 + OL)
def rde(z):
    a = 1 / (1 + z); return (1 + z)**(3 * (1 + W0 + WA)) * math.exp(-3 * WA * (1 - a))
BR = {"F_can": lambda z: A_CAN, "F_alt": lambda z: A_ALT,
      "D_can": lambda z: A_CAN * math.sqrt(rde(z)), "D_alt": lambda z: A_ALT * math.sqrt(rde(z)),
      "C": lambda z: A_ALT * E(z)}
SHAPE = ["F_can", "D_can", "C"]  # amplitude free: footing drops out
def word(p): return "CONSISTENT" if p >= 0.05 else ("DISFAVOURED" if p >= 0.0027 else "EXCLUDED AT FACE VALUE")
def t1(f, a, s): c = sum(((ai - f(z)) / si)**2 for z, ai, si in zip(Z, a, s)); return c, CH.sf(c, 4)
def t2(f, a, s):
    w = [f(z)**2 / si**2 for z, si in zip(Z, s)]; k = sum(ai * f(z) / si**2 for z, ai, si in zip(Z, a, s)) / sum(w)
    c = sum(((ai - k * f(z)) / si)**2 for z, ai, si in zip(Z, a, s)); return c, CH.sf(c, 3), k
def grade(a, s):
    out = {"T1": {}, "T2": {}, "T3": {}}
    for n, f in BR.items():
        c, p = t1(f, a, s); out["T1"][n] = dict(chi2=round(c, 2), p=float(f"{p:.3g}"), word=word(p))
        out["T3"][n] = round(sum(math.log10(ai / f(z)) for z, ai in zip(Z, a)) / 4, 3)
    for n in SHAPE:
        c, p, k = t2(BR[n], a, s); out["T2"][n] = dict(chi2=round(c, 2), p=float(f"{p:.3g}"), amp=round(k, 3), word=word(p))
    r = sorted(SHAPE, key=lambda n: out["T2"][n]["chi2"]); d = out["T2"][r[1]]["chi2"] - out["T2"][r[0]]["chi2"]
    out["T2_rank"] = dict(best=r[0], dchi2_next=round(d, 2), word="PREFERRED" if d >= 4 else "NOT SEPARATED")
    return out
res = {"constants": dict(a0_can=round(A_CAN, 4), a0_alt=round(A_ALT, 4))}
s68 = BAR; s95 = [b / 1.96 for b in BAR]
ctl = grade([BR["C"](z) for z in Z], s68)
ok = ctl["T1"]["C"]["word"] == "CONSISTENT" and ctl["T2"]["C"]["word"] == "CONSISTENT" and ctl["T2"]["F_can"]["word"] == "EXCLUDED AT FACE VALUE"
res["control"] = dict(passed=ok, C_T1=ctl["T1"]["C"], C_T2=ctl["T2"]["C"], F_T2=ctl["T2"]["F_can"])
if ok:
    res["c68"] = grade(A, s68); res["c95"] = grade(A, s95)
else:
    res["verdict"] = "GRADER FAILED"
res["standing_grade"] = "Record (A0Z_MUSE_DARK_III_CONFRONTATION.md, 2026-06-05): MUSE-DARK III NON-DIAGNOSTIC (method-localised; LCDM sims show the same apparent rise). Face-value read only."
res["mass_shift_quoted_dex"] = [0.20, 0.45]
print(json.dumps(res, indent=1))
