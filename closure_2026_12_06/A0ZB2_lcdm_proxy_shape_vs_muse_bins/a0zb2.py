"""A0ZB2: shape of the four digitised MUSE-DARK bins vs the record's LCDM-native a0 proxy, flat, H(z). Criteria: A0ZB2_CRITERIA.md."""
import json, math, os, sys
from scipy.stats import chi2 as CH
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "sonnet55_push/puzzle_32pi/agents/Z1_causal_horizon_a0z"))
from zcommon import lcdm_native
OM = 1 - 0.6847
Z = [0.503, 0.825, 1.047, 1.276]; A = [1.990, 2.200, 2.571, 2.710]
BAR = [(0.085 + 0.086) / 2, 0.105, (0.114 + 0.110) / 2, (0.134 + 0.138) / 2]
G_MG = math.log(3) / math.log(3 / 1.1)
SH = {"FLAT": lambda z: 1.0, "H": lambda z: math.sqrt(OM * (1 + z)**3 + 1 - OM),
      "P": lambda z: lcdm_native(z), "MG_provisional": lambda z: (1 + z)**G_MG}
SENS = {"P_M1e11": lambda z: lcdm_native(z, M=1e11), "P_M1e13": lambda z: lcdm_native(z, M=1e13),
        "P_dlogc-0.1": lambda z: lcdm_native(z, dlogc=-0.1), "P_dlogc+0.1": lambda z: lcdm_native(z, dlogc=0.1)}
def word(p): return "CONSISTENT" if p >= 0.05 else ("DISFAVOURED" if p >= 0.0027 else "EXCLUDED AT FACE VALUE")
def t2(f, a, s):
    k = sum(ai * f(z) / si**2 for z, ai, si in zip(Z, a, s)) / sum(f(z)**2 / si**2 for z, si in zip(Z, s))
    c = sum(((ai - k * f(z)) / si)**2 for z, ai, si in zip(Z, a, s)); p = CH.sf(c, 3)
    return dict(chi2=round(c, 2), p=float(f"{p:.3g}"), amp=round(k, 3), word=word(p), rise=round(f(Z[-1]) / f(Z[0]), 3))
def grade(a, s, shapes): return {n: t2(f, a, s) for n, f in shapes.items()}
s68 = BAR; s95 = [b / 1.96 for b in BAR]
res = {"g_MG": round(G_MG, 4), "data_rise": round(A[-1] / A[0], 3)}
ctl = grade([SH["P"](z) * 2.0 for z in Z], s68, SH)
res["control"] = {"P_on_planted_P": ctl["P"], "FLAT_on_planted_P": ctl["FLAT"]}
if ctl["P"]["word"] != "CONSISTENT": res["H1"] = "GRADER FAILED"
elif ctl["FLAT"]["word"] == "CONSISTENT": res["H1"] = "LOW POWER (flat cannot be told from the proxy at these errors)"
res["c68"] = grade(A, s68, SH); res["c95"] = grade(A, s95, SH)
res["sensitivities_c68"] = grade(A, s68, SENS)
if "H1" not in res:
    w = res["c68"]["P"]["word"]
    res["H1"] = f"P under c68: {w} -> " + ("NON-DIAGNOSTIC grade SUPPORTED by the bins' shape" if w == "CONSISTENT"
             else "the grade's stated reason (an LCDM-shaped rise) is NOT SUPPORTED by the proxy; it rests on the simulation alone")
print(json.dumps(res, indent=1))
