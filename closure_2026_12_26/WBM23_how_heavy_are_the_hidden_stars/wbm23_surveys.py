"""WBM23: companions at 3 to 100 au from the surveys, with their mass ratios and where each mass comes from. argv: cover (counts only, no mass is shown)
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, re, sys; sys.dont_write_bytecode = True
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
O = Path(__file__).resolve().parents[2] / "_external_data" / "wbm23"; T = lambda n: json.load(open(O / (n + ".json")))
num = lambda s: float(s) if re.match(r"^[+-]?\d*\.?\d+$", s or "") else np.nan
SPT = {"F": (1.6, 1.08), "G": (1.06, .90), "K": (.88, .59), "M": (.57, .08)}      # mass at subclass 0 and 9.5, main sequence (Pecaut & Mamajek 2013), straight line between; M stars by the table below
MS = np.array([[0, .57], [1, .50], [2, .44], [3, .37], [4, .23], [5, .162], [6, .102], [7, .090], [8, .085], [9, .079]])


def by_type(s):
    m = re.match(r"^\s*([FGKM])(\d\.?\d?)", s or "")
    if not m: return np.nan
    x = float(m[2]); return float(np.interp(x, *MS.T)) if m[1] == "M" else SPT[m[1]][0] + (SPT[m[1]][1] - SPT[m[1]][0]) * x / 9.5


def fg():
    """FG-67: size from the period and both masses"""
    R = []
    for r in T("fg_pairs"):
        m1, m2, lp = num(r["M1"]), num(r["M2"]), num(r["logP"])
        if np.isfinite(lp) and m1 > 0: R.append(dict(hip=r["HIP0"], L=r["L"], lp=lp, m1=m1, m2=m2, a=((10 ** lp / 365.25) ** 2 * (m1 + np.nan_to_num(m2))) ** (1 / 3), typ=r["Type"]))
    return R


def raghavan(lo=3, hi=100):
    F = defaultdict(list); [F[r["hip"]].append(r) for r in fg()]; M = {x["CompName"].strip(): x for x in T("rag_mass")}; S = {x["HIP"]: x for x in T("rag_stars")}; out, lost = [], []; hd = None
    for r in T("rag_pairs"):
        if r["St"] != "Y" or r["HIP"] == "0" or r["Comp"] in ("", "A"): continue
        P = num(r["Per"]) / {"y": 1, "d": 365.25, "h": 8766}.get(r["x_Per"], np.nan); L = num(r["Lsep"]); s = S.get(r["HIP"], {}); m1 = num(s.get("Mass")); src1 = "survey"
        c = r["Comp"].split(","); two = c[1] if len(c) == 2 else r["Comp"][-1]; one = c[0] if len(c) == 2 else r["Comp"][:-1]
        name = [k for k, v in M.items() if v["HIP"] == r["HIP"]]; mass = lambda l: next((num(M[k]["Mass"]) if num(M[k]["Mass"]) > 0 else by_type(M[k]["SpType"]) for k in name if k.split()[-1] == l), np.nan); kind = lambda l: next(("survey" if num(M[k]["Mass"]) > 0 else "type" for k in name if k.split()[-1] == l), None)
        if one.startswith("A"): m1 = m1 if m1 > 0 else by_type(s.get("SpT2")) if by_type(s.get("SpT2")) > 0 else by_type(s.get("SpT1"))
        else: m1 = mass(one)
        a = (P ** 2 * 1.4 * (m1 if m1 > 0 else 1)) ** (1 / 3) if P > 0 else L
        if not lo <= a < hi: continue
        lp = np.log10(np.sqrt(a ** 3 / 1.4) * 365.25); near = sorted(((abs(x["lp"] - lp), x["m2"] / x["m1"], x["m1"]) for x in F.get(r["HIP"], []) if x["m2"] > 0), key=lambda z: z[0]); m2, src = mass(two), kind(two); sub = [mass(k.split()[-1]) for k in name if len(k.split()[-1]) == 2 and k.split()[-1][0] == two]
        if len(two) == 1 and not m2 > 0 and len(sub) == 2: m2, src = sum(sub), "survey"
        if src == "survey" and m2 > 0 and m1 > 0: q = m2 / m1
        elif near and near[0][0] < (.35 if P > 0 else .7): q, m1, src = near[0][1], near[0][2], "FG-67"
        elif src == "type" and m2 > 0 and m1 > 0: q = m2 / m1
        else: lost.append((r["HIP"], r["Comp"], round(a, 1))); continue
        out.append(dict(q=min(q, 1 / q) if q > 0 else q, m1=m1 if q <= 1 else m1 * q, a=a, src=src, comp=r["Comp"], hip=r["HIP"]))
    return out, lost


def dwarfs(lo=3, hi=100):
    out = []
    for r in T("min_comp"):
        if r["Ep"] != "1": continue
        a, m1, m2 = num(r["aproj"]), num(r["Mprim"]), num(r["Msec"])
        twin = next((x for x in out if x["hip"] == r["HIP"] and len(x["comp"]) == 2 and len(r["m_HIP"]) == 2 and x["comp"][0] == r["m_HIP"][0] and x["comp"] != r["m_HIP"] and r["m_HIP"][0] != "A"), None)
        if twin and m2 > 0: twin["q"] = min(1, twin["q"] + m2 / twin["m1"]); continue       # the two halves of one companion
        if lo <= a < hi and m1 > 0 and m2 > 0: out.append(dict(q=min(m2 / m1, m1 / m2), m1=max(m1, m2), a=a, src="survey", comp=r["m_HIP"], hip=r["HIP"]))
    return out


if __name__ == "__main__" and sys.argv[1] == "cover":
    r, lost = raghavan(); print("Sun-like stars: companions at 3 to 100 au", len(r) + len(lost), "| mass from", Counter(x["src"] for x in r), "| none:", len(lost), lost, "| kinds", Counter(x["comp"] for x in r).most_common(8)); w = dwarfs(); print("red dwarfs: companions at 3 to 100 au", len(w), Counter(x["comp"] for x in w), "stars with two rows:", [k for k, v in Counter(x["hip"] for x in w).items() if v > 1]); f = [x for x in fg() if 3 <= x["a"] < 100]; print("FG-67 at 3 to 100 au", len(f), "without a mass", sum(not x["m2"] > 0 for x in f), Counter(x["typ"] for x in f if not x["m2"] > 0).most_common(5))
