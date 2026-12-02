"""DR4HIS1 H2: a second, independent evaluation of every class A rule scored in wb_score.py, written separately from it
(own parser of the fit lines, own reading of the O12 / O12r files, table-driven rules, own DR4BR1 profile arithmetic).
It reads the same registered inputs and compares the label codes. kappa = 1/2 FITTED; footings never pooled."""
import json, math, os

SYS = 0.02


def _fits(path):
    """Own parser: split on '=' / '+-' rather than regular expressions."""
    out = {"canonical": {}, "alt": {}}
    for raw in open(path, encoding="utf-8"):
        t = raw.strip()
        foot = "canonical" if "[a0 canonical]" in t else "alt" if "[a0 alt footing]" in t else None
        if foot is None or "catalog [a0" not in t:
            continue
        if t.startswith("[aniso]"):
            rhs = t.split("gamma_perp - gamma_par =")[1]
            val, rest = rhs.split("+-")
            out[foot]["aniso"] = (float(val), float(rest.split("(")[0]))
        elif t.startswith("[gated]"):
            continue
        elif "gamma_inf =" in t:
            rhs = t.split("gamma_inf =")[1]
            g = float(rhs.split("+-")[0])
            s = float(rhs.split("+-")[1].split("(")[0])
            k = float(rhs.split("kappa=")[1].rstrip(")"))
            key = "par" if "proj-PARALLEL" in t else "perp" if "proj-PERPENDICULAR" in t else "main"
            out[foot][key] = (g, s, k)
    return out


def _fit(js, foot, word):
    if not js:
        return None
    hits = [v for k, v in js["fits"].items() if k.split("|")[0] == foot and word in k.split("|")[1]]
    return hits[0] if hits else None


def _stab_fail(foot, kap, sig, ruwe):
    bad = not (0.95 <= kap <= 1.05)
    b0 = _fit(sig, foot, "V0 base")
    if b0:
        for w in ("R_chance", "sep 3-20", "NSS-off"):
            r = _fit(sig, foot, w)
            if r and not abs(r["gamma"] - b0["gamma"]) < b0["sigma_fit"]:
                bad = True
        r = _fit(sig, foot, "NSS-off")
        if r and not (b0["gamma"] > r["gamma"]):
            bad = True
    r0, r6 = _fit(ruwe, foot, "V0 base"), _fit(ruwe, foot, "RUWE")
    if r0 and r6 and not abs(r6["gamma"] - r0["gamma"]) < r0["sigma_fit"]:
        bad = True
    return "SYSLIM" if bad else "STAB-NOT-EVALUABLE"      # the RV-screened rung is never built: 'falsified' cannot complete


def _p0(g, sf, gate):
    if g > 1.20:
        return "GUARD"
    st = (sf * sf + SYS * SYS) ** 0.5
    hs = [1.0, 1.09, 1.137, 1.33]
    zz = [abs(g - h) / st for h in hs]
    cls = ["C" if z < 2 else ("D" if z > 3 else "N") for z in zz]
    nn = any(c == "C" for h, c in zip(hs, cls) if h != 1.0) or cls[0] == "D"
    parts = []
    for h, c in zip(hs, cls):
        tag = f"{h:g}"
        flag = (c == "C" and h != 1.0) or (c == "D" and h == 1.0)
        parts.append(tag + ":" + (gate if (flag and nn) else c))
    for i, h in enumerate(hs):
        for j, h2 in enumerate(hs):
            if i != j and cls[i] == "C" and cls[j] == "D":
                parts.append(f"sup{h:g}>{h2:g}" + (":" + gate if (h != 1.0 and nn) else ""))
    return "|".join(parts)


def _armc(g, sf, gate):
    z = (g - 1.0) / (sf * sf + SYS * SYS) ** 0.5
    table = [(lambda: g > 1.23, "GUARD"), (lambda: z <= -3, "DISFAVORED-SUB"), (lambda: abs(z) < 2, "CONSISTENT"),
             (lambda: z >= 3, gate), (lambda: True, "NOT-A-KILL")]
    return next(c for t, c in table if t())


def _chain(g, foot, gate):
    ceil, line = (1.0725, 1.157) if foot == "canonical" else (1.09, 1.174)
    for cond, c in ((g > 1.23, "GUARD"), (g <= ceil, "CONSISTENT"), (g < line, "NOT-A-KILL")):
        if cond:
            return c
    return gate


def _armA(g, sf, k, foot):
    fl = 1.1614 if foot == "canonical" else 1.1917
    if g > 1.23:
        return "GUARD"
    if fl - g > 3 * (sf * sf + SYS * SYS) ** 0.5:
        return "FALSIFIED"
    if g >= fl and (k < 0.95 or k > 1.05):
        return "SYSLIM"
    return "NOT-FALSIFIED"


def _aniso(d):
    par, perp, an = d.get("par"), d.get("perp"), d.get("aniso")
    if not (par and perp and an):
        return "NOT-QUOTED"
    if min(abs(par[0] - 0.90), abs(par[0] - 1.50), abs(perp[0] - 0.90), abs(perp[0] - 1.50)) < 1e-9:
        return "NOT-QUOTED"
    return "FALSIFIED" if an[0] / an[1] <= -3 else "NOT-FALSIFIED"


FN6_SIGTOT = {"canonical": [(1.0044, 0.0331), (1.0019, 0.0325), (1.0350, 0.0319)],
              "alt": [(1.0081, 0.0302), (1.0044, 0.0295), (1.0106, 0.0285), (1.0062, 0.0294), (1.0400, 0.0339), (1.0350, 0.0301),
                      (1.0187, 0.0306), (1.2125, 0.0314), (1.1262, 0.0299)]}


def _fn6(g, foot):
    s = ""
    for gi, st in FN6_SIGTOT[foot]:          # the seal's printed sigma_tot column (wb_score recomputes it from the spreads)
        d = abs(g - gi) / st
        s += "E" if d > 3 else ("C" if d <= 2 else "T")
    return s + "|window:" + ("EXCLUDED" if set(s) == {"E"} else "NOT-EXCLUDED")


def _br(foot, lab, g, sfit, rb, sb, TT, rbn, gn):
    """DR4BR1 A3 rule, re-implemented: offset-profiled chi2 for N, S (xi profiled on 400 log points), L; order S, N, L."""
    import numpy as np
    from scipy.stats import chi2 as C2
    if lab == "SUB_NEWTON_NO_VERDICT":
        return "None"

    def c2(T):
        w = 1 / sb ** 2
        c = min(max(float((w * (rb - T)).sum() / w.sum()), -0.05), 0.05)
        return float((((rb - T - c) / sb) ** 2).sum())
    keys = sorted(TT["T_S"], key=float)
    lx = np.log([float(k) for k in keys])
    M = np.array([TT["T_S"][k] for k in keys])
    grid = np.exp(np.linspace(lx[0], lx[-1], 400))
    cS = [c2(np.array([np.interp(np.log(x), lx, M[:, b]) for b in range(M.shape[1])])) for x in grid]
    N, S, L, S0 = c2(np.zeros(len(rb))), min(cS), c2(np.array(TT["T_L"])), cS[0]
    nb = len(rb)
    pref = "S" if (S <= N - 9 and S <= L - 9) else "N" if (L - N >= 9 and S0 - N >= 9) else "L" if (L <= N - 9 and L <= S - 9) else None
    pv = {"N": C2.sf(N, nb - 1), "S": C2.sf(S, nb - 2), "L": C2.sf(L, nb - 1)}
    cont = None if rbn is None else bool(abs(rbn[-1] - rb[-1]) <= sb[-1])
    ceil, line = (1.0725, 1.157) if foot == "canonical" else (1.09, 1.174)
    if lab == "GUARD_ZONE":
        return "BL" if (pref == "L" and pv["L"] >= 0.0027 and cont is True and gn is not None and abs(gn - g) < sfit) else "None"
    if pref is None:
        return "BM" if ceil < g < line else "None"
    if pv[pref] < 0.0027:
        return "None"
    b = {"N": "BN", "S": "BS", "L": "BL"}[pref]
    okl = {"BN": lab in ("LAW_FIRST_EXCLUDED", "UNDECIDED", "UNDECIDED_ROBUSTNESS", "UNDECIDED_GATE"), "BS": g <= line, "BL": g >= ceil}[b]
    if not okl:
        return "None"
    if b in ("BS", "BL") and cont is not True:
        return "None"
    return b


def compare(RES, F, rb, sb, rbn, TTall):
    fits = _fits(F["fitlines"])
    sig = json.load(open(F["sigma"])) if os.path.isfile(F["sigma"]) else None
    ruwe = json.load(open(F["ruwe"])) if os.path.isfile(F["ruwe"]) else None
    om = json.load(open(F["outcome"])) if os.path.isfile(F["outcome"]) else None
    lines, ok = [], True
    for foot in ("canonical", "alt"):
        g, sf, k = fits[foot]["main"]
        gate = _stab_fail(foot, k, sig, ruwe)
        mine = {"P0": _p0(g, sf, gate), "P3": _armA(g, sf, k, foot), "P4": "KILLED" if g >= 1.084 else "NOT-KILLED",
                "P5": _armc(g, sf, gate), "P8": _armc(g, sf, gate), "P6": _chain(g, foot, gate), "P7": _aniso(fits[foot]),
                "S5": _fn6(g, foot)}
        if om:
            Fo = om["footings"][foot]
            gn = _fit(sig, foot, "NSS-off")
            mine["W4"] = _br(foot, Fo["label"], Fo["gamma"], Fo["sigma_fit"], rb, sb, TTall[foot], rbn, gn["gamma"] if gn else None)
        else:
            mine["W4"] = "NOT-RUN"
        for rid, c in mine.items():
            theirs = RES[rid][foot]["code"]
            same = theirs == c
            ok &= same
            lines.append(f"H2 {rid:3s} [{foot:9s}] wb_score {theirs:42s} wb_h2 {c:42s} {'agree' if same else 'DISAGREE'}")
    return ok, lines
