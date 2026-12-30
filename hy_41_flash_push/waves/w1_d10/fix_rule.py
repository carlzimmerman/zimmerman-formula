#!/usr/bin/env python3
"""D10 wave 1, stage 1: FIX one supply rule on the three gas-rich dwarfs.

Implements FROZEN_CRITERIA.md §3-§4 exactly.  It reads only the three dwarfs'
catalogue numbers (plus the record's own libraries) and writes rule_fixed.json.
It never calls part1, part1b, part3 or part4: no out-of-sample row is computed
in this program.  Run this before grade_rule.py, once.

    python3 -B -W ignore fix_rule.py
"""
import os, sys, json, math, itertools
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
EVP1 = os.path.abspath(os.path.join(HERE, "..", "..", "..",
                                    "closure_2026_12_28", "EVP1_every_part_at_once"))
sys.path.insert(0, EVP1)
import evp1_lib as E

GK = E.GK
TARGETS = dict(NGC3741=dict(X=15.7, lo=10.0, hi=24.0),
               DDO154=dict(X=6.3, lo=4.3, hi=9.2),
               AGC114905=dict(X=0.4, lo=0.0, hi=1.6))
NAMES = list(TARGETS)
BASELINE_KEY = "with row 1b, without part 7"


# ---------------------------------------------------------------- catalogue
def dwarf_table(foot):
    """(M_b, s, r) of the three dwarfs at the row's last measured point."""
    out = {}
    for name in ("NGC3741", "DDO154"):
        j = list(E.NB).index(name)
        i = E.LB[j]
        out[name] = dict(M=float(E.S_["Mb"][i, E.K5]), s=float(E.SSH[i, E.K5]),
                         r=float(E.S_["R"][i]), gbar=float(E.GBK[i, E.K5]),
                         gstar=float(E.GST[i, E.K5]), ggas=float(E.GAS[i, 0]),
                         gobs=float(10 ** E.S_["GO"][i] * E.CV))
    A = E.AGC
    out["AGC114905"] = dict(M=float(A["M"]), s=float(A["s"]), r=float(A["r"]),
                            gbar=GK * A["M"] / A["r"] ** 2, gstar=None, ggas=None,
                            gobs=None)
    for n, d in out.items():
        d["C"] = d["gbar"] / E.AK[foot]
        d["Sigma"] = d["M"] / (math.pi * d["r"] ** 2)
        d["GNewton"] = GK * d["M"] / d["r"] ** 2
    return out


def required_supply(foot):
    """X_req = (g_obs - g_bar - f)/g_N: the extra pull each dwarf needs to sit on its
    measured speed, in units of the ordinary mass's own Newton pull.  Audit of the
    quoted targets; it is not used by the fit."""
    base = json.load(open(os.path.join(EVP1, f"evp1_search_{foot}.json")))[BASELINE_KEY]["set"]
    out = {}
    for name in ("NGC3741", "DDO154"):
        j = list(E.NB).index(name)
        i = E.LB[j]
        M, s, r = float(E.S_["Mb"][i, E.K5]), float(E.SSH[i, E.K5]), float(E.S_["R"][i])
        gb, gs, gg = float(E.GBK[i, E.K5]), float(E.GST[i, E.K5]), float(E.GAS[i, 0])
        f = float(GK * E.free(np.array([M]), np.array([r]), base)[0] / r ** 2)
        gobs = float(10 ** E.S_["GO"][i] * E.CV)
        out[name] = dict(gobs=gobs, gbar=gb, free=f, gN=GK * M / r ** 2,
                         X_req=(gobs - gb - f) / (GK * M / r ** 2))
    A = E.AGC
    M, s, r = float(A["M"]), float(A["s"]), float(A["r"])
    d4 = E.D4[foot][0]
    gn = GK * M / r ** 2
    gobs = E.LAW(gn, E.AK[foot]) * 10 ** d4
    f = float(GK * E.free(np.array([M]), np.array([r]), base)[0] / r ** 2)
    out["AGC114905"] = dict(gobs=gobs, gbar=gn, free=f, gN=gn,
                            X_req=(gobs - gn - f) / gn)
    return out


# ------------------------------------------------------------------ traits
def traits(M, s, r, a0):
    """F1's named menu.  Every entry is a function of the record's three numbers."""
    gb = GK * M / r ** 2
    C = gb / a0
    Sig = M / (math.pi * r ** 2)
    return dict(C=C, Sigma=Sig, t_dyn=r ** 1.5 / math.sqrt(GK * M), M=M, s=s,
                one_minus_s=1 - s, M_over_r=M / r, Sigma_g=(1 - s) * Sig,
                Sigma_s=s * Sig, Mg=(1 - s) * M, Ms=s * M, C_over_s=C / s,
                C_times_fg=C * (1 - s), r=r, r_over_sqrtM=r / math.sqrt(M))


def trait_values(shape, tab, foot, a0):
    """A trait evaluated on the three dwarfs, either a named F1 entry or M^a s^b r^c."""
    vals = []
    for n in NAMES:
        d = tab[n]
        if shape[0] == "F1":
            vals.append(traits(d["M"], d["s"], d["r"], a0)[shape[1]])
        else:
            al, be, ga = shape[1], shape[2], shape[3]
            vals.append(d["M"] ** al * d["s"] ** be * d["r"] ** ga)
    return np.array(vals, float)


def fit_two_numbers(x, y):
    """least squares of ln X on ln(T/T_ref): the two numbers are X0 = X(NGC 3741), p."""
    if np.any(~np.isfinite(x)) or np.any(x <= 0) or np.allclose(x, x[0]):
        return None
    lx, ly = np.log(x / x[0]), np.log(y)
    A = np.vstack([np.ones(3), lx]).T
    c, *_ = np.linalg.lstsq(A, ly, rcond=None)
    X0, p = float(math.exp(c[0])), float(c[1])
    if not np.isfinite(X0) or not np.isfinite(p):
        return None
    pred = X0 * np.exp(p * lx)
    rel = pred / y - 1.0
    inside = all(TARGETS[n]["lo"] <= pred[i] <= TARGETS[n]["hi"] for i, n in enumerate(NAMES))
    return dict(X0=X0, p=p, pred=pred.tolist(), rel=rel.tolist(),
                worst=float(max(abs(rel))), inside=bool(inside),
                p_in_search_box=bool(-0.6 <= p <= 0.6))


def main():
    y = np.array([TARGETS[n]["X"] for n in NAMES], float)
    out = dict(frozen="FROZEN_CRITERIA.md", baseline_key=BASELINE_KEY,
               targets={n: TARGETS[n] for n in NAMES}, feet={})
    qualifiers = []
    n_tested = 0
    for foot in ("canonical", "alt"):
        a0 = E.AK[foot]
        tab = dwarf_table(foot)
        req = required_supply(foot)
        base = json.load(open(os.path.join(EVP1, f"evp1_search_{foot}.json")))[BASELINE_KEY]["set"]
        print("=" * 92)
        print(f"[{foot}]  a0 = {a0:.4f} (km/s)^2/kpc")
        print("  dwarf catalogue at the row's last measured point:")
        for n in NAMES:
            d = tab[n]
            print(f"    {n:10s} M={d['M']:.5e}  s={d['s']:.5f}  r={d['r']:.3f} kpc  "
                  f"g_bar={d['gbar']:9.3f}  C={d['C']:.5f}  Sigma={d['Sigma']:.3e}")
        print("  required supply from the record's own catalogue (audit of the quoted targets):")
        for n in NAMES:
            print(f"    {n:10s} X_req = {req[n]['X_req']:8.3f}   quoted {TARGETS[n]['X']:6.2f} "
                  f"[{TARGETS[n]['lo']}, {TARGETS[n]['hi']}]")
        rows, shapes = [], []
        # F1
        for k in traits(tab[NAMES[0]]["M"], tab[NAMES[0]]["s"], tab[NAMES[0]]["r"], a0):
            shapes.append(("F1", k))
        # F2: every declared integer shape except all-zero
        for al, be, ga in itertools.product((-2, -1, 0, 1, 2), repeat=3):
            if al == be == ga == 0:
                continue
            shapes.append(("F2", al, be, ga))
        for sh in shapes:
            if sh[0] == "F1":
                x = trait_values(sh, tab, foot, a0)
                label = sh[1]
            else:
                x = trait_values(sh, tab, foot, a0)
                label = f"M^{sh[1]} s^{sh[2]} r^{sh[3]}"
            f = fit_two_numbers(x, y)
            n_tested += 1
            if f is None:
                continue
            f.update(label=label, family=sh[0], trait_vals=x.tolist())
            rows.append(f)
        rows.sort(key=lambda d: (d["worst"], d["label"]))
        print("  --- qualifying two-number rules (all three quoted ranges, this footing) ---")
        q = [r for r in rows if r["inside"]]
        if not q:
            print("    none")
        for r in q:
            print(f"    {r['family']:2s} {r['label']:22s} X0={r['X0']:9.3f} p={r['p']:+8.3f} "
                  f"pred={[round(v, 3) for v in r['pred']]} worst={r['worst']:.4f} "
                  f"p_in_search_box={r['p_in_search_box']}")
        print(f"  shapes tested: {len(shapes)}; qualifying: {len(q)}")
        out["feet"][foot] = dict(a0=a0, dwarfs=tab, required=req, baseline=base,
                                 candidates=rows, n_shapes=len(shapes), n_qualify=len(q))
        for r in q:
            r2 = dict(r)
            r2["foot"] = foot
            qualifiers.append(r2)

    # qualification must hold on BOTH footings: join by label
    lab = {}
    for r in qualifiers:
        lab.setdefault(r["label"], {"family": r["family"], "feet": {}})
        lab[r["label"]]["feet"][r["foot"]] = dict(X0=r["X0"], p=r["p"], pred=r["pred"],
                                                  worst=r["worst"], inside=r["inside"],
                                                  p_in_search_box=r["p_in_search_box"])
    both = {k: v for k, v in lab.items() if len(v["feet"]) == 2}
    ranked = sorted(both.items(), key=lambda kv: (max(v["worst"] for v in kv[1]["feet"].values()), kv[0]))
    out["qualifiers_both_footings"] = [
        dict(label=k, family=v["family"], feet=v["feet"],
             worst=max(x["worst"] for x in v["feet"].values()),
             p_mean=float(np.mean([x["p"] for x in v["feet"].values()])),
             X0_mean=float(np.mean([x["X0"] for x in v["feet"].values()])),
             rank=i + 1)
        for i, (k, v) in enumerate(ranked)]
    out["n_shapes_tested"] = n_tested
    out["n_qualify_both"] = len(out["qualifiers_both_footings"])
    print("\n" + "=" * 92)
    print(f"SHAPES TESTED {n_tested};  QUALIFY ON BOTH FOOTINGS: {out['n_qualify_both']}")
    for r in out["qualifiers_both_footings"]:
        fx, fa = r["feet"]["canonical"], r["feet"]["alt"]
        print(f"  {r['rank']:2d}. {r['label']:22s} [{r['family']}]  "
              f"X0={fx['X0']:9.3f}/{fa['X0']:9.3f}  p={fx['p']:+8.3f}/{fa['p']:+8.3f}  "
              f"pred={[round(v, 3) for v in fx['pred']]}  worst={r['worst']:.4f}")
    json.dump(out, open(os.path.join(HERE, "rule_fixed.json"), "w"), indent=2, sort_keys=True)
    print("\nwrote rule_fixed.json  (no out-of-sample row computed in this program)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
