#!/usr/bin/env python3
"""D10 wave 1, stage 2: the ONE out-of-sample read.

Reads rule_fixed.json (written by fix_rule.py) and grades every qualifying rule
on EVP1's own rows, both footings, with no fitting of any kind in this program.
The only change to the record's machinery is that `pull` passes the radius to the
supply rule; every other line of evp1_lib is used as it stands.

    python3 -B -W ignore grade_rule.py
"""
import os, sys, json, math
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
EVP1 = os.path.abspath(os.path.join(HERE, "..", "..", "..",
                                    "closure_2026_12_28", "EVP1_every_part_at_once"))
sys.path.insert(0, EVP1)
import evp1_lib as E

GK = E.GK
FEET = list(E.FEET)
BASELINE_KEY = "with row 1b, without part 7"
CLIP = 1e8                      # declared in FROZEN_CRITERIA §3 (no rule goes near it)
BASE = {f: json.load(open(os.path.join(EVP1, f"evp1_search_{f}.json")))[BASELINE_KEY]["set"]
        for f in FEET}
F1 = ["C", "Sigma", "t_dyn", "M", "s", "one_minus_s", "M_over_r", "Sigma_g", "Sigma_s",
      "Mg", "Ms", "C_over_s", "C_times_fg", "r", "r_over_sqrtM"]
ROWS = ("p1", "p1b", "p2", "p3", "p4", "p5", "p6", "p7", "p8", "p19")


def parse_shape(label):
    """'M^a s^b r^c' -> (a,b,c); a bare F1 name -> None."""
    if label in F1:
        return None
    return tuple(float(t.split("^")[1]) for t in label.split())


def trait_fn(label, a0):
    """Vectorised trait, exactly the one fix_rule.py fitted."""
    sh = parse_shape(label)
    if sh is None:
        if label == "C":
            return lambda M, s, r: GK * M / r ** 2 / a0
        if label == "Sigma":
            return lambda M, s, r: M / (np.pi * r ** 2)
        if label == "t_dyn":
            return lambda M, s, r: r ** 1.5 / np.sqrt(GK * M)
        if label == "M":
            return lambda M, s, r: M * np.ones_like(r)
        if label == "s":
            return lambda M, s, r: s * np.ones_like(M)
        if label == "one_minus_s":
            return lambda M, s, r: (1 - s) * np.ones_like(M)
        if label == "M_over_r":
            return lambda M, s, r: M / r
        if label == "Sigma_g":
            return lambda M, s, r: (1 - s) * M / (np.pi * r ** 2)
        if label == "Sigma_s":
            return lambda M, s, r: s * M / (np.pi * r ** 2)
        if label == "Mg":
            return lambda M, s, r: (1 - s) * M * np.ones_like(r)
        if label == "Ms":
            return lambda M, s, r: s * M * np.ones_like(r)
        if label == "C_over_s":
            return lambda M, s, r: GK * M / r ** 2 / a0 / s
        if label == "C_times_fg":
            return lambda M, s, r: GK * M / r ** 2 / a0 * (1 - s)
        if label == "r":
            return lambda M, s, r: r * np.ones_like(M)
        if label == "r_over_sqrtM":
            return lambda M, s, r: r / np.sqrt(M * np.ones_like(r))
        raise KeyError(label)
    al, be, ga = sh
    return lambda M, s, r: (M * np.ones_like(r)) ** al * (s * np.ones_like(M)) ** be * r ** ga


def prep(M, s, r):
    M = np.asarray(M, float); s = np.asarray(s, float); r = np.asarray(r, float)
    if s.size > 1 and s.shape != M.shape and s.size == M.size:
        s = s.reshape(M.shape)
    if r.size > 1 and r.shape != M.shape and r.size == M.size and M.size > 1:
        r = r.reshape(M.shape)
    return M, s, r


def make_rule(label, X0, pX, foot):
    """The supply rule of FROZEN_CRITERIA §3 as a callable of (M, s, r, P), plus T_ref."""
    a0 = E.AK[foot]
    T = trait_fn(label, a0)
    d = json.load(open(os.path.join(HERE, "rule_fixed.json")))["feet"][foot]["dwarfs"]["NGC3741"]
    T_ref = float(T(*prep(d["M"], d["s"], d["r"])))

    def Xf(M, s, r, P=None):
        M, s, r = prep(M, s, r)
        if P is not None and not np.isfinite(P.get("X0", np.inf)):
            return np.full(np.broadcast_shapes(np.shape(M), np.shape(s), np.shape(r)), np.inf)
        x = T(M, s, r) / T_ref
        X = X0 * np.power(np.maximum(x, 1e-300), pX)
        return np.clip(np.nan_to_num(X, nan=0.0, posinf=CLIP), 0.0, CLIP)
    return Xf, T_ref


def patch_pull():
    """EVP1's own pull, with the radius passed through to the supply."""
    def pull_d10(gs, gg, M, s, r, P, a0, z=0.):
        gb = gs + gg
        f = GK * E.free(M, r, P, z) / r ** 2
        rd = gs + P["w"] * gg + (f if P["reads"] else 0.)
        Ee = E.LAW(rd, a0) - rd if P["X0"] > 0 else 0. * rd
        X = P["_Xf"](M, s, r, P)
        return gb + f + (np.minimum(Ee, GK * X * M / r ** 2) if np.any(np.isfinite(X)) else Ee)
    E.pull = pull_d10


def part19_d10(P, foot, mode="rM"):
    """EVP1's own row 19, with the radius convention declared in FROZEN_CRITERIA §5."""
    m_ = np.geomspace(1e7, 1e12, 60)
    w_ = (m_ / 5e10) ** -.25 * np.exp(-m_ / 5e10) * m_
    if not np.isfinite(P["X0"]):
        return 0.
    r = np.sqrt(GK * m_ / E.AK[foot]) if mode == "rM" else np.full_like(m_, 10.0)
    X = P["_Xf"](m_, E.share(m_), r, P) if P["X0"] > 0 else 0 * m_
    return float((w_ * (X + E.free(m_, 1e9, P) / m_)).sum() / w_.sum())


def part1b43(P, f):
    """Row 1b with the two fitted dwarfs taken out: the clean out-of-sample read."""
    m, a, e, n = E.part1b(P, f)
    drop = [i for i, nm in enumerate(E.NB) if nm in ("NGC3741", "DDO154")]
    keep = np.setdiff1d(np.arange(len(m)), drop)
    w = E.EB[keep] ** -2
    mm = m[keep]
    a2 = float((w * mm).sum() / w.sum())
    x2 = float((w * (mm - a2) ** 2).sum() / (len(mm) - 1))
    e2 = math.hypot(math.sqrt(max(x2, 1) / w.sum()), .05)
    n2 = int((mm > 2 * E.EB[keep]).sum())
    return dict(mean=a2, err=e2, n_fast=n2, line=max(abs(a2) / (2 * e2), n2 / 4),
                n_gal=int(len(mm)), excluded=list(drop))


def grade_one(label, X0, pX, foot):
    P = dict(BASE[foot]); P["X0"] = float(X0)
    Xf, T_ref = make_rule(label, X0, pX, foot)
    P["_Xf"] = Xf
    g, v = E.grade(P, foot, raw=True)
    row = {k: float(g[k]) for k in E.NAMES}
    row["p19_r10"] = part19_d10(P, foot, "r10") / E.TOP
    row["p19"] = part19_d10(P, foot, "rM") / E.TOP
    row["p1b43"] = part1b43(P, foot)
    row["m1b"], row["e1b"], row["n1b"] = float(v["m1b"]), float(v["e1b"]), int(v["n1b"])
    row["p3_dex"], row["p4_dex"] = float(v["p3"]), float(v["p4"])
    row["supply_at_1e10_s05_r20"] = float(Xf(np.array([1e10]), np.array([.5]), np.array([20.]))[0])
    row["supply_at_1e7_s05_r5"] = float(Xf(np.array([1e7]), np.array([.5]), np.array([5.]))[0])
    row["T_ref"] = T_ref
    return row


def main():
    fixed = json.load(open(os.path.join(HERE, "rule_fixed.json")))
    out = dict(baseline_key=BASELINE_KEY, feet={}, baseline={}, rules=[], fixed_counts=dict(
        shapes=fixed["n_shapes_tested"], qualify=fixed["n_qualify_both"]))
    print("=" * 100)
    print("D10 wave 1: ONE out-of-sample read, both footings, no fitting in this program")
    for f in FEET:
        gb, _ = E.grade(dict(BASE[f]), f, raw=True)     # unpatched: the record's own set
        out["baseline"][f] = {k: float(gb[k]) for k in E.NAMES}
        print(f"[baseline {f}] " + " ".join(f"{k}={out['baseline'][f][k]:.4f}" for k in E.NAMES))
    patch_pull()

    distinct = {}
    for q in fixed["qualifiers_both_footings"]:
        sh = parse_shape(q["label"])
        fx = q["feet"]["canonical"]
        eff = tuple(round(v * fx["p"], 4) for v in sh) if sh else (q["label"],)
        distinct.setdefault(eff + (round(fx["X0"], 4),), []).append(q)
    print(f"\nqualifying shapes: {fixed['n_qualify_both']}; distinct supply rules: {len(distinct)}")
    for key, group in distinct.items():
        q, fx = group[0], group[0]["feet"]["canonical"]
        rec = dict(labels=[g["label"] for g in group], rank=q["rank"], X0_can=fx["X0"],
                   p_can=fx["p"], X0_alt=q["feet"]["alt"]["X0"], p_alt=q["feet"]["alt"]["p"],
                   pred=fx["pred"], worst_fit=q["worst"], feet={})
        print("\n" + "-" * 100)
        print(f"RULE {' + '.join(rec['labels'])}   (fit rank {rec['rank']}, worst 3-dwarf residual "
              f"{q['worst']:.2e})")
        print(f"    numbers: X0 = {fx['X0']:.4f} / {q['feet']['alt']['X0']:.4f},  "
              f"p = {fx['p']:+.4f} / {q['feet']['alt']['p']:+.4f};  pred {[round(v, 3) for v in fx['pred']]}")
        for f in FEET:
            X0 = fx["X0"] if f == "canonical" else q["feet"]["alt"]["X0"]
            pX = fx["p"] if f == "canonical" else q["feet"]["alt"]["p"]
            row = grade_one(q["label"], X0, pX, f)
            rec["feet"][f] = row
            print(f"  [{f}] " + " ".join(f"{k}={row[k]:.4f}" for k in ROWS))
            print(f"         ' p1b43={row['p1b43']['line']:.3f} (n_fast {row['p1b43']['n_fast']}/{row['p1b43']['n_gal']})"
                  f"  p19(r=10)={row['p19_r10']:.4f}  m1b={row['m1b']:+.4f}+-{row['e1b']:.4f} n1b={row['n1b']}"
                  f"  X(1e10)={row['supply_at_1e10_s05_r20']:.3e}  X(1e7)={row['supply_at_1e7_s05_r5']:.3e}")
        out["rules"].append(rec)
    json.dump(out, open(os.path.join(HERE, "grade_results.json"), "w"), indent=2, sort_keys=True)
    print("\nwrote grade_results.json")


if __name__ == "__main__":
    sys.exit(main())
