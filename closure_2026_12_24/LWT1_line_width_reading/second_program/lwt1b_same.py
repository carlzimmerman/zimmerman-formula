"""LWT1, second program, after the reading: the record's rule and the built lines put through one and the same slope reader, so that only the reading of the width differs.  Also: what word each made-up sky would have got.
python3 -B lwt1b_same.py      Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, json, glob
sys.dont_write_bytecode = True
import lwt1b_lib as B, lwt1b as M, lwt1b_after as A
import numpy as np
L10, S, R = B.L10, B.Out(), {}


def ring(t, a0):
    """the record's forecast on the same net of shifted masses, written as a width: law at 1.1 hydrogen radii, turned back by the rule (its lean on gas share in)"""
    out = []
    for a in B.DS:
        row = []
        for b in B.DG:
            ms, mg = t["ms"] + a, t["mg"] + b; r = 1.10 * 10 ** (0.506 * (mg - L10(1.33)) - 3.293) / 2
            v = L10(B.law(1.12 * B.G * 10 ** ms / r + 1.28 * B.G * 10 ** mg / r, r, a0)) - B.RULE["lean"] * B.share(ms, mg)
            row.append((v - np.log10(150) - B.RULE["p0"]) / B.RULE["p1"] + L10(2 * t["sini"] * 150))
        out.append(np.stack(row))
    return np.stack(out)


T = B.table()
for ft, a0 in B.A0.items():
    sky = M.sky(T, "law", a0, np.random.default_rng(77))
    for lab, Q, gs in (("made-up, law exact", sky, ("E",)), ("real", T, ("E", "L", "O"))):
        for g in gs:
            t = B.pick(B.put(Q), g); F, K = B.grid(t, a0=a0), ring(t, a0)
            for how in ("biweight", 1.5):
                o = dict(rule=A.layon(t, K, how), built=A.layon(t, F, how), rule_crowd=A.bayes(t, K, how), built_crowd=A.bayes(t, F, how)); R[f"{lab}|{g}|{ft}|{how}"] = o
                S(f"[{g} {ft}] {lab:19s} {str(how):8s}: rule {o['rule']:+.4f}, lines built {o['built']:+.4f}, difference {o['rule'] - o['built']:+.4f} | errors undone by crowding: rule {o['rule_crowd']:+.4f}, lines built {o['built_crowd']:+.4f}, difference {o['rule_crowd'] - o['built_crowd']:+.4f}")
for truth in ("law", "moster", "lean", "count"):
    w = {}
    for f in sorted(glob.glob(os.path.join(B.HERE, "**", f"lwt1b_sky_{truth}_*_*-*.json"), recursive=True)):
        if "canonical_1-1" in f: continue
        for o in json.load(open(f)): k = M.word(o["E"]["record"], o["E"]["built"], 0.0129); w[k] = w.get(k, 0) + 1
    R["words|" + truth] = w; S(f"words on made-up skies, truth {truth}, with E's reading error of 0.0129: {w}")
json.dump(R, open(os.path.join(B.HERE, "lwt1b_same.json"), "w"), indent=1, default=float)
open(os.path.join(B.HERE, "lwt1b_same.out"), "w").write("\n".join(S.L) + M.FOOT)
