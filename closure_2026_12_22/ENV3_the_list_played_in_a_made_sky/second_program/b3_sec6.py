#!/usr/bin/env python3
"""Section 6: is the rule's effect understood? Measured ALL less (made ALL less made list) against the measured list. A comes from b3_sec5.json when that says so. -> b3_sec6.out / .json"""
from b3_sec5 import *
P = Out("b3_sec6"); J = json.load(open(os.path.join(HERE, "b3_sec5.json"))); z = np.load(os.path.join(W, "sums.npz")); T, w = z["T"], z["w"]; S = Sky(); use = J["word"] == "GOOD AFTER ONE NUMBER"; words = J["word"] != "NOT GOOD ENOUGH"; e = S.e; Tt, wt = T.sum(0), w.sum(0); O = {}
def run(fit):
    f = lambda dd, t, v: fitA(dd[0], t, v, e[0]) if fit else 1.; gap = lambda dd, t, v: (lambda m: m[0] - m[1])(model(t, v, f(dd, t, v)))
    res = {}
    for n, r in RNG.items():
        W1 = 1 / e[1][:, r] ** 2; av = lambda x: (x[:, r] * W1).sum() / W1.sum(); h = lambda dd, t, v: av(dd[0] - gap(dd, t, v) - dd[1]); g = h(S.d, Tt, wt); s1 = jse([h(x, Tt, wt) for x in S.jk]); s2 = jse([h(S.d, *q) for q in reps(T, w)]); s = float(np.hypot(s1, s2)); al, li = av(S.d[0]), av(S.d[1])
        res[n] = dict(diff=float(g), err=s, sky=float(s1), made=float(s2), nsig=float(g / s), all=float(al), lst=float(li), made_gap=float(av(gap(S.d, Tt, wt))), small=bool(s <= .2 * al))
    return res
for fit in ((use, not use) if words else (False, True)):
    R = run(fit); P(f"{'with A = %.3f (fitted again in every copy)' % J['A'] if fit else 'made sky as it is (A = 1)'}{'' if fit == use and words else '   [information, no word]'}")
    for n, q in R.items(): P(f"  {n} Mpc: measured ALL {q['all']:.2f}, list {q['lst']:.2f} (taken away by the rule {q['all']-q['lst']:.2f}), made sky says {q['made_gap']:.2f}; predicted less measured list {q['diff']:+.3f} +- {q['err']:.3f} (sky {q['sky']:.3f}, made {q['made']:.3f}) = {q['nsig']:+.1f} errors; error over ALL {q['err']/q['all']:.3f}")
    if fit == use and words: v = list(R.values()); word = "RULE UNDERSTOOD" if all(abs(q["nsig"]) <= 2 and q["small"] for q in v) else "RULE NOT UNDERSTOOD" if any(abs(q["nsig"]) > 3 for q in v) else "CANNOT TELL"; P(f"\nSECTION 6: {word}\n"); O["word"] = word
    O["A" if fit else "A1"] = R
if not words: O["word"] = None; P("\nsection 5 says NOT GOOD ENOUGH: no word here")
json.dump(O, open(os.path.join(HERE, "b3_sec6.json"), "w"), indent=1); P.save()
