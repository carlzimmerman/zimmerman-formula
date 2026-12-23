#!/usr/bin/env python3
"""HEQ4 words, section 4 of FROZEN_CRITERIA.md and addendum A1. python3 -B heq4_grade.py -> heq4_grade.out
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from heq4_run import *

OUT = []
ORDER = ["FORMS BY ITSELF", "FORMS, BUT NOT ALWAYS", "DOES NOT FORM", "NOT EVALUABLE"]
MO = ["SETTLES BY ITSELF", "SETTLES SOMETIMES", "DOES NOT SETTLE", "NOT EVALUABLE"]
SN = 1e42 / 1.98892e30 / 1e6  # 1e49 erg per solar mass, in (km/s)^2


def P(s=""):
    OUT.append(str(s))
    print(s)


def get(*k):
    p = os.path.join(EXT, name(*k) + ".npz")
    return np.load(p) if os.path.exists(p) else None


def word(c):
    return "NOT EVALUABLE" if any(x[0] < 10 for x in c) else ORDER[0] if all(x[1] >= 10 and x[2] >= 10 for x in c) else ORDER[2] if sum(x[1] < 6 for x in c) >= 2 else ORDER[1]


def cells(tag, foot, lim, y0=Y0, gas=False):
    c = []
    for M in MS:
        Z = [(i, get(foot, M, lim, i, tag)) for i in range(12)]
        Z = [(i, z) for i, z in Z if z is not None]
        q = [verdict(z["S"], z["rr"], float(z["Rs"]), M, foot) for _, z in Z]
        if gas:  # the law asked of all ordinary matter that is inside
            law_ok = []
            for _, z in Z:
                rr, g = z["rr"], z["S"].mean(0)[3]
                x = g / (A0[foot] * law(G * z["mb"] / rr ** 2 / A0[foot]))
                law_ok.append(bool((abs(x[rr <= float(z["Rs"]) / 2 * 1.001] - 1) < .1).all()))
        else:
            law_ok = [v[2] for v in q]
        A = np.array([v[3] for v in q])
        far, reach, loss, tot = [], [], [], []
        for _, z in Z if tag.startswith("_R") else ():
            R, r, m, v = float(z["Rs"]), z["R"], z["m"], z["v"]
            g = G * np.cumsum(m) / r ** 2
            still = (abs(v) < .1 * np.sqrt(g * r)) & (r > R)
            n = np.argmin(still[np.argmax(r > R):]) + np.argmax(r > R)
            far.append(m[(r > R)][:max(n - np.argmax(r > R), 0)].sum() / M)
            reach.append(r[n - 1])
            k = np.arange(len(r)) < n
            loss.append(z["lost"][k].sum() / z["b"][k].sum())
            tot.append(z["lost"][k].sum() / M / SN)
        f = lambda x: f"{np.median(x):.3g} ({min(x):.3g} to {max(x):.3g})"
        c.append((len(q), sum(v[1] for v in q), sum(a and v[1] for a, v in zip(law_ok, q))))
        x = np.concatenate([v[4][z["rr"] <= float(z["Rs"]) / 2 * 1.001] for v, (_, z) in zip(q, Z)])
        P(f"  {foot} {lim} {M:.0e}: runs {c[-1][0]}, form {c[-1][1]}, form and on the law {c[-1][2]}; by history {' '.join('L' if a and v[1] else 'l' if a else 'f' if v[1] else '.' for a, v in zip(law_ok, q))}; A {f(A)}; pull over the galaxy's law inside R/2 {x.min():.3f} to {x.max():.3f}")
        if tag.startswith("_R"):
            P(f"      at rest beyond R = {float(Z[0][1]['Rs']):.0f} kpc: charge over M_b {f(far)}, out to {f(reach)} kpc; energy lost per unit charge {f(loss)} (km/s)^2, in all over the supernova energy {f(tot)}")
        c[-1] += ((A.max() - A.min()) / 2 / np.median(A) <= .2 and .8 <= np.median(A) <= 1.25, [v[1] and a for a, v in zip(law_ok, q)])
    return c


for tag, title in (("", "FROZEN VOTE, ordinary matter that does not gather stays spread out"), ("_ride", "the same, it rides in with the cold charge (D2)")):
    P(f"\n=== {title}. L forms and on the law, f forms only, l on the law only, . neither")
    for foot in A0:
        W = {}
        for lim in ("FIXED", "RISING", "HUBBLE"):
            c = cells(tag, foot, lim)
            W[lim] = word(c)
            D8 = [sum(x[4][i] for i in range(12) if i % 3) for x in c]
            hs = "FORMS BY ITSELF" if all(x[1] >= 10 and x[3] for x in c) else ORDER[2] if sum(x[1] < 6 for x in c) >= 2 else "FORMS BUT AMOUNT DEPENDS ON HISTORY"
            P(f"  WORD {foot} {lim}: {W[lim]}   (overdense histories only: {D8} of 8 form and on the law; HSF1's word: {hs})")
        P(f"LANE'S WORD on this choice, {foot}: {min((W[k] for k in ('RISING', 'HUBBLE')), key=ORDER.index)}")

for tag, title, gas, y in (("_R", "ADDENDUM A1, S: what meets sticks. Realistic supply", False, Y0), ("_Rgas", "the same, gas that does not gather stays inside; the law asked of all ordinary matter inside. No vote", True, Y0), ("_R08", "the same as the vote at y0 = 0.08 (D4). No vote", False, .08)):
    P(f"\n=== {title}")
    for foot in A0:
        W = {lim: word(cells(tag, foot, lim, y, gas)) for lim in ("RISING", "HUBBLE")}
        P(f"WORD {foot}: RISING {W['RISING']}; HUBBLE {W['HUBBLE']}; counts: {min(W.values(), key=ORDER.index)}")

def passing(tag, title, full):
    """M: CLF6's line (full) or the mean pull alone (A2); returns nothing, prints words"""
    P(f"\n=== {title}. D = log10 pull over the law's, mean of the last 1 Gyr, at R/8, R/4, R/2, R (beyond 2 kpc)")
    for foot in A0:
        W = {}
        for lim in ("RISING", "HUBBLE"):
            n = []
            for M in MS:
                ds, sw = [], []
                for i in range(12):
                    z = get(foot, M, lim, i, tag)
                    if z is None:
                        continue
                    R, rr = float(z["Rs"]), z["rr"]
                    r = np.array([x if x >= 2 else np.nan for x in (R / 8, R / 4, R / 2, R)])
                    lp = np.array([np.interp(r, rr, np.log10(s[3] / (A0[foot] * law(gb(M, rr) / A0[foot])))) for s in z["S"]])
                    ds.append(np.log10(np.mean(10 ** lp, 0)))
                    sw.append(np.nanmax(lp.max(0) - lp.min(0)))
                if not ds:
                    n.append((0, 0))
                    continue
                ds, sw = np.array(ds), np.array(sw)
                on = np.nanmax(abs(ds), 1) <= .1
                n.append((len(ds), int((on & (sw <= .1)).sum() if full else on.sum())))
                med = " ".join("  -  " if np.isnan(c).all() else f"{np.median(c):+.2f}" for c in ds.T)
                P(f"  {foot} {lim} {M:.0e}: runs {len(ds)}; mean pull within 0.10 dex {on.sum()}, and swing too {int((on & (sw <= .1)).sum())}; D median {med}, worst {np.nanmin(ds):+.2f} {np.nanmax(ds):+.2f}; swing median {np.median(sw):.2f}, largest {sw.max():.2f}")
            names = MO if full else ["ON THE LAW ON AVERAGE", "SOMETIMES", "OFF THE LAW", "NOT EVALUABLE"]
            W[lim] = 3 if any(a < 10 for a, _ in n) else 0 if all(b >= 10 for _, b in n) else 2 if sum(b < 6 for _, b in n) >= 2 else 1
        P(f"WORD {foot}: RISING {names[W['RISING']]}; HUBBLE {names[W['HUBBLE']]}; counts: {names[min(W.values())]}")


passing("_RM", "ADDENDUM A1, M: streams pass through each other, straight orbits, 2880 sheets (first count, no vote, D5)", True)
passing("_RM24", "ADDENDUM A1, M: the same with 14400 sheets. THIS COUNTS", True)
passing("_RM24", "the same runs by A2's line, mean pull only", False)
for j in (.05, .2, .35):
    passing(f"_RM_j{j:g}", f"ADDENDUM A2: passing streams with sideways motion j = {j:g}{', THE ONE THAT COUNTS' if j == .35 else ''}", False)

P("\n=== limit 0 (form B's push with no clock stiffness): share of the law's charge inside R")
for tag, idx, Ms in (("_D0", (1, 4, 7, 10), MS), ("_R0", range(12), (1e10,))):
    for foot in A0:
        q = [(verdict(z["S"], z["rr"], float(z["Rs"]), M, foot)) for M in Ms for i in idx for z in [get(foot, M, "FIXED", i, tag)] if z is not None]
        P(f"  {'HSF1 histories' if tag == '_D0' else 'realistic supply'} {foot}: {len(q)} runs, form {sum(v[1] for v in q)}, on the law {sum(v[2] for v in q)}, A {min(v[3] for v in q):.2f} to {max(v[3] for v in q):.2f}")
open(os.path.join(HERE, "heq4_grade.out"), "w").write("\n".join(OUT) + "\n")
