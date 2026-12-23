#!/usr/bin/env python3
"""HEQ5: words of side F and the lane's word. python3 -B heq5_grade.py -> heq5_grade.out. Needs heq5_pass_grade.out for T_B.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import re
from heq5_form import *

out = []


def P(s=""):
    out.append(s)
    print(s)


def cell(foot, M, tau, lim="HUBBLE", tag="", y0=Y0):
    v = []
    for i in range(12):
        k = (foot, M, lim, i)
        if os.path.exists(os.path.join(EXT5, name(k, tau, tag) + ".npz")):
            v.append(read(k, tau, tag))
    if not v:
        return 0, 0, "no runs"
    D = np.array([a[0] for a in v])
    on = (abs(D) <= .1).all(1)
    beyond, reach, lost, out3, rest3 = [], [], [], [], []
    for d, sw, ten, z in v:
        k = np.argsort(z["R"])
        R, r, m = z["R"][k], float(z["Rs"]), z["m"][k]
        gr = G * np.cumsum(m) / R
        slow = (abs(z["v"][k]) < .1 * np.sqrt(gr)) & (z["L2"][k] / R ** 2 < .01 * gr)
        w = np.convolve(slow, np.ones(41) / 41, "same")  # at rest out to the first place where fewer than 9 of 10 neighbours are
        e = np.argmax((w < .9) & (R > r)) if ((w < .9) & (R > r)).any() else len(R)
        o = (R > r) & (np.arange(len(R)) < e)
        beyond.append(m[o].sum() / M)
        q3 = m[R < 3 * r].sum()
        out3.append((q3 - m[R < r].sum()) / M)
        x3 = gb(M, 3 * r) / A0[foot]
        rest3.append(q3 / (A0[foot] * 9 * r * r * max(y0 / (1 + y0), law(x3) - x3) / G))
        reach.append(R[o].max() if o.any() else r)
        lost.append(z["gone"][0] * 1.98892e33 * 1e10 / (M * 1e49))
    q = lambda x: f"{np.median(x):.3g} ({min(x):.3g} to {max(x):.3g})"
    return len(v), int(on.sum()), f"{on.sum()} of {len(v)} on the law, {sum(a[2] for a in v)} within 10 per cent; D median {' '.join(f'{x:+.3f}' for x in np.median(D, 0))}, worst {D.min():+.3f} {D.max():+.3f}; swing {q([a[1] for a in v])}; at rest beyond R over M_b {q(beyond)}, out to {q(reach)} kpc; between R and 3 R, moving or not, over M_b {q(out3)}, all inside 3 R over a resting halo's {q(rest3)}; energy lost over supernovae {q(lost)}"


V = (.5, 1., 2., 4.)
TF = {}
for foot in A0:
    good = {}
    for tau in V:
        n = [cell(foot, M, tau) for M in MS]
        good[tau] = all(a == 12 and b >= 10 for a, b, _ in n)
        for M, c in zip(MS, n):
            P(f"  {foot} tau {tau:g} {M:.0e}: {c[2]}")
        P(f"{foot} tau {tau:g}: {'FORMS' if good[tau] else 'does not form' if all(a == 12 for a, *_ in n) else 'NOT COMPLETE'}")
    TF[foot] = max([t for t in V if all(good[u] for u in V if u <= t)], default=None)
    for tau in (.25, 8., 16., 32.):
        P(f"  no vote, {foot} tau {tau:g} 1e10: {cell(foot, 1e10, tau)[2]}")
    P(f"T_F {foot}: {TF[foot]} Gyr\n")
    if TF[foot]:
        for tau in [2., TF[foot]] + [t for t in V if t > TF[foot]][:1]:
            for lab, lim, tag in (("j 0.2", "HUBBLE", "_j0.2"), ("RISING", "RISING", ""), ("twice the sheets", "HUBBLE", "_x2")):
                P(f"  check {foot} tau {tau:g} 1e10 {lab}: {cell(foot, 1e10, tau, lim, tag)[2]}")
P()
for foot in A0:
    for tau in (1., 4.):
        for M in MS:
            P(f"  no vote, {foot} y0 0.08 tau {tau:g} {M:.0e}: {cell(foot, M, tau, 'HUBBLE', '_y08', .08)[2]}")
g = open(os.path.join(HERE5, "heq5_pass_grade.out")).read() if os.path.exists(os.path.join(HERE5, "heq5_pass_grade.out")) else ""
m = re.search(r"2700 km/s, cells x1.00.*\n  T_B = (\S+)", g)
TB = float(m[1]) if m and m[1] != "none" else None
for foot in A0:
    f = TF[foot]
    w = "NO WINDOW" if f is None or TB is None or TB > f else "WINDOW" + (", NARROW" if f / TB < 2 else "") + f", width {f / TB:g}"
    P(f"LANE {foot}: T_F {f}, T_B {TB}: {w}")
open(os.path.join(HERE5, "heq5_grade.out"), "w").write("\n".join(out) + "\n")
