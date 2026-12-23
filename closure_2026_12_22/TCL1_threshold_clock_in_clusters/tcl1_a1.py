"""TCL1 addendum A1 (ad27f16cc3): K at 100 kpc over the K that form B's law gives at rest round the same gas and stars. A halo that lasts cannot have more.
  python3 -W ignore -B tcl1_a1.py check | real | MUTATE     -> tcl1_a1_check.out, tcl1_a1.out / .json, tcl1_a1_MUTATE.out (exit 1)
Same clusters, draws, errors, words and rows as tcl1.py. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import sys, math, json; sys.dont_write_bytecode = True
import numpy as np, tcl1 as T1
from tcl1 import O, G, X, A0, FT, ND, HERE, method, joint, word, P, LG
END = "TCL1 A1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
KL = lambda b: (-b + np.sqrt(b * b + 4 * b)) / 2
def one(Mt, Mb, a0, r):
    """Mt whole, Mb ordinary mass (rows: draws); ln of K over K_law at r"""
    K = O.at(Mt - Mb, r) * G / (a0 * r * r); b = np.maximum(O.at(Mb, r), 1.) * G / (a0 * r * r); return np.log(np.maximum(K, .05) / KL(b))
def xcop(C, a0, r, names=O.NAMES, st=1., mf=1., law=False, seed=11):
    o = []
    for i, n in enumerate(names):
        c = C[n]; rng = np.random.default_rng(seed + i); fm, fg, fs = O.draws(c, rng, ND); b0 = np.atleast_2d(c["gas"] + st * c["star"]); bb = np.atleast_2d(c["gas"]) * fg + st * np.atleast_2d(c["star"]) * fs
        M0 = np.atleast_2d(c["M"] * mf) if not law else X ** 2 * O.law(G * b0 / X ** 2, a0) / G; M = np.atleast_2d(c["M"] * mf) * fm if not law else M0 * fm
        k0 = one(M0, b0, a0, r)[0]; k = one(M, bb, a0, r); o.append((k0, k.std(), O.at(M0, r)[0] / max(O.at(M0 - b0, r)[0], 1e10)))
    return np.array(o).T
def clash(T, a0, r, st=1., mf=1., law=False, seed=31):
    o = []
    for i, n in enumerate(sorted(k for k in T if not any(m in k.upper().replace(" ", "") for m in O.MERGERS))):
        t = T[n].copy(); t[1] = t[1] + math.log10(st); t[2] = t[2] + math.log10(mf); g0, M0 = O.clash_fields(t, a0, newton=True); g, M = O.clash_fields(t, a0, np.random.default_rng(seed + i), ND, True)
        t0, t1 = X ** 2 * g0 / G, X ** 2 * g / G; b0, b1 = t0 - M0, t1 - M
        if law: t0 = X ** 2 * O.law(G * b0 / X ** 2, a0) / G; t1 = t0 * t1 / (X ** 2 * g0 / G)
        k0 = one(t0, b0, a0, r)[0]; k = one(t1, b1, a0, r); o.append((k0, k.std(), O.at(t0, r)[0] / max(O.at(t0 - b0, r)[0], 1e10)))
    return np.array(o).T
if __name__ == "__main__":
    md = sys.argv[1]; C = O.load(); CN = O.load(col="M_NFW"); T = O.clash()
    if md in ("check", "MUTATE"):
        bad = 0
        for f in FT:
            a, b = method(xcop(C, A0[f], 100., law=True)), method(clash(T, A0[f], 100., law=True)); J = joint(a, b); w = word(a, b, J[0]); ok = abs(a[0]) < .02 and abs(b[0]) < .02 and w == "WINDOW"; bad += not ok
            if md == "check": P(f"{'PASS' if ok else 'FAIL'} {f}: halos resting exactly on the law round the real gas and stars: mean k {a[0]:+.4f} and {b[0]:+.4f}, C {J[0]:.2f}: {w}")
            else: P(f"{f}: halos that rest on the law: {w}; SHUT is refused: exit 1")
        P(END); open(HERE + ("/tcl1_a1_check.out" if md == "check" else "/tcl1_a1_MUTATE.out"), "w").write("\n".join(LG) + "\n"); sys.exit(1 if md == "MUTATE" or bad else 0)
    assert "FAIL" not in open(HERE + "/tcl1_a1_check.out").read(); J_ = {}
    for f in FT:
        a0 = A0[f]; xa, cb = xcop(C, a0, 100.), clash(T, a0, 100.); a, b = method(xa), method(cb); J = joint(a, b); w = word(a, b, J[0])
        P(f"\n{f}: X-COP mean ln(K/K_law) {a[0]:.3f} +- {a[3]:.3f} (own {a[1]:.3f}, common {a[2]:.3f}): {a[0] / a[3]:.1f} errors, {math.exp(a[0]):.2f} times the law's, {a[4]} of {a[5]} above by 2 own errors"); P(f"   CLASH mean {b[0]:.3f} +- {b[3]:.3f} (own {b[1]:.3f}, common {b[2]:.3f}): {b[0] / b[3]:.1f} errors, {math.exp(b[0]):.2f} times, {b[4]} of {b[5]}"); P(f"   joined: C = {J[0]:.2f} (ln {J[1]:.3f} +- {J[2]:.3f}), {math.exp(J[1]):.2f} times what a lasting halo can hold: {w}"); rows = {}
        def row(n, x, y, ce=.2, sh=False, need=None): p, q = method(x, ce), method(y, ce); j = joint(p, q, sh); rows[n] = (j[0], word(p, q, j[0], need=need), p[0] / p[3], q[0] / q[3], p[4], p[5], q[4], q[5])
        for r in (50., 150., 200.): row(f"radius {r:g} kpc", xcop(C, a0, r), clash(T, a0, r))
        row("stars twice as heavy (CLASH: all ordinary matter 1.2 times)", xcop(C, a0, 100., st=2.), clash(T, a0, 100., st=1.2)); row("all masses 20 per cent lower", xcop(C, a0, 100., mf=.8), clash(T, a0, 100., mf=.8)); row("without A2319", xcop(C, a0, 100., [n for n in O.NAMES if n != "A2319"]), cb, need=(9, 12)); row("seven with measured stars", xcop(C, a0, 100., O.STARS), cb, need=(6, 12)); row("M_NFW for M_FORW", xcop(CN, a0, 100.), cb); row("common error 0.3", xa, cb, ce=.3); row("one common error for both", xa, cb, sh=True)
        for n, z in rows.items(): P(f"   row {n:58s} C {z[0]:5.2f} {z[1]:12s} (X-COP {z[2]:.1f}, {z[4]} of {z[5]}; CLASH {z[3]:.1f}, {z[6]} of {z[7]}){'  <- turns it' if z[1] != w else ''}")
        fr = [n for n, z in rows.items() if z[1] != w]; P(f"   WORD {f}: a lasting halo: {w}{', FRAGILE (' + '; '.join(fr) + ')' if fr else ''}"); J_[f] = dict(C=J[0], ln=J[1], err=J[2], word=w, fragile=fr, rows={n: list(z) for n, z in rows.items()}, xcop=xa.tolist(), clash=cb.tolist())
        for r in (200., 500.): p = method(xcop(C, a0, r)); P(f"   no vote: X-COP at {r:g} kpc {math.exp(p[0]):.2f} times ({p[0] / p[3]:.1f} errors)")
        z = [xcop(C, a0, C[n]["R500"], [n])[0, 0] for n in O.NAMES]; P(f"   no vote: X-COP at R500 {math.exp(np.mean(z)):.2f} times"); P("   no vote: per cluster at 100 kpc, times the law's: " + " ".join(f"{n} {math.exp(k):.2f}" for n, k in zip(O.NAMES, xa[0])) + " | CLASH " + " ".join(f"{math.exp(k):.2f}" for k in cb[0]))
        for K in (.9, .99): bb = .7; g = (K / (1 - K) - K - bb) * a0; P(f"   no vote: a core at K = {K} with b = 0.7 is pushed out at {g / a0:.0f} a0; from rest it doubles a radius of 100 kpc in about {math.sqrt(2 * 100 / g) * .9778:.3f} Gyr")
    json.dump(J_, open(HERE + "/tcl1_a1.json", "w"), indent=0); P("\n" + END); open(HERE + "/tcl1_a1.out", "w").write("\n".join(LG) + "\n")
