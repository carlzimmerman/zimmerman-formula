"""OCL2, after the reading. python3 -B -W ignore ocl2_after.py <canonical|alt> <row2|dr3|dwarfs|far> -> ocl2_after_<part>_<footing>.out
row2: the starred row 'errors below 2 km/s', which the frozen page asks for and ocl2_read.py left out.   dr3: OCL1's odd sample (Gaia DR3, small clusters), with and without the offset between giants and dwarfs.   dwarfs: without the giants, and what the share of doubles does.   far: what the clusters beyond 500 pc hold."""
import sys; ft, what = sys.argv[1], sys.argv[2]; sys.argv = ["ocl2_read.py", ft, "none"]; src = open("ocl2_read.py").read(); exec(src[:src.index('if part == "main":')])
T._T.clear()
if what == "row2": ct = dict(emax=2.); u, j = sel(**ct); show("* errors below 2 km/s", u, j, reading(u, j, off=OFF, n=80, cut=ct))
elif what == "dr3":
    S["RV"], S["e"], S["bad"], S["orbit"], S["gof"], S["ruwe4"] = m["RV"], m["e_RV"], 0 * m["RV"], 0 * m["RV"], 0 * m["RV"], 0 * m["RV"] + 1
    for need, em in ((8, 1.5), (5, 1.)):
        o3, n3 = trend(C, m, S, V, emax=em); ct = dict(emax=em, need=need); u, j = sel(**ct); say(f"Gaia DR3, errors below {em}, {need} stars or more; offsets from the big clusters", " ".join(f"{x:+.2f}" for x in o3), "| giants among the small clusters' stars", int(sum((looks(C, m, q) == 5).sum() for q in j)), "of", sum(map(len, j)))
        show("   offsets left in, small clusters alone", u, j, reading(u, j, n=80, cut=ct, alone=True)); show("   offsets left in", u, j, reading(u, j, n=80, cut=ct)); show("   offsets taken out", u, j, reading(u, j, off=o3, n=80, cut=ct))
elif what == "dwarfs":
    m["RV_"] = S["RV"].copy(); S["RV"] = np.where(looks(C, m, np.arange(len(m["c"]))) == 5, np.nan, S["RV"]); ct = dict(emax=1.); u, j = sel(**ct); _big.clear()
    show("no giants, offsets taken out", u, j, reading(u, j, off=OFF, n=80, cut=ct)); _big.clear(); show("no giants, no offsets at all", u, j, reading(u, j, n=80, cut=ct)); show("no giants, no offsets, small clusters alone", u, j, reading(u, j, n=80, cut=ct, alone=True)); _big.clear()
    B_ = Line(groups(u, j, OFF), New(C["MassJ"][u], C["r50Jpc"][u]), law(C["MassJ"][u], C["r50Jpc"][u]))
    for f0 in (.1, .2, .3, .4, .5, .6): pr = np.full((len(T.FF), len(B_.kk)), -1e9); pr[int(round(f0 * 10))] = 0; B_.prior = pr; say(f"   no giants, small clusters alone, share of doubles held at {f0:.1f}: A {B_.best()['A']:+.2f}, law against OCL1's speed {B_.ratio(ASKY[ft], 1.):+.1f}, log chance of this share {np.log(np.exp(B_.Q.sum(0) - B_.Q.sum(0).max())[:, :, int(round(f0 * 10))].sum()):+.1f}")
else:
    i = np.flatnonzero(C["dist50"][U] >= 500); g = groups(U[i], [J[t] for t in i], OFF)
    for t, (v, e) in zip(i, g): x = v - np.median(v); c = U[t]; say(f"{C['Name'][c]:22s} {C['dist50'][c]:.0f} pc, {10 ** (C['logAge50'][c] - 6):.0f} million years, {C['MassJ'][c]:.0f} suns | law {10 ** law(C['MassJ'][c:c + 1], C['r50Jpc'][c:c + 1])[0]:.2f} km/s | speeds less the middle:", " ".join(f"{a:+.1f}({b:.1f})" for a, b in sorted(zip(x, e))))
T.save(f"ocl2_after_{what}_{ft}.out")
