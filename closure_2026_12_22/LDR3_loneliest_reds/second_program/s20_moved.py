"""Step 20 (final look): the empty test. Pairs whose speed difference is moved by 6000 km/s, up and down: no companion can be there, so the program must find almost none.
The law's bump is held at level 0.76, slope 0; only the floor in the 12 cells is free. E's file ends at z 0.012 and 0.175: a side is used only where the whole moved window is inside.
Only counts and shares are printed. usage: s20_moved.py samples"""
from real import *
P = Log("s20_" + sys.argv[1])


def share(nm, ft, side):
    s = ready(nm, ft, window=False)
    if side == 0:
        s = ready(nm, ft)
    v = np.load(os.path.join(CACHE, "dv_%s.npz" % fsv(s["sv"])))["V"][s["k"]] - 6000.*side
    k = np.abs(v) < 2000
    if nm == "E" and side:
        z = s["z"]
        k &= (z - 8000./C*(1 + z) > ZLIM[0]) if side < 0 else (z + 8000./C*(1 + z) < ZLIM[1])
    # hosts whose window is open
    hz = raw("sdss" if nm == "C" else "desi")[0]["z"][s["hosts"]]
    no = len(hz) if not (nm == "E" and side) else ((hz - 8000./C*(1 + hz) > ZLIM[0]) if side < 0 else (hz + 8000./C*(1 + hz) < ZLIM[1])).sum()
    x, m, H, TT, c = v[k], s["m"][k], s["H"][k], s["TT"][k], s["c"][k]
    w = 1./np.bincount(tie(s["h"][k]))[tie(s["h"][k])]
    lm = np.clip((np.log10(.76*H) + m - LM[0])/.05, 0, len(LM) - 1.001)
    j = lm.astype(int)
    f_ = lm - j
    i = np.arange(len(x))
    s2 = np.exp(2*((1 - f_)*TT[i, j] + f_*TT[i, j + 1])) + s["e2"]
    g = np.exp(-x*x/2/s2)/(np.sqrt(2*np.pi*s2)*erf(V/np.sqrt(2*s2)))
    f = solve_f(g, w, c, np.full(12, .5), 12)
    q = (1 - f[c])*g/((1 - f[c])*g + f[c]/(2*V))
    gain = (w*np.log((1 - f[c])*g*2*V + f[c])).sum()
    return len(x), no, (w*q).sum()/w.sum(), q.sum(), gain, (np.abs(x) < 300).sum()


for nm in sys.argv[1]:
    for ft in FEET:
        for side, t in ((0, "in place"), (1, "moved by +6000"), (-1, "moved by -6000")):
            n, no, sh, q, g, inn = share(nm, ft, side)
            P("%s %-9s %-15s: hosts open %5d, pairs %5d, inside 300 km/s %5d (a flat floor gives %.0f); companions found %6.1f, share of the weight %.3f; gain of ln likelihood over a flat floor %.1f" % (nm, ft, t, no, n, inn, n*.15, q, sh, g))
