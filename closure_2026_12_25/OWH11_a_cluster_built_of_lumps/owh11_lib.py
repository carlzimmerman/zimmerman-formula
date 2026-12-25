"""OWH11 library: SZE1's program (its library is read, not copied) with one addition: bits that arrive in the halo of a galaxy have a price of their own, LPR, until they belong to the body's halo (FROZEN_CRITERIA.md, section 2). Each replaced place is found exactly once.
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; alpha by hand; footings never pooled."""
import os
import sys
sys.dont_write_bytecode = True
MY = os.path.dirname(os.path.abspath(__file__))
SZ = os.path.join(MY, "..", "..", "closure_2026_12_24", "SZE1_clusters_when_breaking_costs")
sys.path[:0] = [MY, SZ]
import owh11_paper as PA


def one(s, a, b):
    assert s.count(a) == 1, (s.count(a), a)
    return s.replace(a, b)


_s = open(os.path.join(SZ, "sze1_lib.py")).read()
for _a, _b in (('"/_external_data/sze1"', '"/_external_data/owh11"'), ("cl_sze1.dylib", "cl_owh11.dylib"), ("gal_sze1.dylib", "gal_owh11.dylib"),
               ("BEL[a_] * CNOW", "(BEL[a_] ? CNOW : LPR[a_])"), ("BEL[d_] * CNOW", "(BEL[d_] ? CNOW : LPR[d_])"),
               ("else UNB += m[i]; }", "else { UNB += m[i]; if (LPR[i] > 0) LBR += m[i]; } }"),
               ("COST = 0, PAIDM = 0;", "COST = 0, PAIDM = 0, LBR = 0;"), ("extern double HELD, UNB, COST, PAIDM;", "extern double HELD, UNB, COST, PAIDM, LBR; double LPR[NSH]; double *lpr_now(void) { return LPR; }"),
               ("HELD = UNB = COST = PAIDM = 0;", "HELD = UNB = COST = PAIDM = LBR = 0;")):
    _s = one(_s, _a, _b)
__file__, _f = os.path.join(SZ, "sze1_lib.py"), __file__
exec(compile(_s, "owh11: sze1_lib", "exec"))
__file__ = _f
NSHELL = 200000
for _x in NEW:
    _x.lpr_now.restype = C.POINTER(C.c_double)
STARS = dict(xcop=.15, clash=.15, group1=.35, group2=.35)
MASS = np.geomspace(1e9, 1e12, 61)
MASS = np.sqrt(MASS[1:] * MASS[:-1])
WEIGHT = MASS ** .9 * np.exp(-MASS / 1e11)
WEIGHT /= WEIGHT.sum()
GA = {f: Q.G * a * 3.0857e19 / 1e6 for f, a in PA.FT.items()}


def share(kind, z):
    D0 = .08 / 1.08 * PA.E(z)
    return min(1., STARS[kind] * (1 - D0) / D0 / PA.X)


def prices(foot, s, z=0., N=0., draw=1, n=NSHELL):
    """for n bits: 0 with odds 1 - s, else 3 (G a0 N)^(1/2) - y of the halo of a galaxy that came to rest at z (N > 0: of a halo of that calm mass)"""
    g = np.random.default_rng(1100 + draw)
    a, k, u = g.random(n) < s, g.choice(len(MASS), n, p=WEIGHT), g.random(n)
    p = np.zeros(n)
    if N > 0:
        M = N / 12.
        for _ in range(20):
            M *= N / PA.halo(M, PA.A[foot], z)[0]
        T_ = [PA.halo(M, PA.A[foot], z)] * len(MASS)
        k[:] = 0
    else:
        T_ = [PA.halo(M, PA.A[foot], z) for M in MASS]
    for i in np.unique(k):
        Nh, _, uu, y = T_[i]
        j = k == i
        p[j] = np.maximum(PA.ALPHA - np.interp(u[j], uu, y), 0) * np.sqrt(GA[foot] * Nh)
    return np.where(a, p, 0.)


def give(x, p):
    b = np.zeros(NSHELL)
    b[:len(p)] = p
    np.ctypeslib.as_array(x.lpr_now(), (NSHELL,))[:] = b


def lumpy(kind, foot, e, s=0., z=0., N=0., draw=1, p=None, **o):
    """SZE1's body; s: the share of its cold charge that arrives in galaxies' halos"""
    p = prices(foot, s, z, N, draw) if p is None else p
    give(NEW[0], p)
    d = cluster(kind, foot, e, **o)
    r, m = W5.LAST["r"], W5.LAST["m"]
    cf, q = arr(NEW[0], "cf_now", len(r)), p[:len(r)] > 0
    d["lump_calm"] = [float((m * cf)[q & (r < R)].sum() / max(m[q & (r < R)].sum(), 1e-9)) for R in (100., 300., 700.)]
    d["lump_share"], d["lbr"] = float(m[q].sum() / m.sum()), num(NEW[0], "LBR")
    return d
