"""Shared: a sample made ready for the fit (held masses, cells, table), with or without its speeds."""
from s5_profile import *
from core import *
WG = dict(np.load(os.path.join(CACHE, "weigh.npz")))
_pf = os.path.join(CACHE, "prof.npz")
PF = dict(np.load(_pf)) if os.path.exists(_pf) else {}
# km/s, error of a pair's speed difference (SDSS against DESI: robust sd 13.8 for one of each; so about 14 DESI-DESI, 20 SDSS-SDSS)
EP = dict(A=18., B=14., C=20., O=20., W=18., M=18., D=20., E=20.)


def Wh(vd, m, foot, tag="main", draw=None):
    s = WG["sig"][0] + WG["sig"][1]*(np.log10(vd) - 2.3)
    B = WG[tag + "_" + foot] if draw is None else WG[tag + "_" + foot + "_b"][draw]
    q = m - 11
    return np.exp(np.stack([np.ones_like(s), s, q, s*s, s*q, q*q], -1) @ B)


def meanW(m, foot, tag="main", iso=1.0):
    """hosts without a central speed: mean over the loneliest hosts of A at their mass"""
    return np.polyval(WG["mean%.1f_%s_%s" % (iso, tag, foot)], m - 11)**2


def held(nm, vd, m, foot, tag="main", gas=.9, comp_=.05, iso=1.0, one=None):
    if one is not None:
        return np.full(len(m), one) + gas + comp_
    up = 0.
    if os.environ.get("LDR3_WAGAIN"):      # star masses raised with redshift: the weighed galaxies are near (median z 0.065), so theirs fall by 0.04 dex and W rises
        up = -.04
        m = m - up
    w = Wh(np.where(np.isfinite(vd), vd, 200.), m, foot, tag) if nm != "B" else meanW(m, foot, tag, iso)
    if nm in "DE":                        # hosts of B have no central speed
        w = np.where(np.isfinite(vd), w, meanW(m, foot, tag, iso))
    return w*10**(-up) + gas + comp_


def ready(nm, foot, prof="break", tag="main", gas=.9, one=None, beta=0., law=None, **kw):
    kw.setdefault("limit", "p90")
    s = pick(nm, **kw)
    s["hid"] = tie(s["h"])
    s["H"] = held(nm, s["vd"], s["m"], foot, tag, gas, one=one, iso=.7 if kw.get("iso") == .7 else 1.0)
    s["c"] = cells(s["R"], s["m"], CUT[nm])
    if isinstance(prof, str) and prof == "bymass":
        t = np.digitize(s["m"], CUT[nm])
        s["TT"] = np.zeros((len(s["R"]), len(LM)), "f4")
        p = None
        for i in range(3):
            s["TT"][t == i] = rows(table(tuple(PF["%s%d" % (nm, i)]), A0[foot], beta, law=law), s["R"][t == i])
    else:
        p = prof if not isinstance(prof, str) else tuple(PF[nm] if prof == "break" else PF["one_" + nm])
        s["TT"] = rows(table(p, A0[foot], beta, law=law), s["R"])
    s["p"] = p
    s["e2"] = EP[nm]**2
    return s


def run(s, x, **k):
    return fit(x, s["m"], s["H"], s["hid"], s["TT"], s["c"], k.pop("e2", s["e2"]), **k)
