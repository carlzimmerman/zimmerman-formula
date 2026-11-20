# GLC2 frozen rules (CANDIDATES_FROZEN.md), candidate G2 STAR-CLOSURE (NOT ADOPTED), on the record's cluster-path cold function zn1_fn ("fs").
# Exec'd into a namespace holding the record's zn1 definitions. Needs CAG_CFG = {"mode": "off" | "LAM", "fs": f*, "sc": f*_XCOP, "mut": bool}.
# lambda = max(1, s / s_c), s = f* / (1 + f*); cold = lambda x record cold (MUTATE: max((2 - lambda) x record cold, 0)).
# kappa = 1/2 and X FITTED; cold dark energy is a gravitating field component, never a particle; not theory closed.
CAG_STAT = []
def glc2_lambda(fs, sc):
    fs = float(fs); sc = float(sc); return max(1.0, (fs / (1.0 + fs)) / (sc / (1.0 + sc)))
def cag_apply(f, foot, pp, z):
    md = CAG_CFG["mode"]; info = dict(mode=md, foot=foot)
    if md == "off": g = f; lam = 1.0
    elif md == "LAM":
        lam = glc2_lambda(CAG_CFG["fs"], CAG_CFG["sc"]); m = (2.0 - lam) if CAG_CFG.get("mut") else lam; m = max(m, 0.0)
        g = (lambda r, f=f, m=m: m * f(r))
    else: raise ValueError(md)
    info["lam"] = lam; CAG_STAT.append(info); return g
_CAG_ORIG = zn1_fn
def zn1_fn(foot, tag, pp, z):
    f = _CAG_ORIG(foot, tag, pp, z)
    if ZN1_MODE != "fs": return f
    return cag_apply(f, foot, pp, z)
