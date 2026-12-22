# CFF1 rule text (FROZEN_CRITERIA.md, commit 019b748252), exec'd after the record's zn1 definitions: cold = lambda(x) x the record's cold function,
# x = lg baryons (M_sun) inside the record's fair-share radius R2. Needs CFF = {"nodes": [...], "lam": [...], "log": bool}. NOT ADOPTED.
# kappa = 1/2, 5.41 and L* FITTED; cold dark energy is a gravitating field component, never a particle.
CAG_STAT = []
def cff_x(pp, z):
    M, R, t = zn1_m200_fs(pp["Mb"], z); return None if M is None else math.log10(M / (1 + NAT_RRAT) / MSUNE)
_CFF_ORIG = zn1_fn
def zn1_fn(foot, tag, pp, z):
    f = _CFF_ORIG(foot, tag, pp, z)
    if ZN1_MODE != "fs": return f
    x = cff_x(pp, z); l = float(np.interp(CFF["nodes"][0] if x is None else x, CFF["nodes"], CFF["lam"]))
    if CFF.get("log"): CAG_STAT.append([int("R500" not in pp), foot, round(float(z), 5), None if x is None else round(x, 4), l])
    if CFF.get("layout") == 2:                                 # ADDENDUM_A1: the record's cold function for l times the baryons
        if l <= 0: return lambda r: 0.0 * np.asarray(r, float)
        return _CFF_ORIG(foot, tag, dict(pp, Mb=pp["Mb"] * l, Mfair=pp["Mfair"] * l, rta=pp["rta"] * l ** (1 / 3)), z)
    return (lambda r, f=f, l=l: l * f(r))
