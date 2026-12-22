# CSW rule text (FROZEN_CRITERIA.md, c8755525eb), exec'd after the record's zn1 definitions (as CFF1's cff1_rule.py). Needs CSW = {"side", "f", "surf"}.
# side: "ref" cluster rule; "r6" rule 6 below the switch (law inside R_3, reference outside, total kept); "law" law at every radius; "twin" r6 with
# a0 x 10; "auto" picks r6 when v200 <= f v*(z). Units: kg, m. NOT ADOPTED. kappa = 1/2, 5.41 and L* FITTED; cold dark energy, never a particle.
_CSW_A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; _CSW_G = 6.674e-11; _CSW_KPC = 3.0856775814913673e19; CSW_LOG = []; _CSW_ORIG = zn1_fn
def csw_law(Mr, r, a0): return Mr * (np.sqrt(0.25 + a0 * r * r / (_CSW_G * np.maximum(Mr, 1.0))) - 0.5)
def zn1_fn(foot, tag, pp, z):
    f = _CSW_ORIG(foot, tag, pp, z); side = CSW["side"]
    if side == "ref": return f
    M, R2, thr = zn1_m200_fs(pp["Mb"], z)
    if M is None: CSW_LOG.append(dict(none=1, foot=foot, z=float(z), xc=int("R500" not in pp))); return f
    H = math.sqrt(8 * math.pi * _CSW_G / 3 * thr / 200); v = (10 * _CSW_G * H * M) ** (1 / 3); vs = _CSW_A0[foot] / (10 * 6.41 * H); lM = math.log10(M / (1 + NAT_RRAT) / 1.98892e30)
    e = dict(foot=foot, z=float(z), ratio=v / vs, lMb=lM, xc=int("R500" not in pp)); CSW_LOG.append(e)
    if side == "auto" and CSW.get("vc"):                       # a cooling ceiling: constant law speed (G a0 M_b)^(1/4), km/s, instead of f v*(z)
        if (_CSW_G * _CSW_A0[foot] * M / (1 + NAT_RRAT)) ** 0.25 / 1e3 > CSW["vc"][foot]: return f
    elif side == "auto" and v > CSW["f"] * vs: return f
    a0 = _CSW_A0[foot] * (10 if side == "twin" else 1); rta = float(pp["rta"]); law = lambda r: csw_law(np.interp(r, RM, pp["Mb"]), r, a0)
    if side == "law": return lambda r: law(np.minimum(np.asarray(r, float), rta))
    T = CSW["surf"]; row = [np.interp(lM, T["lM"], q) for q in T[foot]]; R = min(float(np.interp(z, T["z"], row)) * _CSW_KPC, rta); Ct = float(f(rta))
    if float(law(R)) > Ct:                                     # the law would need more than the share inside R_3: stop where the share is used up
        a, b = 1e-3 * R, R
        for _ in range(80): m = math.sqrt(a * b); a, b = (m, b) if float(law(m)) < Ct else (a, m)
        R = a
    Cl, Cr = float(law(R)), float(f(R)); t = max(0.0, (Ct - Cl) / (Ct - Cr)) if Ct > Cr else 0.0; e.update(R3_kpc=R / _CSW_KPC, R200_kpc=R2 / _CSW_KPC, t=t, law_over_ref=Cl / Cr, cons=float(Cl + t * (Ct - Cr)) / Ct - 1)
    def g(r):
        r = np.minimum(np.asarray(r, float), rta); return np.where(r <= R, law(np.minimum(r, R)), Cl + t * (f(r) - Cr))
    e["g"] = g if CSW.get("keep") else None; return g
