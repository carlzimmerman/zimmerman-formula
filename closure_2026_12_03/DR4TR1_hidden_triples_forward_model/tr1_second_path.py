#!/usr/bin/env python3
"""DR4TR1 second path (criteria section 7): the central population's gamma-hat excess on the 7,416-pair 250 pc catalogue, written
anew: own wide-orbit draw (thermal e, own Kepler solver, orbit scaled to each pair's observed projected separation), own inner-orbit
draw and photocentre motion (analytic Keplerian positions on 70 epochs over 5.5 yr, own along-scan least squares for position and
proper motion), own resolved / ipd / cut-13 rules, unconditioned mocks with Gaussian proper-motion noise from each star's errors,
SI units throughout. Shared with the main path only as inputs: the catalogue, the builder's mass-luminosity relation, H4's RUWE
calibration tables (RUWE_0 and sigma_eff by G, D_N) and the frozen gamma-hat fit.
  caffeinate -i nice -n 17 python3 -I -B tr1_second_path.py [--R 32]
POST HOC, information only. kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.
No line here says data confirm, support or rule out a theory.
"""
import sys
sys.dont_write_bytecode = True
import argparse, json, os, time
import multiprocessing as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE)
import tr1_core as T  # noqa: E402  (only model(): H4's calibration tables)
sys.path.pop(0)
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_03/DR4BF1_bright_versus_faint_pairs"))
import bf1_common as C  # noqa: E402
sys.path.pop(0)
H, wbp = C.H, C.wbp
GSI = 6.67430e-11
MSUN_SI = 1.98847e30
AU_SI = 1.495978707e11
YR_SI = 365.25 * 86400.0
PC_SI = 3.0856775814913673e16
MAS = np.pi / (180 * 3600 * 1000)
SEED = 20261225000
GL = {}


def kepler(Mm, e):
    E = Mm.copy()
    for _ in range(50):
        E = E - (E - e * np.sin(E) - Mm) / (1 - e * np.cos(E))
    return E


def rot_basis(rng, n):
    inc = np.arccos(rng.uniform(-1, 1, n)); Om = rng.uniform(0, 2 * np.pi, n); w = rng.uniform(0, 2 * np.pi, n)
    cO, sO, cw, sw, ci, si = np.cos(Om), np.sin(Om), np.cos(w), np.sin(w), np.cos(inc), np.sin(inc)
    Pv = np.stack([cO * cw - sO * sw * ci, sO * cw + cO * sw * ci, sw * si], 1)
    Qv = np.stack([-cO * sw - sO * cw * ci, -sO * sw + cO * cw * ci, cw * si], 1)
    return Pv, Qv


def wide_velocity(rng, s_m, Mt_kg):
    """relative sky-plane velocity (m/s, 2 components) of a thermal-e orbit scaled to projected separation s_m."""
    n = len(s_m)
    e = np.sqrt(rng.random(n))
    E = kepler(rng.uniform(0, 2 * np.pi, n), e)
    x, y = np.cos(E) - e, np.sqrt(1 - e ** 2) * np.sin(E)
    Pv, Qv = rot_basis(rng, n)
    r = x[:, None] * Pv + y[:, None] * Qv                       # units of a
    a = s_m / np.hypot(r[:, 0], r[:, 1])
    nmean = np.sqrt(GSI * Mt_kg / a ** 3)
    Edot = nmean / (1 - e * np.cos(E))
    vx, vy = -np.sin(E) * Edot * a, np.sqrt(1 - e ** 2) * np.cos(E) * Edot * a
    v = vx[:, None] * Pv + vy[:, None] * Qv
    return v[:, :2]


def mg_ext(m):
    m = np.asarray(m, float)
    out = np.where(m >= 0.232, wbp.MG_of_mass(np.maximum(m, 0.232)), wbp.MG_of_mass(0.232) + 4.8 * np.log(0.232 / np.maximum(m, 1e-6)))
    return np.where(m < 0.075, np.inf, out)


def inner(rng, M, Gmag, d_pc, s_au):
    """central population (criteria section 1), photocentre proper motion (mas/yr, 2), residual variance (mas^2), blend dG, Mc, fail."""
    mod = T.model()
    n = len(M)
    f = np.minimum(np.interp(M, [0.6, 0.8], [0.27, 0.46]), 1.0)
    has = rng.random(n) < f
    P_yr = 10 ** rng.normal(5.03, 2.28, n) / 365.25
    q = rng.uniform(0.1, 1.0, n)
    e = np.where(P_yr * 365.25 < 12, 0.0, rng.uniform(0, 0.9, n))
    a_au = (P_yr ** 2 * M * (1 + q)) ** (1 / 3)
    has &= a_au < s_au / 3
    pm = np.zeros((n, 2)); var = np.zeros(n); dG = np.zeros(n); fail = np.zeros(n, bool)
    i = np.flatnonzero(has)
    m = len(i)
    Pv, Qv = rot_basis(rng, m)
    M0 = rng.uniform(0, 2 * np.pi, m)
    t = rng.uniform(0, 5.5, (m, 70)); psi = rng.uniform(0, np.pi, (m, 70))
    E = kepler(M0[:, None] + 2 * np.pi * t / P_yr[i, None], e[i, None] * np.ones((1, 70)))
    x, y = np.cos(E) - e[i, None], np.sqrt(1 - e[i, None] ** 2) * np.sin(E)
    east = x * Pv[:, None, 0] + y * Qv[:, None, 0]
    north = x * Pv[:, None, 1] + y * Qv[:, None, 1]
    Mc = q[i] * M[i]
    MGv = Gmag[i] - 5 * np.log10(d_pc[i] / 10)
    MGc = mg_ext(Mc)
    lr = np.where(np.isfinite(MGc), 10 ** (-0.4 * (MGc - MGv)), 0.0)
    a_mas = a_au[i] / d_pc[i] * 1000.0
    Em = kepler(M0 + 2 * np.pi * 2.75 / P_yr[i], e[i])
    xm, ym = np.cos(Em) - e[i], np.sqrt(1 - e[i] ** 2) * np.sin(Em)
    rho = a_mas / 1000 * np.hypot(xm * Pv[:, 0] + ym * Qv[:, 0], xm * Pv[:, 1] + ym * Qv[:, 1])
    res = rho >= 1.2
    fac = np.where(res, -q[i] / (1 + q[i]), lr / (1 + lr) - q[i] / (1 + q[i]))
    wobs = (east * np.sin(psi) + north * np.cos(psi)) * (a_mas * fac)[:, None]
    tc = t - 2.75
    X = np.stack([np.sin(psi), np.cos(psi), tc * np.sin(psi), tc * np.cos(psi)], -1)
    sol = np.array([np.linalg.lstsq(X[j], wobs[j], rcond=None)[0] for j in range(m)]) if m else np.zeros((0, 4))
    resid = wobs - np.einsum("nki,ni->nk", X, sol) if m else np.zeros((0, 70))
    pm[i] = sol[:, 2:4]
    var[i] = (resid ** 2).sum(1) / 66.0
    G2 = MGc + 5 * np.log10(d_pc[i] / 10)
    dG[i] = np.where(res, 0.0, -2.5 * np.log10(1 + lr))
    Gb = Gmag + dG
    exc = var / mod.sig_eff(Gb) ** 2
    ruwe = np.sqrt(mod.ruwe0(Gb, rng.standard_normal(n)) ** 2 + exc)
    fail = (ruwe >= 1.4) | (exc > mod.D_N)
    fail[i] |= ((rho >= 0.15) & (rho < 1.2) & (G2 - Gmag[i] < 4)) | (res & (G2 < 20))
    Mcf = np.zeros(n); Mcf[i] = Mc
    return pm, dG, Mcf, fail, has


def realisation(k):
    c, st = GL["c"], GL["star"]
    n = len(c["d_pc"])
    rng = np.random.default_rng([SEED, k])
    d = c["d_pc"]; s_au = c["sep_kAU"] * 1e3
    M1, M2 = c["M1_msun"], c["M2_msun"]
    G1, G2 = st["phot_g_mean_mag1"], st["phot_g_mean_mag2"]
    # inner companions first (redraw until both stars pass, at most 25 rounds)
    pm1, dG1, Mc1, f1, h1 = inner(rng, M1, G1, d, s_au)
    pm2, dG2, Mc2, f2, h2 = inner(rng, M2, G2, d, s_au)
    for _ in range(25):
        bad = np.flatnonzero(f1 | f2)
        if not len(bad):
            break
        a = inner(rng, M1[bad], G1[bad], d[bad], s_au[bad]); b = inner(rng, M2[bad], G2[bad], d[bad], s_au[bad])
        pm1[bad], dG1[bad], Mc1[bad], f1[bad], h1[bad] = a
        pm2[bad], dG2[bad], Mc2[bad], f2[bad], h2[bad] = b
    u = rng.standard_normal((n, 2, 2))
    noise = np.stack([u[:, 0, 0] * st["pmra_error1"] - u[:, 1, 0] * st["pmra_error2"],
                      u[:, 0, 1] * st["pmdec_error1"] - u[:, 1, 1] * st["pmdec_error2"]], 1)   # mas/yr
    s_m = s_au * AU_SI
    out = {}
    for lab, Mt_true, add, g1, g2 in (("N", M1 + M2, 0.0, G1, G2), ("C", M1 + M2 + Mc1 + Mc2, pm1 - pm2, G1 + dG1, G2 + dG2)):
        r2 = np.random.default_rng([SEED, k, 1])                  # the same wide orbits for both
        v = wide_velocity(r2, s_m, Mt_true * MSUN_SI)                      # m/s
        mu = v / (d * PC_SI)[:, None] / MAS * YR_SI + noise + add          # mas/yr
        vperp = np.hypot(mu[:, 0], mu[:, 1]) * MAS / YR_SI * d * PC_SI    # m/s
        Mph = wbp.mass_of_MG(g1 - 5 * np.log10(d / 10)) + wbp.mass_of_MG(g2 - 5 * np.log10(d / 10))
        vt = vperp / np.sqrt(GSI * Mph * MSUN_SI / s_m)
        gN = GSI * Mph * MSUN_SI / s_m ** 2
        ok = (Mph > 0.464) & (Mph < 4.31)
        out[lab] = {f: H.gamma_fit(gN, vt, f, np.random.default_rng([SEED, k, 2, i]), ok)[0] for i, f in enumerate(C.FOOTS)}
    return {f: out["C"][f] - out["N"][f] for f in C.FOOTS}, float(np.mean(np.r_[h1, h2]))


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--R", type=int, default=32); ap.add_argument("--out", required=True)
    a = ap.parse_args()
    t0 = time.time()
    c, star = C.load("250")
    GL.update(c=c, star=star)
    H.models(); T.model()
    with mp.get_context("fork").Pool(5) as P:
        raw = P.map(realisation, range(a.R))
    res = {}
    for f in C.FOOTS:
        x = np.array([r[0][f] for r in raw])
        res[f] = dict(mean=float(x.mean()), sem=float(x.std(ddof=1) / np.sqrt(len(x))), sd=float(x.std(ddof=1)))
    res["frac_star"] = float(np.mean([r[1] for r in raw])); res["R"] = a.R; res["wall_s"] = time.time() - t0
    json.dump(res, open(a.out, "w"), indent=1)
    print(json.dumps(res), flush=True)


if __name__ == "__main__":
    main()
