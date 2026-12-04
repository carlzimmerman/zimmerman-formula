#!/usr/bin/env python3
"""DR4TD1 second path (criteria FROZEN_CRITERIA.md, 4efa3a75d1, section 6): the central companion model's D_UV, written anew.
Shared with the main path only as inputs: the two catalogues' raw parallaxes, angles, magnitudes and proper-motion errors
(through fa2_lib.load), the builder's mass-luminosity relation, H4's RUWE calibration tables (tr1_core.model()).
Own arithmetic for d, s, M, M_abs, g_N (SI); own cells (np.quantile edges on the pooled wide pools); unconditioned mocks;
own wide orbits (a copy of tr1_second_path.wide_velocity: thermal e, Kepler, scaled to the projected separation); own
companion draw and photocentre fit (a copy of tr1_second_path.inner with cut 12 removed and a vectorised least squares);
Gaussian proper-motion noise from each star's errors.  Per cell D = median(vtilde with companions) / median(vtilde without,
same orbits and noise) - 1; D_UV with weights 1 / (1 / n_U + 1 / n_V).  No data vtilde enters.
  caffeinate -i nice -n 17 python3 -I -B td1_second.py [--R 32]
POST HOC, information only.  kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import argparse, json, math, os, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_04", "DR4FA2_near_far_difference_replication"))
import fa2_lib as L  # noqa: E402  (load() only: catalogue columns)
sys.path.pop(0)
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_03", "DR4TR1_hidden_triples_forward_model"))
import tr1_core as T  # noqa: E402  (model() only: H4 calibration tables)
sys.path.pop(0)
wbp = L.wbp
GSI, MSUN_SI, AU_SI, YR_SI, PC_SI = 6.67430e-11, 1.98847e30, 1.495978707e11, 365.25 * 86400.0, 3.0856775814913673e16
MAS = np.pi / (180 * 3600 * 1000)
SEED2 = 20261204777
NEP = 70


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
    n = len(s_m)
    e = np.sqrt(rng.random(n))
    E = kepler(rng.uniform(0, 2 * np.pi, n), e)
    x, y = np.cos(E) - e, np.sqrt(1 - e ** 2) * np.sin(E)
    Pv, Qv = rot_basis(rng, n)
    r = x[:, None] * Pv + y[:, None] * Qv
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
    """central population; photocentre pm (mas/yr), blend dG, companion mass, fail (cuts 7, 8, 13; no cut 12), has."""
    mod = T.model()
    n = len(M)
    f = np.minimum(np.interp(M, [0.6, 0.8], [0.27, 0.46]), 1.0)
    has = rng.random(n) < f
    P_yr = 10 ** rng.normal(5.03, 2.28, n) / 365.25
    q = rng.uniform(0.1, 1.0, n)
    e = np.where(P_yr * 365.25 < 12, 0.0, rng.uniform(0, 0.9, n))
    a_au = (P_yr ** 2 * M * (1 + q)) ** (1 / 3)
    has &= a_au < s_au / 3
    pm = np.zeros((n, 2)); var = np.zeros(n); dG = np.zeros(n)
    i = np.flatnonzero(has)
    m = len(i)
    Pv, Qv = rot_basis(rng, m)
    M0 = rng.uniform(0, 2 * np.pi, m)
    t = rng.uniform(0, 5.5, (m, NEP)); psi = rng.uniform(0, np.pi, (m, NEP))
    E = kepler(M0[:, None] + 2 * np.pi * t / P_yr[i, None], e[i, None] * np.ones((1, NEP)))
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
    if m:
        Nm = np.einsum("nki,nkj->nij", X, X)
        b = np.einsum("nki,nk->ni", X, wobs)
        sol = np.linalg.solve(Nm, b[..., None])[..., 0]
        resid = wobs - np.einsum("nki,ni->nk", X, sol)
        pm[i] = sol[:, 2:4]
        var[i] = (resid ** 2).sum(1) / (NEP - 4.0)
    G2 = MGc + 5 * np.log10(d_pc[i] / 10)
    dG[i] = np.where(res, 0.0, -2.5 * np.log10(1 + lr))
    Gb = Gmag + dG
    exc = var / mod.sig_eff(Gb) ** 2
    ruwe = np.sqrt(mod.ruwe0(Gb, rng.standard_normal(n)) ** 2 + exc)
    fail = ruwe >= 1.4
    fail[i] |= ((rho >= 0.15) & (rho < 1.2) & (G2 - Gmag[i] < 4)) | (res & (G2 < 20))
    Mcf = np.zeros(n); Mcf[i] = Mc
    return pm, dG, Mcf, fail, has


def own_quantities(sm):
    rw, st = sm["raw"], sm["star"]
    d = 0.5 * (1000.0 / rw["p1"] + 1000.0 / rw["p2"])
    s_au = 1000.0 / rw["p1"] * rw["th"]
    M1 = wbp.mass_of_MG(rw["g1"] - 5 * np.log10(d / 10)); M2 = wbp.mass_of_MG(rw["g2"] - 5 * np.log10(d / 10))
    M = M1 + M2
    gN = GSI * M * MSUN_SI / (s_au * AU_SI) ** 2
    Mabs = np.maximum(rw["g1"], rw["g2"]) - 5 * np.log10(d / 10)
    return dict(d=d, s_au=s_au, M1=M1, M2=M2, M=M, lg=np.log10(gN), Mabs=Mabs, g1=rw["g1"], g2=rw["g2"],
                e1=(st["pmra_error1"], st["pmdec_error1"]), e2=(st["pmra_error2"], st["pmdec_error2"]))


def realisation(Q, ti, k):
    n = len(Q["d"])
    rng = np.random.default_rng([SEED2, ti, k])
    d, s_au, M1, M2 = Q["d"], Q["s_au"], Q["M1"], Q["M2"]
    pm1, dG1, Mc1, f1, _ = inner(rng, M1, Q["g1"], d, s_au)
    pm2, dG2, Mc2, f2, _ = inner(rng, M2, Q["g2"], d, s_au)
    for _ in range(25):
        bad = np.flatnonzero(f1 | f2)
        if not len(bad):
            break
        a = inner(rng, M1[bad], Q["g1"][bad], d[bad], s_au[bad]); b = inner(rng, M2[bad], Q["g2"][bad], d[bad], s_au[bad])
        pm1[bad], dG1[bad], Mc1[bad], f1[bad] = a[0], a[1], a[2], a[3]
        pm2[bad], dG2[bad], Mc2[bad], f2[bad] = b[0], b[1], b[2], b[3]
    u = rng.standard_normal((n, 2, 2))
    noise = np.stack([u[:, 0, 0] * Q["e1"][0] - u[:, 1, 0] * Q["e2"][0], u[:, 0, 1] * Q["e1"][1] - u[:, 1, 1] * Q["e2"][1]], 1)
    s_m = s_au * AU_SI
    out = {}
    for lab, Mt, add, g1, g2 in (("N", M1 + M2, 0.0, Q["g1"], Q["g2"]), ("C", M1 + M2 + Mc1 + Mc2, pm1 - pm2, Q["g1"] + dG1, Q["g2"] + dG2)):
        r2 = np.random.default_rng([SEED2, ti, k, 1])
        v = wide_velocity(r2, s_m, Mt * MSUN_SI)
        mu = v / (d * PC_SI)[:, None] / MAS * YR_SI + noise + add
        vperp = np.hypot(mu[:, 0], mu[:, 1]) * MAS / YR_SI * d * PC_SI
        Mph = wbp.mass_of_MG(g1 - 5 * np.log10(d / 10)) + wbp.mass_of_MG(g2 - 5 * np.log10(d / 10))
        out[lab] = vperp / np.sqrt(GSI * Mph * MSUN_SI / s_m)
    return out


def cell_D(cell, vN, vC, nc):
    D = np.full(nc, np.nan)
    for c in range(nc):
        a = vC[(cell == c) & (vC < 6)]; b = vN[(cell == c) & (vN < 6)]
        if len(a) >= 2 and len(b) >= 2:
            D[c] = np.median(a) / np.median(b) - 1
    return D


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--R", type=int, default=32)
    a = ap.parse_args()
    t0 = time.time()
    smp = L.load()
    T.model()
    Q = {t: own_quantities(smp[t]) for t in ("U", "V")}
    wide = {t: (Q[t]["s_au"] >= 2000) & (Q[t]["s_au"] < 30000) for t in Q}
    eg = np.quantile(np.concatenate([Q[t]["lg"][wide[t]] for t in Q]), np.arange(1, 6) / 6)
    ea = np.quantile(np.concatenate([Q[t]["Mabs"][wide[t]] for t in Q]), np.arange(1, 5) / 5)
    cell = {t: np.where(wide[t], np.searchsorted(eg, Q[t]["lg"], "right") * 5 + np.searchsorted(ea, Q[t]["Mabs"], "right"), -1) for t in Q}
    n = {t: np.bincount(cell[t][cell[t] >= 0], minlength=30) for t in Q}
    slices = [(0, 100), (100, 150), (150, 200), (200, 250), (250, 300), (300, 350), (350, 400), (400, 450), (450, 500)]
    Dc = {t: [] for t in Q}
    Ds = []
    for k in range(a.R):
        per = {}
        for ti, t in enumerate(("U", "V")):
            o = realisation(Q[t], ti, k)
            Dc[t].append(cell_D(cell[t], o["N"], o["C"], 30))
            per[t] = o
        lev = []
        for lo, hi in slices:
            t = "U" if hi <= 250 else "V"
            m = (Q[t]["d"] >= lo) & (Q[t]["d"] < hi)
            cc = np.where(m, cell[t], -1)
            Dj = cell_D(cc, per[t]["N"], per[t]["C"], 30)
            nj = np.bincount(cc[cc >= 0], minlength=30)
            ok = np.isfinite(Dj) & (nj >= 20)
            lev.append(float(np.sum(nj[ok] * Dj[ok]) / nj[ok].sum()) if ok.any() else np.nan)
        Ds.append(lev)
        print(f"  realisation {k}: {time.time() - t0:.0f} s", flush=True)
    DU, DV = np.nanmean(Dc["U"], 0), np.nanmean(Dc["V"], 0)
    ok = (n["U"] >= 20) & (n["V"] >= 20) & np.isfinite(DU) & np.isfinite(DV)
    w = np.where(ok, 1 / (1 / np.maximum(n["U"], 1) + 1 / np.maximum(n["V"], 1)), 0.0)
    duv = float(np.sum(w[ok] * (DV[ok] - DU[ok])) / w.sum())
    per_r = []
    for k in range(a.R):
        dU, dV = Dc["U"][k], Dc["V"][k]
        m = ok & np.isfinite(dU) & np.isfinite(dV)
        per_r.append(float(np.sum(w[m] * (dV[m] - dU[m])) / w[m].sum()))
    res = dict(R=a.R, DUV_nweighted=duv, DUV_sem=float(np.std(per_r, ddof=1) / math.sqrt(a.R)), ncell=int(ok.sum()),
               levels_nweighted=np.nanmean(np.array(Ds), 0).tolist(), levels_sem=(np.nanstd(np.array(Ds), 0, ddof=1) / math.sqrt(a.R)).tolist(),
               wide_n=dict(U=int(wide["U"].sum()), V=int(wide["V"].sum())), wall_s=time.time() - t0)
    print(json.dumps(res, indent=1), flush=True)
    json.dump(res, open(os.path.join(HERE, "td1_second.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
