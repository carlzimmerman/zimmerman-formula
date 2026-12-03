"""DR4OF1 shared code (FROZEN_CRITERIA.md sections 1-3). POST HOC, information only. Imports DR4SX1's and DR4CS1's mock code
read-only (no file of theirs is edited). kappa = 1/2 FITTED; footings never pooled; adopts nothing. No line here says data
confirm, support or rule out a theory."""
import sys
sys.dont_write_bytecode = True
import os, csv
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_03/DR4SX1_rb_outside_2_30_kau"))
import sx1_run as SX  # noqa: E402  (read-only; its main() is not run)
sys.path.pop(0)
CM, H, nz, wbp = SX.CM, SX.H, SX.nz, SX.wbp
G, MSUN, KAU = wbp.G, wbp.MSUN, wbp.KAU
VTCAP = wbp.VTCAP
WB = os.path.join(ROOT, "real_research/data/widebinaries")
CATU = SX.CATU
EXT_U = os.path.join(WB, "dr4_extract")
SHELL_AUG = os.path.join(WB, "dr4cs1_post/aug/wide_binaries_cs1_shell_aug.csv")
SHELL_VEL = os.path.join(WB, "dr4cs1_shell/sealed/wide_binaries_cs1_shell_sealed_velocity.csv")
EXT_S = os.path.join(WB, "dr4cs1_shell/side/real_research/data/widebinaries/dr4_extract")
SCR = os.environ.get("OF1_SCRATCH", "")   # outside the repository (DEPARTURES D-OF1-01); never written into real_research/
FOOTS = ("canonical", "alt")
HDR = "kappa = 1/2 FITTED; footings never pooled; adopts nothing. No line here says data confirm, support or rule out a theory."
SEEDS = {"U": 20261206000, "S": 20261206100}
SEED_DIRECT = {"U": 20261206300, "S": 20261206400}     # second path (criteria section 8; seeds: DEPARTURES D-OF1-01)
SEED_TWIN = 20261206500
ALPHA0 = 1.39


def rel(p):
    return os.path.relpath(p, ROOT)


def _stars(ext, sid1, sid2):
    S = np.load(os.path.join(ext, "stage_A.npz"))
    sid = S["source_id"]; o_ = np.argsort(sid)
    cz = np.load(os.path.join(ext, "stage_G_corr_primary.npz")); cs_ = cz["source_id"]; co = np.argsort(cs_)
    star = {}
    for t, x in (("1", sid1), ("2", sid2)):
        k = o_[np.searchsorted(sid[o_], x)]
        assert np.all(sid[k] == x)
        for f in ("parallax", "parallax_error", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "phot_g_mean_mag", "pmra", "pmdec",
                  "radial_velocity", "bp_rp", "ruwe"):
            star[f + t] = np.asarray(S[f][k], float)
        j = co[np.clip(np.searchsorted(cs_[co], x), 0, len(cs_) - 1)]
        have = cs_[j] == x
        star["r_pa" + t] = np.where(have, np.asarray(cz["parallax_pmra_corr"][j], float), 0.0)
        star["r_pd" + t] = np.where(have, np.asarray(cz["parallax_pmdec_corr"][j], float), 0.0)
    return star


def load(sample):
    """returns c (pair columns), star (per-star columns), vt_data, extra dict (ruwe_max, theta)."""
    if sample == "U":
        rows = [r for r in csv.DictReader(open(CATU)) if 0.3 <= float(r["sep_kAU"]) < 30.0]
        vel = np.array([float(r["v_perp_kms"]) for r in rows])
    else:
        rows = list(csv.DictReader(open(SHELL_AUG)))
        vm = {(r["source_id1"], r["source_id2"]): float(r["v_perp_kms"]) for r in csv.DictReader(open(SHELL_VEL))}
        assert len(vm) == len(rows)
        vel = np.array([vm[(r["source_id1"], r["source_id2"])] for r in rows])
    f = lambda k: np.array([float(r[k]) for r in rows])
    c = {k: f(k) for k in ("sep_kAU", "M1_msun", "M2_msun", "d_pc", "l_gal", "b_gal", "pa_deg", "R_chance")}
    c["source_id1"] = np.array([int(r["source_id1"]) for r in rows]); c["source_id2"] = np.array([int(r["source_id2"]) for r in rows])
    star = _stars(EXT_U if sample == "U" else EXT_S, c["source_id1"], c["source_id2"])
    Mt = (c["M1_msun"] + c["M2_msun"]) * MSUN
    vt = vel * 1e3 / np.sqrt(G * Mt / (c["sep_kAU"] * KAU))
    r1, r2 = star["radial_velocity1"], star["radial_velocity2"]
    has_rv = np.isfinite(r1) | np.isfinite(r2)
    vr = np.where(np.isfinite(r1) & np.isfinite(r2), 0.5 * (r1 + r2), np.where(np.isfinite(r1), r1, np.where(np.isfinite(r2), r2, 0.0)))
    ex = dict(ruwe_max=np.fmax(star["ruwe1"], star["ruwe2"]), theta=1000 * c["sep_kAU"] / c["d_pc"], has_rv=has_rv, vr=vr,
              v_perp=vel)
    return c, star, vt, ex


# ---------------------------------------------------------------- orbit pool with e kept (DR4SX1's orbit_pool_x maths)
def orbit_pool_e(n, rng, alpha):
    """p(e) ~ e^alpha; alpha = 0 is DR4SX1's 'flat' pool, alpha = 1 its 'thermal' pool (e = U^(1/2)); returns e too."""
    U = rng.uniform(0, 1, n)
    e = U if alpha == 0 else (np.sqrt(U) if alpha == 1 else U ** (1.0 / (alpha + 1.0)))
    Ma = rng.uniform(0, 2 * np.pi, n); E = Ma.copy()
    for _ in range(60):
        E -= (E - e * np.sin(E) - Ma) / (1 - e * np.cos(E))
    b_ = np.sqrt(1 - e ** 2)
    xo, yo = np.cos(E) - e, b_ * np.sin(E)
    Ed = 1 / (1 - e * np.cos(E))
    vxo, vyo = -np.sin(E) * Ed, b_ * np.cos(E) * Ed
    Om, w = rng.uniform(0, 2 * np.pi, n), rng.uniform(0, 2 * np.pi, n)
    ci = rng.uniform(-1, 1, n); si = np.sqrt(1 - ci ** 2)
    cO, sO, cw, sw = np.cos(Om), np.sin(Om), np.cos(w), np.sin(w)
    P = np.stack([cO * cw - ci * sO * sw, sO * cw + ci * cO * sw, si * sw])
    Q = np.stack([-cO * sw - ci * sO * cw, -sO * sw + ci * cO * cw, si * cw])
    r3 = xo * P + yo * Q
    v3 = vxo * P + vyo * Q
    u = np.hypot(r3[0], r3[1])
    o = np.argsort(u)
    u = u[o]
    return dict(u=u, vx=v3[0][o] * np.sqrt(u), vy=v3[1][o] * np.sqrt(u), phi=np.arctan2(r3[1], r3[0])[o], zl=r3[2][o],
                W=np.concatenate([[0.0], np.cumsum(u ** 0.6)]), e=e[o])


# ---------------------------------------------------------------- components of one mock sky
def comps(sample, c, star, ex, L1, L2, oi, pool, z1, z2, zv):
    """the mock's observables split into parts (orbital velocity km/s, noise pm difference, perspective pm difference), with
    the measured distance, s and M_tot; recomposition equals the source function's vtilde (checked in of1_skies.py)."""
    s, d = c["sep_kAU"], c["d_pc"]
    vscale = np.sqrt(G * (c["M1_msun"] + c["M2_msun"]) * MSUN / (s * KAU)) / 1e3
    th_pa = np.radians(c["pa_deg"])
    rot = np.arctan2(np.cos(th_pa), np.sin(th_pa)) - pool["phi"][oi]
    vx, vy = pool["vx"][oi], pool["vy"][oi]
    vE = (vx * np.cos(rot) - vy * np.sin(rot)) * vscale
    vN = (vx * np.sin(rot) + vy * np.cos(rot)) * vscale
    k = 4.74047 * d / 1000
    if sample == "U":
        o = SX.mock_x(c, star, L1, L2, oi, pool, z1, z2, persp=_persp_U(c, star, ex, zv))
    else:
        o = CM.mock_core(c, star, L1, L2, oi, pool, z1, z2, zv)
        o["dE"] = o["pm1"][:, 0] - o["pm2"][:, 0]; o["dN"] = o["pm1"][:, 1] - o["pm2"][:, 1]
    n1 = np.einsum("nij,nj->ni", L1, z1); n2 = np.einsum("nij,nj->ni", L2, z2)
    nE, nN = n1[:, 1] - n2[:, 1], n1[:, 2] - n2[:, 2]
    pE = o["dE"] - (-vE / k) - nE; pN = o["dN"] - (-vN / k) - nN
    return dict(vE=vE, vN=vN, nE=nE, nN=nN, pE=pE, pN=pN, dist=o["dist"], sk=o["sk"], Mt=o["Mt"], e=pool["e"][oi], vt_src=o["vt"])


def _persp_U(c, star, ex, zv):
    vr_mod = CM.systemic_draw(c["l_gal"], c["b_gal"], c["d_pc"], zv)[2]
    return (star["pmra1"], star["pmdec1"], np.where(ex["has_rv"], ex["vr"], vr_mod))


def vt_of(C, a=0.0, sig_b=0.0, cfac=None, comp=None, eta=0.0, zb=None, mscale=None):
    """recompose vtilde with the terms of criteria section 3 applied (C: stored components, arrays (R, n))."""
    k = 4.74047 * C["dcat"] / 1000
    f = (1.0 + a) if mscale is None else (1.0 + a) * mscale
    vE, vN = C["vE"] * f, C["vN"] * f
    if comp is not None:
        sd, mu, m = comp
        g = np.where(m, np.sqrt(1.0 + mu), 1.0)
        vE = vE * g + np.where(m, sd * C["cx0"], 0.0); vN = vN * g + np.where(m, sd * C["cx1"], 0.0)
    dE = -vE / k + C["pE"] + (1 + eta) * C["nE"]
    dN = -vN / k + C["pN"] + (1 + eta) * C["nN"]
    if sig_b:
        dE = dE + sig_b * C["zb0"]; dN = dN + sig_b * C["zb1"]
    vperp = 4.74047 * np.hypot(dE, dN) * C["dist"] / 1000
    vt = vperp * 1e3 / np.sqrt(G * C["Mt"] * MSUN / (C["sk"] * KAU))
    return vt if cfac is None else vt * cfac


def cfac_of(c, star, delta):
    """term (c): vtilde_obs / vtilde_true for parallax_true = parallax_obs - delta (mas)."""
    d_obs = c["d_pc"]
    d_true = 1000.0 / (1000.0 / d_obs - delta)
    out = (d_obs / d_true) ** 1.5
    Mo = wbp.mass_of_MG(star["phot_g_mean_mag1"] - 5 * np.log10(d_obs / 10)) + wbp.mass_of_MG(star["phot_g_mean_mag2"] - 5 * np.log10(d_obs / 10))
    Mtr = wbp.mass_of_MG(star["phot_g_mean_mag1"] - 5 * np.log10(d_true / 10)) + wbp.mass_of_MG(star["phot_g_mean_mag2"] - 5 * np.log10(d_true / 10))
    return out * np.sqrt(Mtr / Mo)
