#!/usr/bin/env python3
"""DR4CT1 gamma-hat on the sky-isolated subset of the registered catalogues (FROZEN_CRITERIA.md section 7, 5ea9ad0b41).
Sky-isolated = theta = 1000 s / d >= 8 arcsec (>= 16 information; complement < 8 information).  DR4SC1's fixed-normalisation
fit and DR4BF1/DR4UG1's loaders and conditioned Newton mocks imported read-only (as DR4FR1's fr1_gamma.py does); this
lane's seeds.  POST HOC, information only.
  CT1_WORK=<work dir> caffeinate -i nice -n 17 python3 -I -B ct1_gamma.py [R] [nproc]
kappa = 1/2 and 5.41 FITTED; footings never pooled; Rule 6 stays ADOPTED; adopts nothing.
No line here says data confirm, support or rule out a theory."""
import sys
sys.dont_write_bytecode = True
import json, math, os, time
import multiprocessing as mp
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_03/DR4SC1_between_sample_scatter"))
import sc1_common as SC  # noqa: E402
sys.path.pop(0)
C = SC.TG.C
U, H, Mk, nz = C.U, C.H, C.Mk, C.Mk.nz
FOOTS = ("canonical", "alt")
SAMPLES = ("250", "shell")
SEED0 = {"250": 20261253000, "shell": 20261253500}
FIT0 = 20261253900
CLS = ("full", "ISO8", "ISO16", "NISO8")
TP6 = {"canonical": 1.0725, "alt": 1.0900}
REG = {"canonical": 1.1375, "alt": 1.1575}
HDR = "kappa = 1/2 and 5.41 FITTED; footings never pooled; Rule 6 stays ADOPTED; adopts nothing. No line here says data confirm, support or rule out a theory."
WORK = os.environ.get("CT1_WORK", "")
GL = {}


def gn_vt(c, v):
    Mt = (c["M1_msun"] + c["M2_msun"]) * H.MSUN; sm = c["sep_kAU"] * H.KAU
    return H.G * Mt / sm ** 2, v * 1e3 / np.sqrt(H.G * Mt / sm)


def masks(c):
    th = 1000 * c["sep_kAU"] / c["d_pc"]
    return {"full": np.ones(len(th), bool), "ISO8": th >= 8.0, "ISO16": th >= 16.0, "NISO8": th < 8.0}


def fits(gN, vt, M, seed):
    out = {}
    for f in FOOTS:
        full = SC.fit_set(gN, vt, f, M["full"], seed, want=("F",))
        k0 = full["F"][2]
        out[f] = {"full": full}
        for sn in CLS[1:]:
            out[f][sn] = SC.fit_set(gN, vt, f, M[sn], seed, k0=k0, want=("F", "K"))
    return out


def realisation(k):
    part = os.path.join(GL["dir"], f"g{k:03d}.json")
    if os.path.exists(part):
        return k
    out = {}
    for s in SAMPLES:
        c = GL["c"][s]; n = len(c["sep_kAU"])
        seed = SEED0[s] + k
        rng = np.random.default_rng(seed)
        oi = nz.draw_orbits(GL["pool"], c["sep_kAU"], rng)
        z1, z2 = rng.standard_normal((n, 3)), rng.standard_normal((n, 3))
        rng.standard_normal((2, n))
        zv = rng.standard_normal((n, 3))
        srng = np.random.default_rng([seed, 77, 0])
        sk, vt, gN, sel = Mk.conditioned_sky(c, GL["star"][s], GL["L1"][s], GL["L2"][s], GL["pool"], oi, z1, z2, zv,
                                             1.0, "H0", True, srng, C.DWIN[s])
        out[s] = fits(gN, vt, GL["M"][s], FIT0 + k)
    tmp = part + ".tmp"
    json.dump(out, open(tmp, "w"), default=float); os.replace(tmp, part)
    return k


def main():
    R_ = int(sys.argv[1]) if len(sys.argv) > 1 else 64
    nproc = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    t0 = time.time()
    L = []
    P = lambda s_="": (print(s_, flush=True), L.append(s_))
    P("DR4CT1 gamma-hat on the sky-isolated subset (theta >= 8 arcsec) of the registered catalogues (POST HOC, information only). " + HDR)
    cs, stars, Ms, vs = {}, {}, {}, {}
    for s in SAMPLES:
        c, star = C.load(s); v = U.load_vel(s, c)
        Ms[s] = masks(c); cs[s], stars[s], vs[s] = c, star, v
        P(f"  {s}: {len(v):,d} pairs; " + ", ".join(f"{k} {int(m.sum())}" for k, m in Ms[s].items()))
    H.models(); H.dp8_model()
    pdir = os.path.join(WORK, "ct1_gparts"); os.makedirs(pdir, exist_ok=True)
    GL.update(c=cs, star=stars, M=Ms, dir=pdir,
              L1={s: nz.chol(stars[s], "1") for s in SAMPLES}, L2={s: nz.chol(stars[s], "2") for s in SAMPLES},
              pool=nz.orbit_pool(nz.NPOOL, np.random.default_rng(Mk.POOL_SEED)))
    with mp.get_context("fork").Pool(nproc) as Pp:
        for i, k in enumerate(Pp.imap_unordered(realisation, range(R_))):
            if (i + 1) % 16 == 0:
                print(f"  mocks {i + 1}/{R_} ({time.time() - t0:.0f} s)", flush=True)
    parts = [json.load(open(os.path.join(pdir, f"g{k:03d}.json"))) for k in range(R_)]
    RES = {"criteria_commit": "5ea9ad0b41", "R": R_, "TP6": TP6, "registered_250": REG}
    P(f"\n[gamma-hat] Newton ref = mean of {R_} conditioned Newton mocks; F = normalisation free, K = fixed at the full catalogue's own value;"
      " distances in units of max(sigma_fit, mock SD)")
    G = {}
    for s in SAMPLES:
        gN, vt = gn_vt(cs[s], vs[s])
        dat = fits(gN, vt, Ms[s], SC.DATA_SEED)
        for f in FOOTS:
            for sn in CLS:
                for est in (("F",) if sn == "full" else ("F", "K")):
                    x = dat[f][sn].get(est)
                    if x is None:
                        continue
                    mk = np.array([p[s][f][sn][est][0] for p in parts if est in p[s][f][sn]], float)
                    ref, sd = float(np.nanmean(mk)), float(np.nanstd(mk, ddof=1))
                    u = max(x[1], sd)
                    G[(s, f, sn, est)] = dict(gamma=x[0], sigma_fit=x[1], ref=ref, sd=sd, unit=u,
                                              z_newton=(x[0] - ref) / u, z_tp6=(x[0] - TP6[f]) / u, z_reg=(x[0] - REG[f]) / u,
                                              k=(x[2] if est == "F" else None))
                    g = G[(s, f, sn, est)]
                    P(f"  {s:5s} {f:9s} {sn:6s} {est}: gamma-hat {g['gamma']:.4f} +- {g['sigma_fit']:.4f} | Newton ref {ref:.4f} (SD {sd:.4f}) z {g['z_newton']:+.2f}"
                      f" | slight-boost {TP6[f]:.4f} z {g['z_tp6']:+.2f} | registered 250 pc {REG[f]:.4f} z {g['z_reg']:+.2f}")
    RES["gamma"] = {"|".join(k): v for k, v in G.items()}
    RES["wall_s"] = time.time() - t0
    P(f"done in {time.time() - t0:.0f} s. " + HDR)
    json.dump(RES, open(os.path.join(HERE, "ct1_gamma.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "ct1_gamma.out"), "w").write("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
