#!/usr/bin/env python3
"""ICG1 stage 3 (FROZEN_CRITERIA.md section 4, KA3; amendment A3): own thin-disc cube model of IC 1613 (pyBBarolo does not
install: no FFTW / cfitsio), beam-convolved per channel, local normalisation, fitted to the 4x4-binned LITTLE THINGS NA cube.
Free fits on an inclination grid; law-constrained fits (Vrot fixed to the law minus asymmetric drift); KA3 mock.

    OMP_NUM_THREADS=1 python3 -I -B icg1_3d.py   -> icg1_3d.json, icg1_3d.out   (needs icg1_2d.json)
kappa = 1/2 FITTED; not theory closed. Cold dark energy is a gravitating field component, never a particle."""
import os, sys, json, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import least_squares
from scipy.special import erf
import icg1_tr as T
import icg1_model as MD

OUT = []; T0 = time.time()
def P(s=""):
    print(s, flush=True); OUT.append(str(s))

NODES = np.arange(30.0, 700.0, 60.0)                       # 60"-wide rings, centres 30 .. 690"
IGRID = [15, 20, 25, 30, 35, 40, 45, 48, 50, 55, 60, 65]

class Cube:
    def __init__(self, g, vsys):
        d = np.load(os.path.join(T.EXT, "icg1_binned.npz"))
        cube, v, mask, rms = d["cube"], d["v"], d["mask"], float(d["rms"])
        VF = T.load_vf()
        R0 = np.hypot(VF["ex"] - g["x0"], VF["ny"] - g["y0"])
        rows = np.where(np.any(R0 < 760, 1))[0]; cols = np.where(np.any(R0 < 760, 0))[0]
        sl = (slice(rows.min(), rows.max() + 1), slice(cols.min(), cols.max() + 1))
        chans = np.where(np.any(mask[:, sl[0], sl[1]], axis=(1, 2)))[0]
        c0, c1 = max(chans.min() - 3, 0), min(chans.max() + 4, len(v))
        self.v = v[c0:c1]; self.obs = np.nan_to_num(cube[c0:c1, sl[0], sl[1]].astype(float))
        self.mask = mask[c0:c1, sl[0], sl[1]]
        self.ex = VF["ex"][sl]; self.ny = VF["ny"][sl]; self.rms = rms
        self.fobs = (self.obs * self.mask).sum(0)
        self.pixok = self.fobs > 0
        self.vox = self.mask & self.pixok[None]
        self.dv = abs(self.v[1] - self.v[0])
        ny, nx = self.ex.shape
        # beam kernel FT (6" pixels; BPA -4.95 deg east of north)
        ky = np.fft.fftfreq(ny)[:, None]; kx = np.fft.rfftfreq(nx)[None, :]
        sma = T.BMAJ / 2.3548 / T.PIX; smi = T.BMIN / 2.3548 / T.PIX; pa = math.radians(-4.95)
        # major axis along PA from north: in (x east = -column direction?, y north) -> use rotated frequencies
        # columns increase westward (CDELT1 < 0): east = -kx
        ke = -kx; kn = ky
        ka = ke * math.sin(pa) + kn * math.cos(pa); kb = -ke * math.cos(pa) + kn * math.sin(pa)
        self.bft = np.exp(-2 * math.pi ** 2 * (sma ** 2 * ka ** 2 + smi ** 2 * kb ** 2))
        self.g = dict(g); self.vsys = vsys
        self.vedges = np.sort(np.r_[self.v - self.dv / 2, self.v[-1:] + np.sign(self.v[1] - self.v[0]) * self.dv / 2])
        P(f"3D cube: {self.obs.shape} (channels {c0}-{c1-1}), masked voxels used {int(self.vox.sum())}, pixels {int(self.pixok.sum())}")
    def geom(self, inc):
        g = dict(self.g); g["inc"] = inc
        R, c, s = T.geom_coords(self.ex, self.ny, g)
        prof_edges = np.arange(0, 1000.01, 12.0)
        prof, _ = T.mom0_profile(prof_edges, g) if False else (None, None)
        return g, R, c
    def model(self, inc, Vn, Sn, R, c, Sig):
        V = np.interp(R, NODES, Vn); S = np.maximum(np.interp(R, NODES, Sn), 1.0)
        vl = self.vsys + math.sin(math.radians(inc)) * V * c
        # channel-integrated Gaussian (box channel response)
        ch = self.v[:, None, None]
        a = (ch + self.dv / 2 - vl[None]) / (math.sqrt(2) * S[None]); b = (ch - self.dv / 2 - vl[None]) / (math.sqrt(2) * S[None])
        m = 0.5 * np.abs(erf(a) - erf(b)) * Sig[None]
        mc = np.fft.irfft2(np.fft.rfft2(m, axes=(1, 2)) * self.bft[None], s=m.shape[1:], axes=(1, 2))
        fm = (mc * self.mask).sum(0)
        scale = np.where(self.pixok & (fm > 0), self.fobs / np.maximum(fm, 1e-30), 0.0)
        return mc * scale[None]
    def resid(self, inc, Vn, Sn, R, c, Sig, obs=None):
        o = self.obs if obs is None else obs
        return ((self.model(inc, Vn, Sn, R, c, Sig) - o)[self.vox]) / self.rms

def sig_map(cb, g):
    edges = np.arange(0, 1000.01, 12.0); prof, _ = T.mom0_profile(edges, g); Rm = 0.5 * (edges[1:] + edges[:-1])
    R, c, s = T.geom_coords(cb.ex, cb.ny, g)
    return R, c, np.interp(R, Rm, prof), Rm, prof

def fit_free(cb, inc, V0, S0, obs=None):
    g = dict(cb.g); g["inc"] = inc
    R, c, Sig, *_ = sig_map(cb, g)
    n = len(NODES)
    f = lambda p: cb.resid(inc, p[:n], p[n:], R, c, Sig, obs)
    r = least_squares(f, np.r_[V0, S0], bounds=(np.r_[np.full(n, -5.0), np.full(n, 2.0)], np.r_[np.full(n, 150.0), np.full(n, 40.0)]),
                      x_scale=np.r_[np.full(n, 5.0), np.full(n, 2.0)], diff_step=1e-3, max_nfev=15)
    return r.x[:n], r.x[n:], float(np.sum(r.fun ** 2)), r

def fit_fixV(cb, inc, Vn, S0, obs=None):
    g = dict(cb.g); g["inc"] = inc
    R, c, Sig, *_ = sig_map(cb, g)
    f = lambda p: cb.resid(inc, Vn, p, R, c, Sig, obs)
    r = least_squares(f, S0, bounds=(np.full(len(S0), 2.0), np.full(len(S0), 40.0)), x_scale=2.0, diff_step=1e-3, max_nfev=10)
    return r.x, float(np.sum(r.fun ** 2))

def ad_nodes(g, Sn):
    """asymmetric-drift term at the nodes from the 3D sigma and the moment-0 profile at geometry g (section 5)."""
    edges = np.arange(10.0, 1000.01, 20.0); prof, _ = T.mom0_profile(edges, g); Rm = 0.5 * (edges[1:] + edges[:-1])
    sig = np.interp(Rm, NODES, Sn)
    ad = T.ad_term(Rm, prof, sig)
    return np.interp(NODES, Rm, ad)

def main():
    d2 = json.load(open(os.path.join(T.HERE, "icg1_2d.json")))
    gF = d2["GH"]["best"]["geom"]; vsF = d2["GH"]["best"]["vsys"]
    cb = Cube(gF, vsF)
    res = dict(nodes=NODES.tolist(), igrid=IGRID, geom=gF, vsys=vsF, ppb=T.PPB, free={}, law={}, ka3={})
    # starting curve: 2D fit F, interpolated to the nodes
    Rf = np.array(d2["GH"]["F"]["R"]); Vf = np.array(d2["GH"]["F"]["V"])
    V0 = np.interp(NODES, Rf, Vf) * math.sin(math.radians(gF["inc"])); S0 = np.full(len(NODES), 8.0)
    for inc in IGRID:
        Vst = np.clip(V0 / math.sin(math.radians(inc)), 0.5, 140.0)
        Vn, Sn, chi, r = fit_free(cb, inc, Vst, S0)
        res["free"][str(inc)] = dict(V=Vn.tolist(), S=Sn.tolist(), chi=chi, nfev=int(r.nfev))
        P(f"  free i {inc:2d}: chi2 {chi:.0f} (nfev {r.nfev})  V {np.round(Vn,1).tolist()}  ({time.time()-T0:.0f} s)")
    chis = np.array([res["free"][str(i)]["chi"] for i in IGRID])
    nvox = int(cb.vox.sum()); npar = 2 * len(NODES)
    chired = chis.min() / (nvox - npar)
    dchi = (chis - chis.min()) / T.PPB / chired
    ib = IGRID[int(np.argmin(chis))]
    ok2 = [i for i, dd in zip(IGRID, dchi) if dd <= 4]
    res["free_summary"] = dict(chired=chired, dchi=dchi.tolist(), best=ib, lo2=min(ok2), hi2=max(ok2), nvox=nvox)
    P(f"3D free: chi2_red {chired:.3f}; best i {ib}; Delta chi2 (per beam, / chi2_red) {np.round(dchi,1).tolist()}; 2-sigma grid {min(ok2)}-{max(ok2)}")
    # law-constrained (V fixed to law V_c minus AD from the free fit's sigma at that i)
    for law, foot, lab in (("B", "canonical", "B canonical"), ("B", "alt", "B alt"), ("N", "canonical", "Newton")):
        out = {}
        for inc in IGRID:
            g = dict(gF); g["inc"] = inc
            Sfree = np.array(res["free"][str(inc)]["S"])
            Vc = MD.vpred(NODES, g, law, foot)
            ad = ad_nodes(g, Sfree)
            Vrot = np.sqrt(np.maximum(Vc ** 2 - ad, 0))
            Sn, chi = fit_fixV(cb, inc, Vrot, Sfree)
            out[str(inc)] = dict(chi=chi, Vrot=Vrot.tolist(), Vc=Vc.tolist())
        cl = np.array([out[str(i)]["chi"] for i in IGRID])
        dl = (cl - chis.min()) / T.PPB / chired
        ibl = IGRID[int(np.argmin(cl))]
        res["law"][lab] = dict(fits=out, dchi=dl.tolist(), best=ibl, dchi_best=float(dl.min()))
        P(f"3D law-constrained {lab}: best i {ibl}, Delta chi2 vs free best {dl.min():.1f}; by i {np.round(dl,0).tolist()}  ({time.time()-T0:.0f} s)")
    # KA3 mock at i 30
    inc_t = 30.0; Vt = 20.0 * np.minimum(NODES / 300.0, 1.0); St = np.full(len(NODES), 8.0)
    g = dict(gF); g["inc"] = inc_t; R, c, Sig, *_ = sig_map(cb, g)
    mock = cb.model(inc_t, Vt, St, R, c, Sig) + np.random.default_rng(30).standard_normal(cb.obs.shape) * cb.rms
    kch = {}
    for inc in (20, 25, 30, 35, 40, 45):
        Vn, Sn, chi, _ = fit_free(cb, inc, Vt * math.sin(math.radians(inc_t)) / math.sin(math.radians(inc)), St, obs=mock)
        kch[inc] = (chi, Vn)
    bi = min(kch, key=lambda k: kch[k][0]); vr = float(np.median(kch[bi][1][2:] / Vt[2:]))
    ok3 = abs(bi - inc_t) <= 7.5 and abs(vr - 1) <= 0.15
    res["ka3"] = dict(best=bi, Vratio=vr, chi={str(k): v[0] for k, v in kch.items()}, ok=bool(ok3))
    P(f"KA3 3D mock i 30: best {bi}, median V/V_true {vr:.3f} -> {'PASS' if ok3 else 'FAIL'}  ({time.time()-T0:.0f} s)")
    json.dump(res, open(os.path.join(T.HERE, "icg1_3d.json"), "w"), indent=1, default=float)
    open(os.path.join(T.HERE, "icg1_3d.out"), "w").write("\n".join(OUT) + "\n")

if __name__ == "__main__":
    main()
