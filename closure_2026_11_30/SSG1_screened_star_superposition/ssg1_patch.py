"""SSG1 3D part: a periodic patch of a galaxy, uniform mean grad psi = x0 (a0 units, along z), Poisson point stars (CIC),
solved fully nonlinearly. Scaled as QX17C (lengths in L*, fields in a0, K = 4 pi G):
    grad psi = fW(|Y|) Yhat,  Y = grad psi / (1 + |grad psi|),  chi = div Y,
    lap psi - chi - (1/2) lap [F'(chi_bg + chi) - F'(chi_bg)] = rho - <rho>      (patch: coarse density subtracted)
    G = grad psi - (1/2) grad F'  ->  <G> = x0;   <g_N> = x0 - <Y>   (uniform Y counted as longitudinal)
Readout R = |x0| / G_law(|x0 - <Y>|). Iteration: psi <- psi - L0^{-1} R with L0 the exact constant-coefficient
linearisation about x0 (anisotropic), Anderson-accelerated. Criteria FROZEN_CRITERIA.md (b257d549f9).
kappa = 1/2 FITTED; footings never pooled; not theory closed. Adopts nothing.
Usage: nice -n 10 python3 -I -B ssg1_patch.py TASK   (TASK = canonical | alt | ka | mt2)"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ssg1_common import *                      # noqa
import signal, time, resource, zlib

TASK = sys.argv[1]
OUTJ = os.path.join(HERE, f"ssg1_patch_{TASK}.json")
STOP = {"flag": False}
signal.signal(signal.SIGTERM, lambda *a: STOP.__setitem__("flag", True))
T0 = time.time()
RES = json.load(open(OUTJ)) if os.path.exists(OUTJ) else {}
LOG = open(os.path.join(HERE, f"ssg1_patch_{TASK}.out"), "a")
def P(s=""): print(s, flush=True); LOG.write(s + "\n"); LOG.flush()
def save(): json.dump(RES, open(OUTJ + ".tmp", "w"), indent=1); os.replace(OUTJ + ".tmp", OUTJ)


def m_of_c(c, x0):
    return (1 - c * c) / (1 + x0) + c * c / (1 + x0) ** 2


def lambdas(x0, Fpp_bg=1.0):
    """screening lengths (L* units) along the field (c = 1) and across it (c = 0)."""
    l = lambda m: math.sqrt(Fpp_bg * m / (2 * (1 - m)))
    return l(m_of_c(1.0, x0)), l(m_of_c(0.0, x0))


def Ylaw(x0): return x0 / (1 + x0)


def R_from_dY(x0, dY):
    """R - 1 to full precision: g0 = x0 z - Y(x0) z - dY; R = x0 / G_law(|g0|). With gl = x0^2/(1+x0) (the smooth law),
    G_law(gl + d) - x0 = [d + (sqrt(D + dD) - sqrt(D))]/2, D = gl^2 + 4 gl, dD = 2 gl d + d^2 + 4 d."""
    gl = x0 * x0 / (1 + x0)
    gz = gl - dY[2]; gperp2 = dY[0] ** 2 + dY[1] ** 2
    d = (gperp2 - 2 * gl * dY[2] + dY[2] ** 2) / (np.sqrt(gz * gz + gperp2) + gl)      # |g0| - gl, cancellation-free
    D = gl * gl + 4 * gl; dD = 2 * gl * d + d * d + 4 * d
    dG = 0.5 * (d + dD / (np.sqrt(D + dD) + np.sqrt(D)))
    return float(1.0 + (-dG / (x0 + dG)))


class Patch:
    def __init__(self, N, B, x0, mode="raw", chibg=0.0, Zb=1.0, linY=False):
        self.N, self.B, self.x0, self.mode, self.chibg, self.Zb, self.linY = N, B, x0, mode, chibg, Zb, linY
        self.h = B / N
        k1 = 2 * np.pi * np.fft.fftfreq(N, d=self.h); kz = 2 * np.pi * np.fft.rfftfreq(N, d=self.h)
        self.kx = k1[:, None, None]; self.ky = k1[None, :, None]; self.kz = kz[None, None, :]
        self.k2 = self.kx ** 2 + self.ky ** 2 + self.kz ** 2
        c2 = np.where(self.k2 > 0, self.kz ** 2 / np.where(self.k2 > 0, self.k2, 1), 0.0)
        m = (1 - c2) / (1 + x0) + c2 / (1 + x0) ** 2
        self.m = m
        self.Fpp_bg = float(Fpp(np.array([chibg]), mode, Zb)[0]) if mode != "off" else 0.0
        if mode == "lin": self.Fpp_bg = 1.0
        L0 = -(self.k2 * (1 - m) + 0.5 * self.Fpp_bg * self.k2 ** 2 * m)
        L0[0, 0, 0] = 1.0
        self.L0 = L0
        ny = N // 2                                                           # Nyquist planes carry no derivative: dropped
        self.keep = ((np.abs(np.fft.fftfreq(N) * N)[:, None, None] != ny) & (np.abs(np.fft.fftfreq(N) * N)[None, :, None] != ny)
                     & (np.arange(N // 2 + 1)[None, None, :] != ny)).astype(float)
        self.Fbg = float(Fp(np.array([chibg]), mode, Zb)[0]) if mode not in ("off",) else 0.0

    def fwd(self, a): return np.fft.rfftn(a)
    def inv(self, a): return np.fft.irfftn(a, s=(self.N,) * 3)

    def set_stars(self, pos, mhat, chunk=1_000_000):
        """CIC deposit of point masses mhat at positions pos (L* units, an array or a callable chunk generator)."""
        N, h = self.N, self.h
        rho = np.zeros(N ** 3)
        chunks = pos() if callable(pos) else (pos[i:i + chunk] for i in range(0, len(pos), chunk))
        for pc_ in chunks:
            g = pc_ / h - 0.5
            i0 = np.floor(g).astype(np.int64); f = g - i0
            for dx in (0, 1):
                wx = f[:, 0] if dx else 1 - f[:, 0]
                for dy in (0, 1):
                    wy = f[:, 1] if dy else 1 - f[:, 1]
                    for dz in (0, 1):
                        wz = f[:, 2] if dz else 1 - f[:, 2]
                        idx = (((i0[:, 0] + dx) % N) * N + (i0[:, 1] + dy) % N) * N + (i0[:, 2] + dz) % N
                        rho += np.bincount(idx, weights=wx * wy * wz, minlength=N ** 3)
        rho = rho.reshape(N, N, N) * mhat / h ** 3
        self.rhoh = self.fwd(rho - rho.mean()) * self.keep
        self.rho = self.inv(self.rhoh)

    def set_rho(self, rho):
        self.rhoh = self.fwd(rho - rho.mean()) * self.keep; self.rho = self.inv(self.rhoh)

    def fields(self, psih):
        """returns dY = Y - Y(x0) z-hat, written without cancellation (eta = grad psi~ is computed directly)."""
        ex = self.inv(1j * self.kx * psih); ey = self.inv(1j * self.ky * psih); ez = self.inv(1j * self.kz * psih)
        x0 = self.x0
        if self.linY:      # MT2: Y linearised about x0
            a, b = 1 / (1 + x0) ** 2, 1 / (1 + x0)
            Yx, Yy, Yz = b * ex, b * ey, a * ez
        else:
            e2 = ex * ex + ey * ey + ez * ez
            s = np.sqrt(e2 + 2 * x0 * ez + x0 * x0)                   # |v|
            ds = (2 * x0 * ez + e2) / (s + x0)                        # |v| - x0, cancellation-free
            den = (1 + s) * (1 + x0)
            Yx, Yy = ex / (1 + s), ey / (1 + s)
            Yz = (ez * (1 + x0) - x0 * ds) / den                      # Y_z - x0/(1+x0)
        chih = 1j * (self.kx * self.fwd(Yx) + self.ky * self.fwd(Yy) + self.kz * self.fwd(Yz))
        return (Yx, Yy, Yz), chih

    def residual(self, psih):
        Y, chih = self.fields(psih)
        if self.mode in ("raw", "blend"):
            chi = self.inv(chih)
            Ft = Fp(self.chibg + chi, self.mode, self.Zb) - self.Fbg
            Fth = self.fwd(Ft); self.chimin = float(chi.min())
        elif self.mode == "lin":
            Fth = chih; self.chimin = float(self.inv(chih).min())
        else:
            Fth = 0.0 * chih; self.chimin = float(self.inv(chih).min())
        Rh = -self.k2 * psih - chih + 0.5 * self.k2 * Fth - self.rhoh
        Rh[0, 0, 0] = 0.0
        Rh *= self.keep
        return Rh, Y, chih

    def solve(self, tol=1e-10, maxit=200, depth=4):
        psih = self.rhoh / self.L0; psih[0, 0, 0] = 0.0                                 # linear start
        sc = float(np.sqrt(np.mean(np.abs(self.rhoh) ** 2))) + 1e-300
        X, F = [], []
        for it in range(maxit):
            Rh, Y, chih = self.residual(psih)
            err = float(np.sqrt(np.mean(np.abs(Rh) ** 2))) / sc
            if err <= tol or STOP["flag"]: break
            g = -(Rh / self.L0); g[0, 0, 0] = 0.0                                          # preconditioned step
            x = psih.ravel(); gv = g.ravel()
            X.append(x.copy()); F.append(gv.copy())
            if len(X) > depth + 1: X.pop(0); F.pop(0)
            if len(X) >= 2:
                dF = [F[i + 1] - F[i] for i in range(len(F) - 1)]
                Gm = np.array([[np.vdot(a_, b_).real for b_ in dF] for a_ in dF])
                rhs = np.array([np.vdot(a_, gv).real for a_ in dF])
                gam = np.linalg.lstsq(Gm, rhs, rcond=1e-12)[0]
                xn = x + gv
                for i_, gm in enumerate(gam):
                    xn = xn - gm * ((X[i_ + 1] - X[i_]) + dF[i_])
                del dF
            else:
                xn = x + gv
            psih = xn.reshape(psih.shape)
        self.err, self.iters = err, it
        self.psih = psih
        Yx, Yy, Yz = Y
        self.dYmean = np.array([Yx.mean(), Yy.mean(), Yz.mean()])      # <Y> - Y(x0) z-hat
        self.chih = chih
        self.dY = float(self.dYmean[2])
        self.R = R_from_dY(self.x0, self.dYmean)
        return self.R

    def pt2_discrete(self):
        """second-order prediction on this grid and this realisation: <Y_z> - Y(x0) = (1/2) H_zjk <eta_j eta_k>."""
        psil = self.rhoh / self.L0; psil[0, 0, 0] = 0.0
        e = [self.inv(1j * kk * psil) for kk in (self.kx, self.ky, self.kz)]
        C = np.array([[np.mean(e[i] * e[j]) for j in range(3)] for i in range(3)])
        H = hess_Yz(self.x0)
        dY = 0.5 * float(np.sum(H * C))
        return R_from_dY(self.x0, np.array([0.0, 0.0, dY])), dY, C


def hess_Yz(x0, d=1e-4):
    def Yz(v): return v[2] / (1 + np.linalg.norm(v))
    v0 = np.array([0.0, 0.0, x0]); H = np.zeros((3, 3)); E = np.eye(3) * d * max(1, x0)
    for i in range(3):
        for j in range(3):
            H[i, j] = (Yz(v0 + E[i] + E[j]) - Yz(v0 + E[i] - E[j]) - Yz(v0 - E[i] + E[j]) + Yz(v0 - E[i] - E[j])) / (4 * E[i, i] * E[j, j])
    return H


def pt2_continuum(nhat, mhat, x0, Fpp_bg=1.0):
    """infinite medium, Poisson point masses: <eta_j eta_k> = n m^2/(8 pi^3) int dOmega n_j n_k pi/(4 a^1.5 beta^0.5)."""
    c, w = np.polynomial.legendre.leggauss(400)
    m = m_of_c(c, x0); a = 1 - m; beta = Fpp_bg * m / 2
    kern = np.pi / (4 * a ** 1.5 * np.sqrt(beta))
    pre = nhat * mhat ** 2 / (8 * np.pi ** 3) * 2 * np.pi
    Czz = pre * np.sum(w * c * c * kern); Cxx = pre * np.sum(w * (1 - c * c) / 2 * kern)
    H = hess_Yz(x0)
    dY = 0.5 * (H[2, 2] * Czz + (H[0, 0] + H[1, 1]) * Cxx)
    return R_from_dY(x0, np.array([0.0, 0.0, dY])), float(dY), float(Czz), float(Cxx)


def poisson_stars(rng, nhat, B, chunk=1_000_000):
    """Poisson count, positions generated lazily in chunks (memory-bounded)."""
    Ns = int(rng.poisson(nhat * B ** 3))
    def gen():
        left = Ns
        while left > 0:
            k = min(chunk, left); left -= k
            yield rng.random((k, 3)) * B
    return gen, Ns


def seed(*a): return zlib.crc32(repr(a).encode()) & 0xFFFFFFFF


def rss_mb(): return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6      # macOS: bytes


# ======================================================================================== tasks
def galaxy_task(foot):
    a0, Lpc = FOOT[foot]; Zb = Zb_of(a0, Lpc); L = Lpc * PC
    rng = np.random.default_rng(20261130 + (0 if foot == "canonical" else 1))
    for syst in ("S", "D"):
        for r in RADII:
            key = f"{syst}|{r}"
            if key in RES and RES[key].get("done"):
                continue
            gN = gN_SI(syst, r) / a0; x0 = float(G_law(gN))
            rho_pc3 = rho_star(syst, r)
            rph = rho_ph_SI(syst, r, a0); chibg = 4 * math.pi * G_SI * rph * L / a0
            lz, lx = lambdas(x0); lmax = max(lz, lx)
            row = dict(gN=float(gN), x0=x0, rho_star_Msun_pc3=rho_pc3, rho_ph_kg_m3=rph, chibg=chibg, Zb=Zb,
                       Pi_over_b_bg=chibg / Zb, lambda_par_pc=lz * Lpc, lambda_perp_pc=lx * Lpc, runs={})
            for mstar in (0.5, 1.0):
                n_pc3 = rho_pc3 / mstar
                ystar = G_SI * mstar * MSUN / (L ** 2 * a0); mhat = 4 * math.pi * ystar
                nhat = n_pc3 * Lpc ** 3
                rM_pc = math.sqrt(G_SI * mstar * MSUN / a0) / PC
                req_pc = math.sqrt(G_SI * mstar * MSUN / (x0 * a0)) / PC
                sc = dict(n_pc3=n_pc3, spacing_pc=n_pc3 ** (-1 / 3), stars_per_lambda3=n_pc3 * (lmax * Lpc) ** 3,
                          r_M_pc=rM_pc, r_rec_lone_pc=Lpc ** 2 / (2 * rM_pc), r_eq_pc=req_pc,
                          bubble_fraction=n_pc3 * 4 / 3 * math.pi * req_pc ** 3,
                          hedgehog_over_x0=ystar * (1 + x0) ** 2 / x0, ystar=ystar)
                R_c, dY_c, Czz, Cxx = pt2_continuum(nhat, mhat, x0)
                sc.update(PT2_continuum_R=R_c, PT2_continuum_dY=dY_c, sigma_eta=math.sqrt(Czz + 2 * Cxx))
                row[f"scales_{mstar}"] = sc
                P(f"[{foot}] {syst} r {r} kpc: x0 {x0:.4f}, rho* {rho_pc3:.3e} Msun/pc^3, M* {mstar}: spacing "
                  f"{sc['spacing_pc']:.3g} pc, lambda {lz * Lpc:.3g}/{lx * Lpc:.3g} pc, N/lambda^3 {sc['stars_per_lambda3']:.3g}, "
                  f"Pi/b {chibg / Zb:.3g}, PT2 R-1 {R_c - 1:.3e}")
                # nonlinear patch solves: base, grid check, box check (blend = adopted; raw beside it on base)
                setups = [("base", 128, 16.0, "blend"), ("grid96", 96, 16.0, "blend"), ("box24", 128, 24.0, "blend"),
                          ("base_raw", 128, 16.0, "raw")] if mstar == 0.5 else [("base", 128, 16.0, "blend")]
                for tag, N, Bl, mode in setups:
                    B = Bl * lmax
                    pos, Ns = poisson_stars(np.random.default_rng(seed(foot, syst, r, mstar, Bl)), nhat, B)
                    if Ns > 2.5e7:
                        row["runs"][f"{mstar}|{tag}"] = dict(skipped=f"{Ns} stars"); continue
                    pt = Patch(N, B, x0, mode, chibg, Zb); pt.set_stars(pos, mhat); t1 = time.time(); pt.solve()
                    Rd, dYd, _ = pt.pt2_discrete()
                    row["runs"][f"{mstar}|{tag}"] = dict(N=N, B_Lstar=B, stars=Ns, R=pt.R, R_minus_1=pt.R - 1, dY=pt.dY,
                                                         PT2_discrete_R_minus_1=Rd - 1, err=pt.err, iters=pt.iters,
                                                         min_Pi_over_b=(chibg + pt.chimin) / Zb, sec=round(time.time() - t1, 1))
                    P(f"    {mstar}|{tag:8s} N {N} B {B:.3g} L* stars {Ns}: R-1 {pt.R - 1:+.3e} (PT2 grid {Rd - 1:+.3e}); err "
                      f"{pt.err:.1e} it {pt.iters}; min Pi/b {(chibg + pt.chimin) / Zb:.3g}; {time.time() - t1:.1f} s; RSS {rss_mb():.0f} MB")
                    del pt
                    if STOP["flag"]: save(); sys.exit(3)
            # boosted granules at fixed rho (raw stiffness, Pi/b >> 1 so raw = blend)
            row["boost"] = {}
            n05 = rho_pc3 / 0.5 * Lpc ** 3
            for kb in range(0, 8):
                mg = 0.5 * 10 ** kb; nhat = n05 / 10 ** kb
                mhat = 4 * math.pi * G_SI * mg * MSUN / (L ** 2 * a0)
                B = 16.0 * lmax
                if nhat * B ** 3 < 30: break
                pos, Ns = poisson_stars(np.random.default_rng(seed(foot, syst, r, 'boost', kb)), nhat, B)
                if Ns > 2.5e7: continue
                pt = Patch(128, B, x0, "raw", chibg, Zb); pt.set_stars(pos, mhat); pt.solve(maxit=300)
                Rd, dYd, _ = pt.pt2_discrete()
                row["boost"][str(kb)] = dict(M_granule=mg, stars=Ns, R_minus_1=pt.R - 1, PT2_discrete_R_minus_1=Rd - 1,
                                             PT2_continuum_R_minus_1=pt2_continuum(nhat, mhat, x0)[0] - 1,
                                             err=pt.err, iters=pt.iters)
                P(f"    boost M_g {mg:.3g} Msun ({Ns} granules): R-1 {pt.R - 1:+.3e}, PT2 grid {Rd - 1:+.3e}, err {pt.err:.1e}, it {pt.iters}")
                del pt
                if STOP["flag"]: save(); sys.exit(3)
            row["done"] = True; RES[key] = row; save()


def ka_task():
    # KA2: one light star, x0 = 1, linear kernel of the record (C6/CQ2 form chi/rho = m/(1 - m + q^2 m/2))
    if "KA2" not in RES:
        x0 = 1.0; lz, lx = lambdas(x0); B = 8 * lx
        pt = Patch(96, B, x0, "raw", chibg=1.0, Zb=1e-6)
        pt.set_stars(np.array([[B / 2 + 0.013, B / 2 - 0.021, B / 2 + 0.007]]), 1e-6); pt.solve()
        q2 = pt.k2; mm = m_of_c(np.sqrt(np.where(q2 > 0, pt.kz ** 2 / np.where(q2 > 0, q2, 1), 0)), x0)
        chik = mm * pt.rhoh / (1 - mm + q2 * mm / 2); chik[0, 0, 0] = 0
        a, b = pt.inv(pt.chih), pt.inv(chik)
        rel = float(np.sqrt(np.mean((a - b) ** 2) / np.mean(b ** 2)))
        RES["KA2"] = dict(rel_L2=rel, PASS=rel <= 1e-3, err=pt.err, iters=pt.iters)
        P(f"KA2 {'PASS' if rel <= 1e-3 else 'FAIL'}: one light star, nonlinear chi vs the linear kernel, rel L2 {rel:.2e} (line 1e-3)")
        save()
    # KA3a: no stars -> R = 1
    if "KA3a" not in RES:
        out = {}
        for mode in ("raw", "off"):
            for x0 in (0.3, 1.0, 5.0):
                pt = Patch(48, 10.0, x0, mode, chibg=1.0, Zb=1e-6); pt.set_rho(np.zeros((48,) * 3)); pt.solve()
                out[f"{mode}|{x0}"] = abs(pt.R - 1)
        ok = max(out.values()) <= 1e-12
        RES["KA3a"] = dict(abs_R_minus_1=out, PASS=bool(ok))
        P(f"KA3a {'PASS' if ok else 'FAIL'}: no stars, max |R-1| {max(out.values()):.1e} (line 1e-12)")
        save()
    # KA3b: one long-wavelength mode (60 lambda along the field): screened vs unscreened nonlinear response
    if "KA3b" not in RES:
        out = {}
        for x0 in (0.3, 1.0, 5.0):
            lz, lx = lambdas(x0); B = 60 * lz; N = 32
            z = (np.arange(N) + 0.5) * B / N
            rho = 1e-4 * np.cos(2 * np.pi * z / B)[None, None, :] * np.ones((N, N, 1))
            amps = {}
            for mode in ("raw", "off"):
                pt = Patch(N, B, x0, mode, chibg=1.0, Zb=1e-6); pt.set_rho(rho); pt.solve()
                amps[mode] = float(np.abs(pt.chih[0, 0, 1]))
            out[str(x0)] = amps["raw"] / amps["off"]
        ok = all(abs(v - 1) <= 0.02 for v in out.values())
        RES["KA3b"] = dict(ratio_screened_over_unscreened=out, PASS=bool(ok))
        P(f"KA3b {'PASS' if ok else 'FAIL'}: long mode, screened/unscreened response {out} (line 2 %)")
        save()
    # KA4: boosted series on validation patches (raw), numerical R-1 vs PT2 on the same grid and realisation
    if "KA4" not in RES:
        rows = []
        for x0 in (0.3, 1.0, 4.0, 20.0):
            lz, lx = lambdas(x0); B = 16 * max(lz, lx); nhat = 2000 / B ** 3
            for lm in np.arange(-4.0, 0.51, 0.5):
                mhat = 10 ** lm
                pt = Patch(128, B, x0, "raw", chibg=1.0, Zb=1e-6)
                pos, Ns = poisson_stars(np.random.default_rng(seed("ka", x0, float(lm))), nhat, B); pt.set_stars(pos, mhat); pt.solve(maxit=400)
                Rd, dYd, _ = pt.pt2_discrete()
                win = 1e-5 <= abs(pt.R - 1) <= 1e-2
                rel = abs((pt.R - 1) / (Rd - 1) - 1) if Rd != 1 else float("inf")
                rows.append(dict(x0=x0, mhat=mhat, stars=Ns, R_minus_1=pt.R - 1, PT2=Rd - 1, rel=rel, in_window=win,
                                 err=pt.err, iters=pt.iters, conv=pt.err <= 1e-10))
                P(f"  KA4 x0 {x0} mhat {mhat:.2e}: R-1 {pt.R - 1:+.3e} PT2 {Rd - 1:+.3e} rel {rel:.3f} "
                  f"{'[window]' if win else ''} err {pt.err:.1e} it {pt.iters}")
                if STOP["flag"]: save(); sys.exit(3)
        w = [r_ for r_ in rows if r_["in_window"] and r_["conv"]]
        ok = len(w) >= 4 and all(r_["rel"] <= 0.20 for r_ in w)
        RES["KA4"] = dict(rows=rows, n_window=len(w), max_rel_in_window=max([r_["rel"] for r_ in w] or [float("nan")]), PASS=bool(ok))
        P(f"KA4 {'PASS' if ok else 'FAIL'}: {len(w)} converged points in the window, max rel {RES['KA4']['max_rel_in_window']:.3f} (line 20 %)")
        save()


def mt2_task():
    if "MT2" in RES: return
    rows = []
    for x0 in (0.3, 1.0, 4.0, 20.0):
        lz, lx = lambdas(x0); B = 16 * max(lz, lx); nhat = 2000 / B ** 3
        for lm in np.arange(-4.0, 0.51, 0.5):
            mhat = 10 ** lm
            pt = Patch(128, B, x0, "raw", chibg=1.0, Zb=1e-6, linY=True)
            pos, Ns = poisson_stars(np.random.default_rng(seed("ka", x0, float(lm))), nhat, B); pt.set_stars(pos, mhat); pt.solve(maxit=400)
            Rd, _, _ = pt.pt2_discrete()
            rows.append(dict(x0=x0, mhat=mhat, R_minus_1=pt.R - 1, PT2=Rd - 1, err=pt.err))
            P(f"  MT2 x0 {x0} mhat {mhat:.2e}: R-1 {pt.R - 1:+.3e} (PT2 of the true Y {Rd - 1:+.3e}) err {pt.err:.1e}")
    mx = max(abs(r_["R_minus_1"]) for r_ in rows)
    bites = mx < 1e-9
    RES["MT2"] = dict(rows=rows, max_abs_R_minus_1=mx, bites=bool(bites), note="KA4 cannot pass when no point reaches 1e-5")
    P(f"MT2 {'BITES' if bites else 'DOES NOT BITE'}: Y linearised, max |R-1| {mx:.1e} (line 1e-9)")
    save()


P(f"\n=== SSG1 patch task {TASK} start {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}")
if TASK in FOOT: galaxy_task(TASK)
elif TASK == "ka": ka_task()
elif TASK == "mt2": mt2_task()
RES[f"seconds_{TASK}_last"] = round(time.time() - T0, 1); RES["maxrss_MB_last"] = rss_mb(); save()
P(f"EXIT 0 task {TASK} ({time.time() - T0:.1f} s, max RSS {rss_mb():.0f} MB)")
