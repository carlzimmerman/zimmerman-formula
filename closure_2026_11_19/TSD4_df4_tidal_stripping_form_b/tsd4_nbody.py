#!/usr/bin/env python3
"""TSD4 part E (criteria TIDAL_CRITERIA.md): small N-body of DF4 under form B reading R1 in NGC 1035's form-B field.
python3 -I tsd4_nbody.py RUN_NAME  (runs listed in RUNS) -> runs/RUN_NAME.json
Stars (Plummer) + cold component (the law's phantom of the stars, Gaussian-tapered at r_t), each sampled from its own
isotropic Eddington DF in the total potential. Newtonian self-gravity, monopole about the dwarf centre (R1: the cold
component moves on the plain metric with the total mass, PD1 l.10-11). Host: law field of a Plummer baryon mass
(core 1.5 kpc), fixed at the origin; no dynamical friction. Units kpc, km/s, Msun; time unit kpc/(km/s) = 0.9778 Gyr.
kappa = 1/2 FITTED; not theory closed. Cold dark energy is a gravitating field component, never a particle."""
import json, math, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
G = 4.30091e-6; TU = 0.9778
A0 = {"canonical": 9.3603e-11 * 3.0857e13, "alt": 1.1312e-10 * 3.0857e13}
REV = 1.30477
def gl(gN, a0): y = gN / a0; return a0 * (0.5 * y + np.sqrt(0.25 * y * y + y))

RUNS = {
 "iso":        dict(Mbh=0.0,    rp=None, ra=None, rt=8.0,  dust=True,  foot="canonical"),
 "newton_iso": dict(Mbh=0.0,    rp=None, ra=None, rt=8.0,  dust=False, foot="canonical"),
 "p5_a40":     dict(Mbh=1.5e10, rp=5,  ra=40,  rt=8.0, dust=True, foot="canonical"),
 "p8_a40":     dict(Mbh=1.5e10, rp=8,  ra=40,  rt=8.0, dust=True, foot="canonical"),
 "p12_a40":    dict(Mbh=1.5e10, rp=12, ra=40,  rt=8.0, dust=True, foot="canonical"),
 "p5_a100":    dict(Mbh=1.5e10, rp=5,  ra=100, rt=8.0, dust=True, foot="canonical"),
 "p8_a100":    dict(Mbh=1.5e10, rp=8,  ra=100, rt=8.0, dust=True, foot="canonical"),
 "p12_a100":   dict(Mbh=1.5e10, rp=12, ra=100, rt=8.0, dust=True, foot="canonical"),
 "p8_a40_M3":  dict(Mbh=3.0e10, rp=8,  ra=40,  rt=8.0, dust=True, foot="canonical"),
 "p5_a40_M3":  dict(Mbh=3.0e10, rp=5,  ra=40,  rt=8.0, dust=True, foot="canonical"),
 "p8_a40_rt20":dict(Mbh=1.5e10, rp=8,  ra=40,  rt=20.0, dust=True, foot="canonical"),
 "p8_a40_alt": dict(Mbh=1.5e10, rp=8,  ra=40,  rt=8.0, dust=True, foot="alt"),
 "p8_a100_alt": dict(Mbh=1.5e10, rp=8,  ra=100, rt=8.0, dust=True, foot="alt"),   # added after the first grade (disclosed)
 "MUT_x30":    dict(Mbh=4.5e11, rp=8,  ra=40,  rt=8.0, dust=True, foot="canonical"),
}
Ms, Re = 1.5e8, 1.6
r12 = 4 / 3 * Re; aP = r12 / REV

def build_profiles(a0, rt, dust):
    r = np.logspace(-3.5, 2.7, 4000)
    Mst = Ms * r ** 3 / (r * r + aP * aP) ** 1.5
    rho_s = 3 * Ms / (4 * np.pi * aP ** 3) * (1 + (r / aP) ** 2) ** -2.5
    if dust:
        Miso = r * r * gl(G * Mst / r ** 2, a0) / G
        Md0 = Miso - Mst
        rho_d = np.gradient(Md0, r) / (4 * np.pi * r * r) * np.exp(-(r / rt) ** 2)
        rho_d = np.clip(rho_d, 0, None)
    else:
        rho_d = np.zeros_like(r)
    # cumulative masses (trapezoid in r, plus inner power-law part)
    def cum(rho):
        integ = 4 * np.pi * r * r * rho
        M = np.concatenate([[0], np.cumsum(0.5 * (integ[1:] + integ[:-1]) * np.diff(r))]) + integ[0] * r[0] / 3
        return M
    Md = cum(rho_d); Ms_c = cum(rho_s); Mt = Md + Ms_c
    # potential
    integ = 4 * np.pi * r * (rho_s + rho_d)
    tail = np.concatenate([np.cumsum((0.5 * (integ[1:] + integ[:-1]) * np.diff(r))[::-1])[::-1], [0]])
    Phi = -G * Mt / r - G * tail
    Psi = -Phi
    return r, rho_s, rho_d, Ms_c, Md, Mt, Psi

def eddington(r, rho, Psi):
    """isotropic f(E) on an E grid (relative energy), from rho(Psi)."""
    lp = Psi[::-1]; lr = rho[::-1]   # increasing Psi
    drdp = np.gradient(lr, lp)
    E = np.logspace(math.log10(Psi[-1] * 1.0001), math.log10(Psi[0] * 0.9999), 600)
    u = np.linspace(0, 1, 400)
    I = np.empty(E.size)
    for i, e in enumerate(E):
        uu = u * math.sqrt(max(e - lp[0], 0))
        ps = e - uu * uu
        I[i] = np.trapz(2 * np.interp(ps, lp, drdp), uu)
    f = np.gradient(I, E) / (math.sqrt(8) * np.pi ** 2)
    return E, np.clip(f, 0, None)

def sample(rng, N, r, Mcum, Psi, E, f):
    Mtot = Mcum[-1]
    rr = np.interp(rng.random(N) * Mtot, Mcum, r)
    psi = np.interp(rr, r, Psi)
    vmax = np.sqrt(2 * (psi - Psi[-1]))
    q = np.linspace(0, 1, 300)[None, :]
    v = q * vmax[:, None]
    Erel = psi[:, None] - 0.5 * v * v
    p = v * v * np.interp(Erel, E, f, left=0, right=0)
    c = np.cumsum(p, 1); c /= np.maximum(c[:, -1:], 1e-300)
    x = rng.random(N)[:, None]
    idx = np.clip((c < x).sum(1), 0, 299)
    sp = (q[0, idx] + (rng.random(N) - 0.5) / 299) * vmax
    sp = np.clip(sp, 0, vmax * 0.999)
    def iso(n):
        ct = rng.uniform(-1, 1, n); ph = rng.uniform(0, 2 * np.pi, n); st = np.sqrt(1 - ct * ct)
        return np.stack([st * np.cos(ph), st * np.sin(ph), ct], 1)
    return rr[:, None] * iso(N), sp[:, None] * iso(N)

def host_acc(x, Mbh, a0, rc=1.5):
    if Mbh <= 0: return np.zeros_like(x)
    d = np.sqrt((x * x).sum(-1)); gN = G * Mbh * d / (d * d + rc * rc) ** 1.5
    return -(gl(gN, a0) / np.maximum(d, 1e-9))[..., None] * x

def orbit_start(Mbh, a0, rp, ra):
    """start at apocentre ra with tangential speed giving pericentre rp in the (spherical) host field."""
    d = np.logspace(-2, 3, 20000); gN = G * Mbh * d / (d * d + 1.5 ** 2) ** 1.5; g = gl(gN, a0)
    Phi = np.concatenate([[0], np.cumsum(0.5 * (g[1:] + g[:-1]) * np.diff(d))])
    P = lambda x: np.interp(x, d, Phi)
    # E = Phi(ra) + L^2/(2 ra^2) = Phi(rp) + L^2/(2 rp^2)
    L2 = 2 * (P(ra) - P(rp)) / (1 / rp ** 2 - 1 / ra ** 2)
    vt = math.sqrt(L2) / ra
    v215 = math.sqrt(max(0, 2 * (P(ra) - P(21.5)) + L2 / ra ** 2))
    return np.array([ra, 0, 0.0]), np.array([0, vt, 0.0]), v215

def selfacc(x, m, c, eps=0.03):
    dx = x - c; r = np.sqrt((dx * dx).sum(1)); o = np.argsort(r)
    Menc = np.empty_like(r); Menc[o] = np.cumsum(m[o]) - m[o]
    return -(G * Menc / (r * r + eps * eps) ** 1.5)[:, None] * dx

def centre(xs, c, R=1.5):
    for _ in range(3):
        sel = ((xs - c) ** 2).sum(1) < R * R
        if sel.sum() < 30: return c, False
        c = xs[sel].mean(0)
    return c, True

def measure(xs, vs, xa, va, m, ms_each, c, a0):
    """bound stars (iterated energy with monopole of bound mass), projected R_e, sigma_los inside R_e (3 axes)."""
    vc = vs[((xs - c) ** 2).sum(1) < 1.0].mean(0) if (((xs - c) ** 2).sum(1) < 1.0).sum() > 10 else vs.mean(0)
    dxa = xa - c; ra = np.sqrt((dxa * dxa).sum(1)); dva = va - vc
    bound = ra < 15.0
    for _ in range(4):
        o = np.argsort(ra); mb = np.where(bound, m, 0)[o]; Menc = np.cumsum(mb)
        rs = ra[o]
        # potential of bound mass: -G M(<r)/r - G sum_{r'>r} m/r'
        outer = np.concatenate([np.cumsum((mb / np.maximum(rs, 1e-4))[::-1])[::-1][1:], [0]])
        phi = np.empty_like(ra); phi[o] = -G * Menc / np.maximum(rs, 1e-4) - G * outer
        E = 0.5 * (dva * dva).sum(1) + phi
        bound = E < 0
    ns = xs.shape[0]
    bs = bound[:ns]; bd = bound[ns:]
    fstar = bs.mean()
    out = dict(f_star=float(fstar), f_dust=float(bd.mean()) if bd.size else 0.0)
    if bs.sum() < 50: out.update(Re=np.nan, sig=np.nan); return out
    X = xs[bs] - c; V = vs[bs] - vc
    Res, sg = [], []
    for ax in range(3):
        pj = [i for i in range(3) if i != ax]; R = np.sqrt((X[:, pj] ** 2).sum(1)); Re_ = np.median(R)
        inn = R < Re_; vl = V[inn, ax]; Res.append(Re_); sg.append(np.sqrt(np.mean((vl - vl.mean()) ** 2)))
    out.update(Re=float(np.mean(Res)), sig=float(np.sqrt(np.mean(np.square(sg)))), Mstar_bound=float(bs.sum() * ms_each))
    rd = np.sqrt(((xa[ns:] - c) ** 2).sum(1)) if bd.size else np.array([])
    out["Mdust_in_r12"] = float((m[ns:][bd & (rd < r12)]).sum()) if bd.size else 0.0
    return out

def run(name, Ns=20000, Nd=40000, dt=5e-4, T_gyr=5.0, seed=1):
    cfg = RUNS[name]; a0 = A0[cfg["foot"]]; rng = np.random.default_rng(seed)
    r, rho_s, rho_d, Msc, Mdc, Mt, Psi = build_profiles(a0, cfg["rt"], cfg["dust"])
    Es, fs = eddington(r, rho_s, Psi)
    xs, vs = sample(rng, Ns, r, Msc, Psi, Es, fs)
    if cfg["dust"]:
        Ed, fd = eddington(r, rho_d, Psi); xd, vd = sample(rng, Nd, r, Mdc, Psi, Ed, fd)
        md = Mdc[-1] / Nd
    else:
        xd = np.zeros((0, 3)); vd = np.zeros((0, 3)); md = 0.0
    ms = Msc[-1] / Ns
    x = np.vstack([xs, xd]); v = np.vstack([vs, vd]); m = np.concatenate([np.full(Ns, ms), np.full(xd.shape[0], md)])
    info = dict(cfg=cfg, Mstar=float(Msc[-1]), Mdust=float(Mdc[-1]), Mdust_in_r12=float(np.interp(r12, r, Mdc)), Ns=Ns, Nd=int(xd.shape[0]))
    if cfg["rp"] is not None:
        x0, v0, v215 = orbit_start(cfg["Mbh"], a0, cfg["rp"], cfg["ra"]); info["v_at_21.5kpc"] = v215
    else:
        x0 = np.zeros(3); v0 = np.zeros(3)
    x += x0; v += v0; c = x0.copy()
    nstep = int(T_gyr / TU / dt); every = max(1, int(0.05 / TU / dt))
    acc = selfacc(x, m, c) + host_acc(x, cfg["Mbh"], a0)
    snaps = []; t0 = time.time(); dist = []
    for i in range(nstep + 1):
        if i % every == 0:
            mm = measure(x[:Ns], v[:Ns], x, v, m, ms, c, a0)
            mm.update(t_gyr=i * dt * TU, d=float(np.sqrt((c * c).sum())))
            snaps.append(mm)
        v += 0.5 * dt * acc; x += dt * v
        c, ok = centre(x[:Ns], c, 1.5)
        if not ok: c, ok = centre(x[:Ns], np.median(x[:Ns], 0), 5.0)
        acc = selfacc(x, m, c) + host_acc(x, cfg["Mbh"], a0)
        v += 0.5 * dt * acc
    info["runtime_s"] = time.time() - t0
    info["snaps"] = snaps
    os.makedirs(os.path.join(HERE, "runs"), exist_ok=True)
    json.dump(info, open(os.path.join(HERE, "runs", name + ".json"), "w"), indent=0, default=float)
    print(name, f"{info['runtime_s']:.0f}s", "Mdust", f"{info['Mdust']:.2e}", "v21.5", info.get("v_at_21.5kpc"))

if __name__ == "__main__":
    kw = {}
    for a in sys.argv[2:]:
        k, val = a.split("="); kw[k] = float(val) if "." in val or "e" in val else int(val)
    run(sys.argv[1], **kw)
