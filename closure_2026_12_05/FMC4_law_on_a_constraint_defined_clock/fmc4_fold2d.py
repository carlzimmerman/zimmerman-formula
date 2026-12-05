#!/usr/bin/env python3
"""FMC4 Q2, 2-D axisymmetric fold test. POST HOC, information only.

Matter rings (baryons + sigma, the cosmic mix) and leaf rings (the C1 clock's normal congruence) on a Lagrangian grid
(R0, z0) inside a uniform sphere (which expands as FRW in Newtonian gravity), with an oblate Gaussian overdensity.
Exact softened ring-ring forces (complete elliptic integrals). The leaves carry the cuscuton-created phantom, per cell
d m_ph / dt = M_c [3 H dV - d(dV)/dt] (the C1 clock equation, criteria section 4, per leaf cell), whose field p is
the phantom's Newtonian field; the leaves' acceleration is A = -p_vec a0/(a0 - |p|) (Legendre map inverted).
Fold: the leaf map's Jacobian on the label grid reaches <= 0. Shell crossing of matter: the same for the matter map.
Known answer (eps = 0): the leaves fold at the matter's first crossing. Usage: fmc4_fold2d.py OUT.json
"""
import json, sys, time, math
import numpy as np
from scipy.special import ellipk, ellipe

T0 = time.time()
OUT = sys.argv[1]
Gk = 4.498502151469554e-06; kpc = 3.0856775814913673e19
h = 0.674; H0 = 100 * h * 1e3 / (kpc * 1e3) * 3.15576e16      # per Gyr
Om = 0.315; OL = 1 - Om
X = 5.41
FOOT = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}
rho_m0 = Om * 3 * H0**2 / (8 * math.pi * Gk)
eps_max = 0.067 / 1.067

def ring_field(Rt, zt, Rs, zs, ms, soft):
    """field (gR, gz) at targets from rings; attractive; softened by soft^2 added to dz^2"""
    R = Rt[:, None]; z = zt[:, None]; Rp = Rs[None, :]; zp = zs[None, :]
    dz2 = (z - zp)**2 + soft**2
    S = (R + Rp)**2 + dz2
    D = (R - Rp)**2 + dz2
    k2 = np.clip(4 * R * Rp / S, 0, 1 - 1e-12)
    K = ellipk(k2); E = ellipe(k2)
    sq = np.sqrt(S)
    pref = 2 * Gk * ms[None, :] / (math.pi * sq)
    gz = -pref * (z - zp) * E / D
    gR = pref / (2 * np.maximum(R, 1e-12)) * (-K + (Rp**2 - R**2 + dz2) / D * E) * (-1)
    gR = -pref / (2 * np.maximum(R, 1e-12)) * (K - (Rp**2 - R**2 + dz2) / D * E)
    return gR.sum(1), gz.sum(1)

def check_ring_field():
    """known answer: ring field vs direct sum over 4000 point masses"""
    Rs, zs, m = np.array([1.3]), np.array([0.4]), np.array([1.0])
    Rt, zt = np.array([0.7, 2.0, 0.2]), np.array([-0.3, 1.1, 0.4])
    gR, gz = ring_field(Rt, zt, Rs, zs, m, 0.0)
    ph = np.linspace(0, 2 * np.pi, 4000, endpoint=False)
    px, py = Rs[0] * np.cos(ph), Rs[0] * np.sin(ph)
    out = []
    for i in range(3):
        dx, dy, dzz = px - Rt[i], py, zs[0] - zt[i]
        d3 = (dx * dx + dy * dy + dzz * dzz)**1.5
        fx = (Gk * m[0] / 4000 * dx / d3).sum(); fz = (Gk * m[0] / 4000 * dzz / d3).sum()
        for num, ref in ((gR[i], fx), (gz[i], fz)):
            if abs(ref) > 1e-12 * Gk:
                out.append(abs(num - ref) / abs(ref))
            else:
                out.append(abs(num) / (Gk / Rs[0]**2))
    return max(out)

def a_of_t_table():
    from scipy.integrate import quad
    As = np.logspace(math.log10(1 / 101.0), 0, 3000); ts = []
    t = quad(lambda aa: 1 / (aa * H0 * math.sqrt(Om / aa**3 + OL)), 1e-8, As[0])[0]; ts.append(t)
    for i in range(1, len(As)):
        t += quad(lambda aa: 1 / (aa * H0 * math.sqrt(Om / aa**3 + OL)), As[i - 1], As[i])[0]; ts.append(t)
    return np.array(ts), As
TT, AA = a_of_t_table()

def run(Mb_sun, eps, a0_si, n=22, steps=2400, axis_ratio=0.6, z_c=5.0):
    # z_c = 5: the ICs perturb masses only (3/5 of the amplitude is in the growing mode), so a deeper seed than the
    # spherical run's z_c = 2 is used to reach crossing before z = 0 (implementation choice; the criteria fix no amplitude)
    a0k = a0_si * (3.15576e16)**2 / kpc
    Mtot = (1 + X) * Mb_sun
    qs = (3 * Mtot / (4 * math.pi * rho_m0))**(1 / 3)
    Rmax = 2.5 * qs
    dR = Rmax / n
    R0g = (np.arange(n) + 0.5) * dR
    z0g = (np.arange(-n, n) + 0.5) * dR
    RR, ZZ = np.meshgrid(R0g, z0g, indexing='ij')
    inside = RR**2 + ZZ**2 < Rmax**2
    a_i = 1 / 101.0; t_i = np.interp(a_i, AA, TT)
    dc = 1.686 * a_i * (1 + z_c)
    delta = dc * np.exp(-(RR**2 / qs**2 + ZZ**2 / (axis_ratio * qs)**2))
    m = rho_m0 * 2 * math.pi * RR * dR * dR * (1 + delta)
    idx = np.where(inside.ravel())[0]
    R = (a_i * RR).ravel()[idx]; z = (a_i * ZZ).ravel()[idx]; ms = m.ravel()[idx]
    Hi = H0 * math.sqrt(Om / a_i**3 + OL)
    vR, vz = Hi * R, Hi * z
    lR, lz, lvR, lvz = R.copy(), z.copy(), vR.copy(), vz.copy()
    mph = np.zeros_like(R)
    soft = 0.02 * qs * 0.3
    t_f = TT[-1]; dt = (t_f - t_i) / steps
    shape = RR.shape
    def jac_min(Rf, zf):
        A = np.full(shape, np.nan); B = np.full(shape, np.nan)
        A.ravel()[idx] = Rf; B.ravel()[idx] = zf
        dRdR0 = (A[2:, 1:-1] - A[:-2, 1:-1]); dRdz0 = (A[1:-1, 2:] - A[1:-1, :-2])
        dzdR0 = (B[2:, 1:-1] - B[:-2, 1:-1]); dzdz0 = (B[1:-1, 2:] - B[1:-1, :-2])
        J = dRdR0 * dzdz0 - dRdz0 * dzdR0
        inner = (RR[1:-1, 1:-1]**2 + ZZ[1:-1, 1:-1]**2) < (1.5 * qs)**2
        J = np.where(inner, J, np.nan)
        return np.nanmin(J), J
    def cell_vol(Rf, zf):
        _, J = jac_min(Rf, zf)
        Jf = np.full(shape, np.nan); Jf[1:-1, 1:-1] = J
        V = 2 * math.pi * np.abs(Rf) * np.abs(Jf.ravel()[idx]) / 4.0
        return np.nan_to_num(V)
    def acc(t, R, z, lR, lz, mph):
        a = np.interp(t, TT, AA)
        Rt = np.concatenate([R, lR]); zt = np.concatenate([z, lz])
        gR, gz = ring_field(Rt, zt, R, z, ms, soft)
        if mph.any():
            pR, pz = ring_field(Rt, zt, lR, lz, mph, soft)
        else:
            pR = np.zeros_like(Rt); pz = np.zeros_like(Rt)
        lam = OL * H0**2
        aR = gR + pR + lam * Rt; az = gz + pz + lam * zt
        Np = len(R)
        pl = np.hypot(pR[Np:], pz[Np:])
        plc = np.minimum(pl, 0.999 * a0k)
        fac = np.where(pl > 0, a0k / (a0k - plc), 0.0)
        AR = -pR[Np:] * fac; Az = -pz[Np:] * fac
        return aR[:Np], az[:Np], aR[Np:] + AR, az[Np:] + Az
    t = t_i
    V_prev = cell_vol(lR, lz)
    t_sc = None; t_fold = None; Jm_hist = []
    aR, az, alR, alz = acc(t, R, z, lR, lz, mph)
    for s in range(steps):
        a = np.interp(t, TT, AA); Ha = H0 * math.sqrt(Om / a**3 + OL)
        vR += 0.5 * dt * aR; vz += 0.5 * dt * az; lvR += 0.5 * dt * alR; lvz += 0.5 * dt * alz
        R += dt * vR; z += dt * vz; lR += dt * lvR; lz += dt * lvz
        R = np.abs(R); lR = np.abs(lR)
        t += dt
        V_new = cell_vol(lR, lz)
        Mc = eps * 1.5 * Om * H0**2 / a**3 / (4 * math.pi * Gk)
        mph = np.maximum(mph + Mc * (3 * Ha * 0.5 * (V_new + V_prev) * dt - (V_new - V_prev)), 0.0)
        V_prev = V_new
        aR, az, alR, alz = acc(t, R, z, lR, lz, mph)
        vR += 0.5 * dt * aR; vz += 0.5 * dt * az; lvR += 0.5 * dt * alR; lvz += 0.5 * dt * alz
        jm, _ = jac_min(R, z); jl, _ = jac_min(lR, lz)
        if t_sc is None and jm <= 0: t_sc = t
        if t_fold is None and jl <= 0: t_fold = t
        if s % 200 == 0:
            Jm_hist.append([float(t), float(jm), float(jl)])
        if t_sc is not None and t_fold is not None and t > 2 * t_sc:
            break
    return dict(qs_kpc=qs, t_sc_Gyr=t_sc, t_fold_Gyr=t_fold,
                fold_over_sc=(t_fold / t_sc) if (t_sc and t_fold) else None,
                z_sc=(1 / float(np.interp(t_sc, TT, AA)) - 1) if t_sc else None,
                n_rings=int(len(R)), steps_done=s + 1, phantom_over_matter=float(mph.sum() / ms.sum()),
                jac_hist=Jm_hist)

res = {}
err = check_ring_field()
res['KA_ring_field_rel_err'] = err
print(f"KA ring field vs 4000 point masses: max rel err {err:.2e}", flush=True)
for fn, a0 in FOOT.items():
    for eps in ([0.0, eps_max] if fn == 'canonical' else [eps_max]):
        t1 = time.time()
        r = run(10**10.5, eps, a0)
        res[f"{fn},logMb=10.5,eps={eps:.4f}"] = r
        print(f"[{fn}] eps {eps:.4f}: t_sc {r['t_sc_Gyr']}, t_fold {r['t_fold_Gyr']}, fold/sc {r['fold_over_sc']}, "
              f"z_sc {r['z_sc']}, phantom/matter {r['phantom_over_matter']:.3g}, rings {r['n_rings']} ({time.time()-t1:.0f} s)",
              flush=True)
res['runtime_s'] = round(time.time() - T0, 1)
with open(OUT, 'w') as fh:
    json.dump(res, fh, indent=1, default=str)
print("runtime", res['runtime_s'], "s")
