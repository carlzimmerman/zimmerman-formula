"""GTR1 core: a one-dimensional spherical Lagrangian program of the Milky Way's patch (FROZEN_CRITERIA.md).
Cold charge: shells falling by gravity alone (CPT1's D2), frozen at half their turnaround radius once they collapse.
Gas: Lagrangian hydrodynamics (gamma 5/3, artificial viscosity), cooling, a galaxy at the centre behind a wall at r_gal,
stars on a given history shape, winds of eta x SFR carrying eps of the supernovae's energy into the innermost gas zone.
Units: kpc, Gyr, Msun. Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import math
import numpy as np

G = 4.49850215e-6                      # kpc^3 / (Msun Gyr^2)
KMS = 1.02271216                       # km/s in kpc/Gyr
MSUN_G, KPC_CM, GYR_S = 1.98847e33, 3.0856776e21, 3.15576e16
MP_G, KB = 1.67262e-24, 1.380649e-16
MU, XH, GAM = 0.59, 0.75, 5.0 / 3.0
NAT = 5.41
A0 = {"alt": 1.1312e-10, "canonical": 9.3603e-11}          # m s^-2 (CPT1)
A0_KPC = {k: v * GYR_S ** 2 / (KPC_CM / 100.0) for k, v in A0.items()}   # kpc / Gyr^2
E_SN_PER_MSUN = 0.010 * 1e51 / MSUN_G * (GYR_S / KPC_CM) ** 2           # (kpc/Gyr)^2 per Msun formed, x eps: specific energy units
# E per Msun formed in erg divided by Msun in g gives erg/g = (cm/s)^2; (cm/s)^2 -> (kpc/Gyr)^2 multiply by (GYR_S/KPC_CM)^2

class Cosmo:
    def __init__(self, om=0.315, h=0.674, ol=None):
        self.om, self.h = om, h; self.ol = 1 - om if ol is None else ol
        self.H0 = h * 100.0 * KMS / 1000.0                  # 1/Gyr
        self.rhoc = 3 * self.H0 ** 2 / (8 * math.pi * G)    # Msun/kpc^3
    def E(self, z): return math.sqrt(self.om * (1 + z) ** 3 + self.ol)
    def t(self, z):
        if self.ol == 0: return 2 / (3 * self.H0) * (1 + z) ** -1.5
        return 2 / (3 * self.H0 * math.sqrt(self.ol)) * math.asinh(math.sqrt(self.ol / self.om) * (1 + z) ** -1.5)
    def z_of_t(self, t):
        if self.ol == 0: return (1.5 * self.H0 * t) ** (-2 / 3) - 1
        return (math.sinh(1.5 * self.H0 * math.sqrt(self.ol) * t) / math.sqrt(self.ol / self.om)) ** (-2 / 3) - 1
    def growth(self, z):                                     # linear growth D(a), unnormalised (Heath 1977 integral)
        a = 1 / (1 + z); n = 2000; s = 0.0
        for i in range(n):
            ai = (i + 0.5) * a / n; s += 1 / (ai * math.sqrt(self.om / ai ** 3 + self.ol)) ** 3 * a / n
        return 2.5 * self.om * math.sqrt(self.om / a ** 3 + self.ol) * s

def cooling_rate(rho, e, lam_fn, boost=1.0):
    """energy lost per unit mass per Gyr, (kpc/Gyr)^2 / Gyr; rho in Msun/kpc^3, e specific internal energy (kpc/Gyr)^2"""
    T = e * (GAM - 1) * MU * MP_G / KB * (KPC_CM / GYR_S) ** 2
    rho_cgs = rho * MSUN_G / KPC_CM ** 3
    nen = 0.704 * (rho_cgs / MP_G) ** 2                      # n_e n_i = 0.704 (rho/m_p)^2 at 0.3 Zsun (Tozzi & Norman 2001, sec. 2)
    lam = lam_fn(T) * boost                                  # erg cm^3 / s, multiplies n_e n_i
    rate_cgs = nen * lam / rho_cgs                           # erg / g / s
    return rate_cgs * GYR_S * (GYR_S / KPC_CM) ** 2, T

class Run:
    def __init__(self, Mp, mah, sfh_shape, lam_fn, eps=0.1, eta=1.0, pull="P1", foot="alt", n=240, zi=60.0, zmin_seed=10.0,
                 cosmo=None, rgal_frac=0.1, cool_boost=1.0, m_form=90e9, R_ret=0.4, log=None):
        self.c = cosmo or Cosmo(); self.Mp = Mp; self.mah = mah; self.sfh = sfh_shape; self.lam = lam_fn
        self.eps, self.eta, self.pull, self.foot = eps, eta, pull, foot
        self.rgal_frac, self.cool_boost, self.m_form, self.R = rgal_frac, cool_boost, m_form, R_ret
        c = self.c; self.zi = zi; self.ti = c.t(zi)
        fb = 1 / (1 + NAT)
        # Lagrangian masses (total) of shell edges: from the seed M(z=zmin_seed) to Mp, log spaced
        Mseed = mah(zmin_seed) * Mp
        Medge = np.geomspace(Mseed, Mp, n + 1)
        self.Mseed = Mseed
        # collapse redshift of each edge from the accretion history: mah(z) = M(z)/M0
        zc = np.array([self._z_of_frac(m / Mp) for m in Medge])
        Dz = lambda z: c.growth(z)
        Di = Dz(zi)
        dc = 1.686
        delta_i = np.array([dc * Di / Dz(z) for z in zc])                # linear overdensity of the enclosed mass at zi
        rho_i = c.om * c.rhoc * (1 + zi) ** 3
        Hi = c.H0 * c.E(zi)
        r_i = (3 * Medge / (4 * math.pi * rho_i * (1 + delta_i))) ** (1 / 3)
        f_i = c.om * (1 + zi) ** 3 / c.E(zi) ** 2                         # growth rate ~ Omega_m(z)^0.55
        v_i = Hi * r_i * (1 - f_i ** 0.55 * delta_i / 3)
        self.zc_target = zc
        # cold shells at the edges; gas zones between edges
        self.rc, self.vc_, self.Mc_edge = r_i.copy(), v_i.copy(), Medge * (1 - fb)
        self.rta = np.zeros(n + 1); self.frozen = np.zeros(n + 1, bool); self.tcol = np.full(n + 1, np.nan)
        self.rg, self.ug = r_i.copy(), v_i.copy()                      # gas zone edges
        self.dm = np.diff(Medge) * fb                                  # gas zone masses
        T0 = 2.73 * (1 + zi) ** 2 / (1 + 200.0)                       # adiabatically cooled gas after decoupling (~z 200)
        self.e = np.full(n, KB * T0 / ((GAM - 1) * MU * MP_G) * (GYR_S / KPC_CM) ** 2)
        self.seed_cold = Mseed * (1 - fb); self.seed_gas = Mseed * fb   # point mass at the centre; its gas joins the galaxy at zmin_seed
        self.t = self.ti; self.res = 0.0; self.stars = 0.0; self.formed = 0.0; self.wind_out = 0.0
        self.Mb0 = Mp * fb; self.seed_joined = False
        self.rwall = 0.0; self.absorbed = 0.0
        self.tlast_out = np.full(n, np.nan)                            # last time a zone crossed R_vir outward
        self.Tmax = np.full(n, T0)                                     # highest temperature each zone has had (addendum 1)
        self.m_w_total = 0.0
        self.log = log
        # normalise the star formation history so that m_form is formed by today
        t0 = c.t(0.0); ts = np.linspace(self.ti, t0, 4000); self.sfr_norm = m_form / np.trapz([self.sfh(c.z_of_t(x)) for x in ts], ts)

    def _z_of_frac(self, f):
        lo, hi = 0.0, 60.0
        if self.mah(hi) > f: return hi
        for _ in range(80):
            mid = (lo + hi) / 2
            if self.mah(mid) > f: lo = mid
            else: hi = mid
        return (lo + hi) / 2

    def rvir(self):
        idx = np.where(self.frozen)[0]
        return float(self.rc[idx].max()) if idx.size else 0.0

    def mass_inside(self, r):
        """total mass inside radii r (array): cold shells (edge masses are enclosed masses), gas zones, galaxy, seed"""
        # cold: enclosed cold mass at radius r = cold mass of shells with rc < r; shells carry increments
        order = np.argsort(self.rc); rc_s = self.rc[order]
        dmc = np.diff(np.concatenate([[0.0], self.Mc_edge]))[order]; dmc[0] += 0.0
        cum_c = np.concatenate([[0.0], np.cumsum(dmc)])
        mc = cum_c[np.searchsorted(rc_s, r, side="right")] + self.seed_cold
        rmid = 0.5 * (self.rg[1:] + self.rg[:-1])
        order_g = np.argsort(rmid); cum_g = np.concatenate([[0.0], np.cumsum(self.dm[order_g])])
        mg = cum_g[np.searchsorted(rmid[order_g], r, side="right")]
        mgal = self.res + self.stars + (0.0 if self.seed_joined else self.seed_gas)
        return mc + mg + mgal, mg + mgal

    fixed_vc = None
    dropout = True
    wall_fixed = None
    P_out = 0.0
    def accel(self, r, cold=False):
        if self.fixed_vc is not None: return -self.fixed_vc ** 2 / np.maximum(r, 1e-3)
        m, mb = self.mass_inside(r)
        r = np.maximum(r, 1e-3)
        gN = G * m / r ** 2
        if self.pull == "P2" and not cold:               # cold charge falls by gravity alone (CPT1 D2); only gas feels the law
            gb = G * mb / r ** 2; a0 = A0_KPC[self.foot]
            gl = gb * (0.5 + np.sqrt(0.25 + a0 / np.maximum(gb, 1e-30)))
            Rv = self.rvir()                                  # addendum 1: the law only inside the bound body
            gN = np.where(r <= Rv, np.maximum(gN, gl), gN) if Rv > 0 else gN
        z = self.c.z_of_t(self.t)
        return -gN + self.c.H0 ** 2 * self.c.ol * r

    def step(self, dt):
        c = self.c; z = c.z_of_t(self.t)
        # ---- cold shells ----
        live = ~self.frozen
        if live.any():
            # second-order leapfrog (kick-drift-kick)
            self.vc_[live] += 0.5 * dt * self.accel(self.rc[live], True); self.rc[live] += self.vc_[live] * dt
            self.vc_[live] += 0.5 * dt * self.accel(self.rc[live], True)
            turn = live & (self.vc_ < 0) & (self.rta == 0)
            self.rta[turn] = self.rc[turn]
            col = live & (self.rta > 0) & (self.rc <= 0.25 * self.rta)   # at 1.94 of the turnaround time (2 = collapse); placed at half the turnaround radius
            self.rc[col] = 0.5 * self.rta[col]; self.vc_[col] = 0.0; self.frozen[col] = True; self.tcol[col] = self.t
        Rv = self.rvir()
        # ---- the galaxy's wall ----
        if not self.seed_joined and z <= 10.0:
            self.res += self.seed_gas; self.seed_joined = True
        rg_target = max(2.0, self.rgal_frac * Rv) if Rv > 0 else 0.0
        self.rwall = rg_target if self.wall_fixed is None else self.wall_fixed
        # ---- gas ----
        r, u, dm, e = self.rg, self.ug, self.dm, self.e
        vol = 4 * math.pi / 3 * (r[1:] ** 3 - r[:-1] ** 3)
        rho = dm / np.maximum(vol, 1e-30)
        P = (GAM - 1) * rho * e
        du = u[1:] - u[:-1]
        q = np.where(du < 0, 2.0 * rho * du ** 2, 0.0)
        Pq = P + q
        # force on interior edges
        acc = np.zeros_like(u)
        mavg = 0.5 * (dm[1:] + dm[:-1])
        acc[1:-1] = -4 * math.pi * r[1:-1] ** 2 * (Pq[1:] - Pq[:-1]) / mavg
        acc[-1] = -4 * math.pi * r[-1] ** 2 * (self.P_out - Pq[-1]) / (0.5 * dm[-1])          # outer edge: vacuum outside (far in the Hubble flow)
        acc[0] = -4 * math.pi * r[0] ** 2 * (Pq[0] - 0.0) / (0.5 * dm[0])               # inner edge: vacuum or wall
        u_half = u + (acc + self.accel(r)) * 0.5 * dt                 # pressure from the start of the step; gravity kick-drift-kick
        r_new = r + u_half * dt
        u_new = u_half + (acc + self.accel(r_new)) * 0.5 * dt
        if self.rwall > 0 and r_new[0] <= self.rwall:
            r_new[0] = self.rwall; u_new[0] = 0.0
        r_new[0] = max(r_new[0], 0.0)
        if self.rwall == 0 and r_new[0] <= 0: r_new[0] = 0.0; u_new[0] = 0.0
        vol_new = 4 * math.pi / 3 * (r_new[1:] ** 3 - r_new[:-1] ** 3)
        dV = vol_new - vol
        e = e - Pq * dV / dm
        # cooling (only once the zone is hot or dense; none below 1e4 K)
        rho_new = dm / np.maximum(vol_new, 1e-30)
        cr, T = cooling_rate(rho_new, np.maximum(e, 1e-30), self.lam, self.cool_boost)
        e_floor = KB * 1e4 / ((GAM - 1) * MU * MP_G) * (GYR_S / KPC_CM) ** 2
        cool = np.where(T > 1e4, cr, 0.0)
        e = np.where(e > e_floor, np.maximum(e_floor, e * np.exp(-cool * dt / np.maximum(e, 1e-30))), e)
        e = np.maximum(e, 1e-12)
        self.rg, self.ug, self.e = r_new, u_new, e
        self.Tmax = np.maximum(self.Tmax, T)
        # ---- stars and winds ----
        sfr = self.sfr_norm * self.sfh(z)
        want = sfr * dt
        need_per = (1 - self.R) + self.eta
        form = min(want, self.res / need_per) if need_per > 0 else want
        self.formed += form; self.stars += (1 - self.R) * form; self.res -= (1 - self.R) * form
        mw = self.eta * form; Ew = self.eps * E_SN_PER_MSUN * form
        if self.dm.size and self.rwall > 0 and (mw > 0 or Ew > 0):
            self.res -= mw; self.m_w_total += mw
            rmid = 0.5 * (self.rg[1:] + self.rg[:-1])
            k = max(4, int(np.searchsorted(rmid, 2.0 * self.rwall)))          # the wind is shared by the gas within twice r_gal (at least 4 zones), by mass
            k = min(k, self.dm.size); w = self.dm[:k] / self.dm[:k].sum()
            self.e[:k] = (self.e[:k] * self.dm[:k] + Ew * w) / (self.dm[:k] + mw * w); self.dm[:k] += mw * w
        # ---- absorb zones that cooled against the wall, or fell inside it ----
        self.can_radiate = bool(np.any(self.lam(np.array([1e5, 1e6, 1e7])) > 0))
        T0 = self.e[0] * (GAM - 1) * MU * MP_G / KB * (KPC_CM / GYR_S) ** 2
        while self.dm.size > 1 and self.rwall > 0 and ((self.rg[1] <= self.rwall * 1.0001) or (self.rg[0] <= self.rwall * 1.0001 and T0 < 3e4 and self.can_radiate)):
            self.res += self.dm[0]; self.absorbed += self.dm[0]
            self.dm, self.e, self.tlast_out, self.Tmax = self.dm[1:], self.e[1:], self.tlast_out[1:], self.Tmax[1:]
            self.rg, self.ug = self.rg[1:], self.ug[1:]
            T0 = self.e[0] * (GAM - 1) * MU * MP_G / KB * (KPC_CM / GYR_S) ** 2
        # ---- gas that has cooled inside R_vir rains onto the galaxy (drop-out); its room goes to the zone above ----
        if Rv > 0 and self.dm.size > 2 and self.dropout:
            T = self.e * (GAM - 1) * MU * MP_G / KB * (KPC_CM / GYR_S) ** 2
            rmid = 0.5 * (self.rg[1:] + self.rg[:-1])
            drop = np.where((T < 3e4) & (rmid < Rv) & (self.Tmax > 1e5))[0]          # addendum 1: only gas once heated
            drop = drop[drop < self.dm.size - 1]
            if drop.size:
                self.res += float(self.dm[drop].sum()); self.absorbed += float(self.dm[drop].sum())
                keep = np.ones(self.dm.size, bool); keep[drop] = False
                keep_e = np.ones(self.rg.size, bool); keep_e[drop + 1] = False          # remove each dropped zone's outer edge
                keep_e[0] = True
                self.rg, self.ug = self.rg[keep_e], self.ug[keep_e]
                self.dm, self.e, self.tlast_out, self.Tmax = self.dm[keep], self.e[keep], self.tlast_out[keep], self.Tmax[keep]
        # ---- record crossings of R_vir outward ----
        if Rv > 0:
            rmid = 0.5 * (self.rg[1:] + self.rg[:-1]); umid = 0.5 * (self.ug[1:] + self.ug[:-1])
            out = (rmid > Rv) & (umid > 0) & (rmid - umid * dt <= Rv)
            self.tlast_out[out] = self.t
        self.t += dt

    def dt_max(self):
        r, u, dm, e = self.rg, self.ug, self.dm, self.e
        dr = np.maximum(r[1:] - r[:-1], 1e-6)
        cs = np.sqrt(GAM * (GAM - 1) * np.maximum(e, 0))
        du = np.abs(u[1:] - u[:-1])
        d1 = 0.25 * np.min(dr / (cs + du + 1e-9))
        live = ~self.frozen
        d2 = 0.01 * np.min(self.rc[live] / (np.abs(self.vc_[live]) + 1e-9)) if live.any() else 1.0
        d3 = 0.02 * np.min(np.maximum(r[1:], 1e-3) / (np.abs(u[1:]) + 1e-9))
        return max(min(d1, d2, d3, 0.005), 2e-6)

    def run(self, z_end=0.0, progress=None):
        t_end = self.c.t(z_end); k = 0
        while self.t < t_end:
            dt = min(self.dt_max(), t_end - self.t)
            self.step(dt); k += 1
            if progress and k % 5000 == 0: progress(self)
        self.nsteps = k
        return self.summary()

    def summary(self):
        Rv = self.rvir(); rmid = 0.5 * (self.rg[1:] + self.rg[:-1]); umid = 0.5 * (self.ug[1:] + self.ug[:-1])
        inside = rmid <= Rv
        gal = self.res + self.stars
        T = self.e * (GAM - 1) * MU * MP_G / KB * (KPC_CM / GYR_S) ** 2
        out = ~inside
        m_out = float(self.dm[out].sum())
        s = dict(Rvir=Rv, galaxy=gal, reservoir=self.res, stars=self.stars, formed=self.formed,
                 gas_in=float(self.dm[inside].sum()), gas_out=m_out, b_in=float(self.dm[inside].sum()) + gal,
                 hot_in=float(self.dm[inside & (T > 1e5)].sum()),
                 r_out=float((self.dm[out] * rmid[out]).sum() / m_out) if m_out > 0 else float("nan"),
                 u_out=float((self.dm[out] * umid[out]).sum() / m_out) / KMS if m_out > 0 else float("nan"),
                 t_cross=float(np.nansum(self.dm[out] * self.tlast_out[out]) / np.sum(self.dm[out][~np.isnan(self.tlast_out[out])])) if m_out > 0 and np.any(~np.isnan(self.tlast_out[out])) else float("nan"),
                 out_crossed=float(np.sum(self.dm[out][~np.isnan(self.tlast_out[out])])),
                 mass_total=float(self.dm.sum()) + gal + (0.0 if self.seed_joined else self.seed_gas),
                 Mb0=self.Mb0, nsteps=getattr(self, "nsteps", 0),
                 T_in_mw=float((self.dm[inside & (T > 1e5)] * T[inside & (T > 1e5)]).sum() / max(self.dm[inside & (T > 1e5)].sum(), 1e-30)),
                 Mvir_tot=float(self.mass_inside(np.array([Rv]))[0][0]) if Rv > 0 else 0.0,
                 frac_collapsed=float(self.frozen.mean()))
        return s
