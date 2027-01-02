"""GTR2 core: GTR1's program (gtr1_core.py, with its addendum 1, imported unchanged) with two channels (FROZEN_CRITERIA.md).
Two gas columns share the pull: the cone (a fraction f_cone of every gas shell, where the winds go) and the rest.
Cold streams: a zone never above 1e5 K that first falls inside R_vir gives a fraction f_s(M_vir, z) of its mass straight to the galaxy.
With f_cone = 1 and f_s = 0 the step is GTR1's, operation for operation (check K5).
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import math, os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "GTR1_following_the_gas_out"))
from gtr1_core import Run, Cosmo, cooling_rate, G, KMS, MSUN_G, KPC_CM, GYR_S, MP_G, KB, MU, GAM, A0_KPC, E_SN_PER_MSUN

class Col:
    __slots__ = ("rg", "ug", "dm", "e", "Tmax", "tout", "entered")
    def __init__(self, rg, ug, dm, e, Tmax, tout):
        self.rg, self.ug, self.dm, self.e, self.Tmax, self.tout = rg, ug, dm, e, Tmax, tout
        self.entered = np.zeros(dm.size, bool)

TK = (GAM - 1) * MU * MP_G / KB * (KPC_CM / GYR_S) ** 2          # specific internal energy -> temperature

class TwoRun(Run):
    def __init__(self, *a, f_cone=1.0, fs_fn=None, **kw):
        super().__init__(*a, **kw)
        self.f_cone, self.fs_fn = f_cone, fs_fn
        self.streamed = 0.0
        w = [f_cone] + ([1.0 - f_cone] if f_cone < 1.0 else [])
        self.cols = [Col(self.rg.copy(), self.ug.copy(), self.dm * wk, self.e.copy(), self.Tmax.copy(), self.tlast_out.copy()) for wk in w]

    def mass_inside(self, r):
        order = np.argsort(self.rc); rc_s = self.rc[order]
        dmc = np.diff(np.concatenate([[0.0], self.Mc_edge]))[order]; dmc[0] += 0.0
        cum_c = np.concatenate([[0.0], np.cumsum(dmc)])
        mc = cum_c[np.searchsorted(rc_s, r, side="right")] + self.seed_cold
        mg = 0.0
        for cl in self.cols:
            rmid = 0.5 * (cl.rg[1:] + cl.rg[:-1])
            order_g = np.argsort(rmid); cum_g = np.concatenate([[0.0], np.cumsum(cl.dm[order_g])])
            mg = mg + cum_g[np.searchsorted(rmid[order_g], r, side="right")]
        mgal = self.res + self.stars + (0.0 if self.seed_joined else self.seed_gas)
        return mc + mg + mgal, mg + mgal

    def _hydro(self, cl, dt):
        r, u, dm, e = cl.rg, cl.ug, cl.dm, cl.e
        vol = 4 * math.pi / 3 * (r[1:] ** 3 - r[:-1] ** 3)
        rho = dm / np.maximum(vol, 1e-30)
        P = (GAM - 1) * rho * e
        du = u[1:] - u[:-1]
        q = np.where(du < 0, 2.0 * rho * du ** 2, 0.0)
        Pq = P + q
        acc = np.zeros_like(u)
        mavg = 0.5 * (dm[1:] + dm[:-1])
        acc[1:-1] = -4 * math.pi * r[1:-1] ** 2 * (Pq[1:] - Pq[:-1]) / mavg
        acc[-1] = -4 * math.pi * r[-1] ** 2 * (self.P_out - Pq[-1]) / (0.5 * dm[-1])
        acc[0] = -4 * math.pi * r[0] ** 2 * (Pq[0] - 0.0) / (0.5 * dm[0])
        u_half = u + (acc + self.accel(r)) * 0.5 * dt
        r_new = r + u_half * dt
        u_new = u_half + (acc + self.accel(r_new)) * 0.5 * dt
        if self.rwall > 0 and r_new[0] <= self.rwall:
            r_new[0] = self.rwall; u_new[0] = 0.0
        r_new[0] = max(r_new[0], 0.0)
        if self.rwall == 0 and r_new[0] <= 0: r_new[0] = 0.0; u_new[0] = 0.0
        vol_new = 4 * math.pi / 3 * (r_new[1:] ** 3 - r_new[:-1] ** 3)
        dV = vol_new - vol
        e = e - Pq * dV / dm
        rho_new = dm / np.maximum(vol_new, 1e-30)
        cr, T = cooling_rate(rho_new, np.maximum(e, 1e-30), self.lam, self.cool_boost)
        e_floor = KB * 1e4 / ((GAM - 1) * MU * MP_G) * (GYR_S / KPC_CM) ** 2
        cool = np.where(T > 1e4, cr, 0.0)
        e = np.where(e > e_floor, np.maximum(e_floor, e * np.exp(-cool * dt / np.maximum(e, 1e-30))), e)
        e = np.maximum(e, 1e-12)
        return r_new, u_new, e, T

    def step(self, dt):
        c = self.c; z = c.z_of_t(self.t)
        live = ~self.frozen
        if live.any():
            self.vc_[live] += 0.5 * dt * self.accel(self.rc[live], True); self.rc[live] += self.vc_[live] * dt
            self.vc_[live] += 0.5 * dt * self.accel(self.rc[live], True)
            turn = live & (self.vc_ < 0) & (self.rta == 0)
            self.rta[turn] = self.rc[turn]
            col = live & (self.rta > 0) & (self.rc <= 0.25 * self.rta)
            self.rc[col] = 0.5 * self.rta[col]; self.vc_[col] = 0.0; self.frozen[col] = True; self.tcol[col] = self.t
        Rv = self.rvir()
        if not self.seed_joined and z <= 10.0:
            self.res += self.seed_gas; self.seed_joined = True
        rg_target = max(2.0, self.rgal_frac * Rv) if Rv > 0 else 0.0
        self.rwall = rg_target if self.wall_fixed is None else self.wall_fixed
        # ---- gas: every column from the same start of step, then committed ----
        new = [self._hydro(cl, dt) for cl in self.cols]
        for cl, (r_new, u_new, e, T) in zip(self.cols, new):
            cl.rg, cl.ug, cl.e = r_new, u_new, e
            cl.Tmax = np.maximum(cl.Tmax, T)
        # ---- stars, and winds into the cone (column 0) ----
        sfr = self.sfr_norm * self.sfh(z)
        want = sfr * dt
        need_per = (1 - self.R) + self.eta
        form = min(want, self.res / need_per) if need_per > 0 else want
        self.formed += form; self.stars += (1 - self.R) * form; self.res -= (1 - self.R) * form
        mw = self.eta * form; Ew = self.eps * E_SN_PER_MSUN * form
        A = self.cols[0]
        if A.dm.size and self.rwall > 0 and (mw > 0 or Ew > 0):
            self.res -= mw; self.m_w_total += mw
            rmid = 0.5 * (A.rg[1:] + A.rg[:-1])
            k = max(4, int(np.searchsorted(rmid, 2.0 * self.rwall)))
            k = min(k, A.dm.size); w = A.dm[:k] / A.dm[:k].sum()
            A.e[:k] = (A.e[:k] * A.dm[:k] + Ew * w) / (A.dm[:k] + mw * w); A.dm[:k] += mw * w
        for cl in self.cols:
            # ---- cold streams: never-heated gas first falling inside R_vir ----
            if Rv > 0 and self.fs_fn is not None:
                rmid = 0.5 * (cl.rg[1:] + cl.rg[:-1])
                newin = (~cl.entered) & (rmid < Rv)
                if newin.any():
                    cl.entered |= newin
                    cold = newin & (cl.Tmax < 1e5)
                    if cold.any():
                        fs = float(self.fs_fn(self.Mvir_now(Rv), z))
                        take = cl.dm[cold] * fs
                        keep_min = 1e-6 * cl.dm[cold]                         # a zone is never emptied (Lagrangian)
                        take = np.minimum(take, cl.dm[cold] - keep_min)
                        cl.dm[cold] -= take; self.res += float(take.sum()); self.streamed += float(take.sum())
            # ---- absorb zones that cooled against the wall, or fell inside it ----
            T0 = cl.e[0] * TK
            while cl.dm.size > 1 and self.rwall > 0 and ((cl.rg[1] <= self.rwall * 1.0001) or (cl.rg[0] <= self.rwall * 1.0001 and T0 < 3e4)):
                self.res += cl.dm[0]; self.absorbed += cl.dm[0]
                cl.dm, cl.e, cl.tout, cl.Tmax, cl.entered = cl.dm[1:], cl.e[1:], cl.tout[1:], cl.Tmax[1:], cl.entered[1:]
                cl.rg, cl.ug = cl.rg[1:], cl.ug[1:]
                T0 = cl.e[0] * TK
            # ---- drop-out of gas once heated, now cooled, inside R_vir ----
            if Rv > 0 and cl.dm.size > 2 and self.dropout:
                T = cl.e * TK
                rmid = 0.5 * (cl.rg[1:] + cl.rg[:-1])
                drop = np.where((T < 3e4) & (rmid < Rv) & (cl.Tmax > 1e5))[0]
                drop = drop[drop < cl.dm.size - 1]
                if drop.size:
                    self.res += float(cl.dm[drop].sum()); self.absorbed += float(cl.dm[drop].sum())
                    keep = np.ones(cl.dm.size, bool); keep[drop] = False
                    keep_e = np.ones(cl.rg.size, bool); keep_e[drop + 1] = False
                    keep_e[0] = True
                    cl.rg, cl.ug = cl.rg[keep_e], cl.ug[keep_e]
                    cl.dm, cl.e, cl.tout, cl.Tmax, cl.entered = cl.dm[keep], cl.e[keep], cl.tout[keep], cl.Tmax[keep], cl.entered[keep]
            if Rv > 0:
                rmid = 0.5 * (cl.rg[1:] + cl.rg[:-1]); umid = 0.5 * (cl.ug[1:] + cl.ug[:-1])
                out = (rmid > Rv) & (umid > 0) & (rmid - umid * dt <= Rv)
                cl.tout[out] = self.t
        self.t += dt

    def Mvir_now(self, Rv):
        return float(self.mass_inside(np.array([Rv]))[0][0])

    def dt_max(self):
        d = 0.005
        for cl in self.cols:
            r, u, e = cl.rg, cl.ug, cl.e
            dr = np.maximum(r[1:] - r[:-1], 1e-6)
            cs = np.sqrt(GAM * (GAM - 1) * np.maximum(e, 0))
            du = np.abs(u[1:] - u[:-1])
            d = min(d, 0.25 * np.min(dr / (cs + du + 1e-9)), 0.02 * np.min(np.maximum(r[1:], 1e-3) / (np.abs(u[1:]) + 1e-9)))
        live = ~self.frozen
        d2 = 0.01 * np.min(self.rc[live] / (np.abs(self.vc_[live]) + 1e-9)) if live.any() else 1.0
        return max(min(d, d2), 2e-6)

    def summary(self):
        Rv = self.rvir(); gal = self.res + self.stars
        tot = dict(gas_in=0.0, gas_out=0.0, hot_in=0.0, hotT=0.0, rout=0.0, uout=0.0, crossed=0.0, tcross=0.0, gas=0.0, hot_in_cone=0.0)
        finite = True
        for i, cl in enumerate(self.cols):
            rmid = 0.5 * (cl.rg[1:] + cl.rg[:-1]); umid = 0.5 * (cl.ug[1:] + cl.ug[:-1]); T = cl.e * TK
            finite &= bool(np.all(np.isfinite(cl.rg)) and np.all(np.isfinite(cl.ug)) and np.all(np.isfinite(cl.e)))
            ins = rmid <= Rv; out = ~ins; hot = ins & (T > 1e5)
            tot["gas_in"] += float(cl.dm[ins].sum()); tot["gas_out"] += float(cl.dm[out].sum()); tot["gas"] += float(cl.dm.sum())
            tot["hot_in"] += float(cl.dm[hot].sum()); tot["hotT"] += float((cl.dm[hot] * T[hot]).sum())
            if i == 0: tot["hot_in_cone"] = float(cl.dm[hot].sum())
            tot["rout"] += float((cl.dm[out] * rmid[out]).sum()); tot["uout"] += float((cl.dm[out] * umid[out]).sum())
            cr = out & ~np.isnan(cl.tout); tot["crossed"] += float(cl.dm[cr].sum()); tot["tcross"] += float((cl.dm[cr] * cl.tout[cr]).sum())
        go = tot["gas_out"]
        return dict(Rvir=Rv, galaxy=gal, reservoir=self.res, stars=self.stars, formed=self.formed,
                    gas_in=tot["gas_in"], gas_out=go, b_in=tot["gas_in"] + gal, hot_in=tot["hot_in"], hot_in_cone=tot["hot_in_cone"],
                    T_in_mw=tot["hotT"] / max(tot["hot_in"], 1e-30),
                    r_out=tot["rout"] / go if go > 0 else float("nan"), u_out=tot["uout"] / go / KMS if go > 0 else float("nan"),
                    out_crossed=tot["crossed"], t_cross=tot["tcross"] / tot["crossed"] if tot["crossed"] > 0 else float("nan"),
                    streamed=self.streamed, finite=finite,
                    mass_total=tot["gas"] + gal + (0.0 if self.seed_joined else self.seed_gas), Mb0=self.Mb0,
                    nsteps=getattr(self, "nsteps", 0),
                    Mvir_tot=self.Mvir_now(Rv) if Rv > 0 else 0.0, frac_collapsed=float(self.frozen.mean()))
