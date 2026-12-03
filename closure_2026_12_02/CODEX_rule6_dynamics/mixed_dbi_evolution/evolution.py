"""Finite-volume D0 clock and live baryons at leading weak-field order."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import solve_banded
from scipy.optimize import brentq
from scipy.special import spherical_jn

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(HERE.parent / "mixed_evolution"))
import evolve as ev

FIT = json.loads((ROOT / "closure_2026_11_07/F1A_primary_cmb_audit/f1a.json").read_text())
KR1 = json.loads((ROOT / "closure_2026_11_08/KR1_running_k_mass/kr1.json").read_text())
K, G, C = ev.L.K, ev.L.G, ev.C


class DbiClock:
    def __init__(self, footing, radius, cells):
        model = KR1["footings"][footing]["D0"]
        fit = FIT[footing]["best_B2"]
        self.cos = ev.L.Cosmo(fit["h"], fit["oc"], fit["ob"])
        self.mu = model["mu"] / 1000  # inverse kpc
        self.qmax = 1 / np.sqrt(model["lam"])
        self.dstar = self.mu**2 * C**2 * self.qmax / K
        self.hsat = C**2 * self.qmax
        self.a0 = ev.L.a0_of(footing)
        self.b = 4 * self.a0**2 / (C**2 * G)
        self.stiff = K / 2 * {"canonical": .0217, "alt": .0229}[footing]**2
        self.X = np.linspace(0, radius, cells + 1)
        self.volume0 = 4 * np.pi / 3 * np.diff(self.X**3)
        self.mass = self.cos.nbar0 * (4*np.pi/3) * self.X**3
        self.flux = np.zeros_like(self.X)
        self.max_resid = self.max_pole_fraction = self.max_pi = 0.0
        self.min_dust = np.inf
        self.mass_error = self.pi_to_dust = self.stiff_weakness = 0.

    def dh(self, left, right, difference):
        """h(right)-h(left), with a separately resolved density difference."""
        z0, z1 = left / self.dstar, right / self.dstar
        r0, r1 = np.hypot(1, z0), np.hypot(1, z1)
        same = z0 * z1 > 0
        # Rationalized slope stays finite near either DBI pole. For opposite
        # signs the two original terms add in magnitude and are safe directly.
        out = self.hsat * (z1 / r1 - z0 / r0)
        return np.where(same, self.hsat * (difference/self.dstar) * (z1+z0)
                        / (r0*r1*np.where(same, z1*r0+z0*r1, 1.0)), out)

    def field(self, a, xc):
        r = a * xc
        vol = 4*np.pi/3 * np.diff(r**3)
        dx = (r[2:] - r[:-2]) / 2
        dbar = self.cos.nbar0 / a**3
        dn = dbar * (np.diff(self.X**3)/np.diff(xc**3) - 1)
        gf = G / r[1:-1]**2
        flux = self.flux
        def terms(q):
            pi = np.diff(q) / vol
            dd = dn - pi
            dust = dbar + dd
            fp, fpp = ev.blend(pi, self.b)
            y = gf * q[1:-1]
            if np.max(abs(y)) >= self.a0:
                raise ArithmeticError("constitutive pole")
            force_law = y / (1-abs(y)/self.a0)
            dh = self.dh(dust[:-1], dust[1:], np.diff(dd))
            resid = dh - self.stiff*np.diff(fp) + dx*force_law
            return pi,dust,fp,fpp,y,force_law,dh,resid

        state = terms(flux)
        for _ in range(60):
            pi,dust,fp,fpp,y,force_law,dh,resid = state
            scale = max(np.max(abs(dh)), np.max(self.stiff*abs(np.diff(fp))),
                        np.max(dx*abs(force_law)), 1e-20)
            # dd itself is a subtraction of two large excess densities. Its
            # roundoff, propagated through h', gives the attainable residual.
            hp = self.hsat/self.dstar / np.hypot(1, dust/self.dstar)**3
            rounding = 32*np.finfo(float).eps * np.max(hp*(abs(dn)+abs(pi)))
            err = np.max(abs(resid))/scale
            norm = np.max(abs(resid))
            if norm <= 2e-9*scale + rounding:
                break
            inv = (hp + self.stiff*fpp) / vol
            matrix = np.zeros((3, len(y)))
            matrix[0,1:] = -inv[1:-1]
            matrix[1] = inv[:-1]+inv[1:] + dx*gf/(1-abs(y)/self.a0)**2
            matrix[2,:-1] = -inv[1:-1]
            correction = solve_banded((1,1), matrix, -resid)
            step = 1.
            trial = flux.copy()
            while step >= 2**-24:
                trial[1:-1] = flux[1:-1]+step*correction
                if np.max(abs(gf*trial[1:-1])) < .995*self.a0:
                    candidate = terms(trial)
                    if np.max(abs(candidate[-1])) <= (1-1e-4*step)*norm:
                        flux[:] = trial
                        state = candidate
                        break
                step /= 2
            else:
                raise ArithmeticError(f"clock root line search stalled at a={a}, relative residual {err}")
        else:
            raise ArithmeticError(f"D0 clock constraint failed at a={a}, relative residual {err}")
        self.max_resid = max(self.max_resid, err)
        self.max_pole_fraction = max(self.max_pole_fraction, np.max(abs(y))/self.a0)
        self.min_dust = min(self.min_dust, np.min(dust/dbar))
        self.max_pi = max(self.max_pi, np.max(pi/self.b))
        self.mass_error = max(self.mass_error,
                              abs(np.sum(dust*vol) / self.mass[-1] - 1),
                              abs(np.sum(pi*vol)) / self.mass[-1])
        self.pi_to_dust = max(self.pi_to_dust, np.max(abs(pi)/np.maximum(abs(dust), 1.e-30)))
        self.stiff_weakness = max(self.stiff_weakness, np.max(abs(self.stiff*fp))/C**2)
        outward = force_law - self.stiff*np.diff(fp)/dx
        return outward, dust/dbar, pi, dn


def evolve(footing, radius, amp, cells, nominal_steps, box_factor=1, sample_sink=None):
    """Cells per seed radius, including when an initially homogeneous exterior is live."""
    field = DbiClock(footing, radius*box_factor, cells*box_factor)
    X, cos = field.X, field.cos
    k = brentq(lambda z:spherical_jn(1,z), 4, 5)/radius
    shape = spherical_jn(1, k*X)
    shape[cells:] = 0.
    B = 4*np.pi/3*cos.rhob0*X**3
    initial_bpert = 4*np.pi*cos.rhob0*amp*X**2*shape/k
    assert np.all(np.diff(B+initial_bpert)>0)
    xb, xc, pb, pc = X.copy(), X.copy(), np.zeros_like(X), np.zeros_like(X)
    outer = (X[:-1] >= .75*radius) & (X[:-1] < radius)
    history, guards = [], [.01, .001, .0001]
    epochs = sorted(set([1/6, 1/3, .5, 2/3, 1.]))
    a = ev.AI
    min_outer = min_all = 1.
    min_outer_z = 1/a-1
    min_location = {}
    min_today = np.inf
    max_edge_fraction = 0.

    def forces():
        outward, local, pi, dn = field.field(a, xc)
        db, dc = np.zeros_like(X), np.zeros_like(X)
        db[1:] = initial_bpert[1:]+B[1:]*(1-(xb[1:]/X[1:])**3)
        dc[1:] = field.mass[1:]*(1-(xc[1:]/X[1:])**3)
        ab = -G*(db[1:-1]+np.interp(xb[1:-1]**3,xc**3,dc))/(a*xb[1:-1])**2
        ac = outward-G*(dc[1:-1]+np.interp(xc[1:-1]**3,xb**3,db))/(a*xc[1:-1])**2
        return ab,ac,local,db,dc

    def modal(x):
        return -k*np.sum((x-X)*shape*X**2)/np.sum(shape**2*X**2)

    def sample(event):
        j = cells//2
        vol = np.diff(xc**3)
        jacb, jacc = np.diff(xb**3)/np.diff(X**3), vol/np.diff(X**3)
        if sample_sink is not None:
            sample_sink(event, a, field, a*xb, db.copy(), a*xc, dc.copy())
        return dict(event=event,z=max(0.,1/a-1), baryon_min_volume_ratio=jacb.min(),
                    cold_min_volume_ratio=jacc.min(), kinetic_min_over_mean=local.min(),
                    baryon_min_interval=int(np.argmin(jacb)), cold_min_interval=int(np.argmin(jacc)),
                    outer_min_kinetic_over_mean=local[outer].min(),
                    outer_mean_kinetic_over_mean=np.average(local[outer], weights=vol[outer]),
                    last_seed_cell_kinetic_over_mean=local[cells-1],
                    box_last_cell_kinetic_over_mean=local[-1],
                    buffer_min_kinetic_over_mean=local[cells:].min() if box_factor>1 else None,
                    seed_surface_polarization_solar=field.flux[cells],
                    midpoint_excess_solar=dc[j],midpoint_polarization_solar=field.flux[j],
                    midpoint_polar_fraction=field.flux[j]/dc[j] if dc[j]>1e-12 else None,
                    baryon_mode=amp+modal(xb),cold_mode=modal(xc),nonlinear_edge=nonlinear_edge())

    def nonlinear_edge():
        # Enclosed cold excess equal to one enclosed background, as in nonlinear.py.
        bg = 4*np.pi/3*cos.nbar0*xc**3
        sign = dc-bg
        inside = np.flatnonzero(sign[1:]>=0)+1
        if not len(inside) or inside[-1]<8: return None
        j = inside[-1]
        alpha = sign[j]/(sign[j]-sign[j+1])
        excess = (1-alpha)*bg[j]+alpha*bg[j+1]
        polar = (1-alpha)*field.flux[j]+alpha*field.flux[j+1]
        x3 = (1-alpha)*xc[j]**3+alpha*xc[j+1]**3
        radius_phys = a*x3**(1/3)
        baryons = np.interp(x3,xb**3,db)
        gb = G*baryons/radius_phys**2
        gt = G*(baryons+excess)/radius_phys**2
        law = gb/2 + np.sqrt(gb**2/4+field.a0*gb)
        return {"r_physical_kpc":radius_phys, "baryon_excess_solar":baryons,
                "excess_solar":excess, "polar_solar":polar,"polar_fraction":polar/excess,
                "baryon_peculiar_acc_over_a0":gb/field.a0,"total_peculiar_acc_over_a0":gt/field.a0,
                "galaxy_law_acc_over_a0":law/field.a0,"total_peculiar_over_galaxy_law":gt/law,
                "kinetic_in_edge_cell_over_mean":local[j],"exterior_min_kinetic_over_mean":local[j:].min()}

    def min_j(b,c):
        return min(np.min(np.diff(b**3)/np.diff(X**3)),np.min(np.diff(c**3)/np.diff(X**3)))

    ab,ac,local,db,dc = forces()
    history.append(sample("launch"))
    count = 0
    while a < 1 and guards:
        step = min((1-ev.AI)/nominal_steps,epochs[0]-a)
        for x,p in ((xb,pb),(xc,pc)):
            dv = np.diff(p)/(a**3*cos.H_of_a(a))
            neg = dv<0
            if np.any(neg): step = min(step,.035*np.min(np.diff(x)[neg]/(-dv[neg])))
        def advance(dt):
            bh,ch = pb.copy(), pc.copy()
            bh[1:-1] += .5*dt*ab/cos.H_of_a(a)
            ch[1:-1] += .5*dt*ac/cos.H_of_a(a)
            mid = a+dt/2
            drift = dt/(mid**3*cos.H_of_a(mid))
            return xb+bh*drift,xc+ch*drift,bh,ch
        bn,cn,bh,ch = advance(step)
        guard = min_j(bn,cn)<=guards[0]
        if guard:
            step=brentq(lambda dt:min_j(*advance(dt)[:2])-guards[0],0,step,xtol=1e-15)
            bn,cn,bh,ch = advance(step)
        xb,xc,pb,pc = bn,cn,bh,ch
        a += step
        ab,ac,local,db,dc = forces()
        pb[1:-1] += .5*step*ab/cos.H_of_a(a)
        pc[1:-1] += .5*step*ac/cos.H_of_a(a)
        if local[outer].min() < min_outer:
            min_outer = local[outer].min()
            min_outer_z = 1/a-1
        if local.min()<min_all or not min_location:
            i = int(np.argmin(local))
            min_all = local[i]
            min_location = {"z":1/a-1,"cell":i,"physical_kpc_bounds":[a*xc[i],a*xc[i+1]],
                            "over_same_epoch_mean":min_all,"over_today_mean":min_all/a**3}
        min_today = min(min_today,local.min()/a**3)
        edge = nonlinear_edge()
        if edge: max_edge_fraction=max(max_edge_fraction,edge["polar_fraction"])
        if guard: history.append(sample(f"J={guards.pop(0)}"))
        if abs(a-epochs[0])<1e-14:
            a=epochs.pop(0)
            history.append(sample("epoch"))
        count += 1
        assert count < 20000
    result=dict(footing=footing,R_comoving_kpc=radius,amplitude=amp,cells_per_seed=cells,box_factor=box_factor,steps=nominal_steps,
                accepted=count,status="today" if a==1 else "final guard",history=history,
                cold_stock_solar=field.mass[cells],baryon_stock_solar=B[cells],
                box_stock_solar=field.mass[-1],net_flux=field.flux[-1]-field.flux[0],
                minimum_outer_kinetic_over_mean=min_outer,minimum_kinetic_over_mean=min_all,
                z_of_outer_minimum=min_outer_z,maximum_mass_relative_error=field.mass_error,
                minimum_kinetic_location=min_location,minimum_of_all_over_today_mean=min_today,
                maximum_local_abs_pi_over_dust=field.pi_to_dust,maximum_abs_stiffness_over_c2=field.stiff_weakness,
                peak_nonlinear_edge_polar_fraction=max_edge_fraction,
                peak_flux_over_a0=field.max_pole_fraction,peak_pi_over_blend=field.max_pi,
                max_relative_field_residual=field.max_resid)
    if 0 < amp < 1e-4:
        def linear(a,y):
            db,pb,dc,pc=y
            dbar=cos.nbar0/a**3
            z=dbar/field.dstar
            # Weak-field susceptibility from perturbing the analytic inverse.
            susceptibility=field.mu**2 * np.hypot(1,z)**3
            retained=susceptibility/(susceptibility+(k/a)**2)
            fac=K/(a**2*cos.H_of_a(a))
            return [pb/(a**3*cos.H_of_a(a)),fac*(cos.rhob0*db+cos.nbar0*dc),
                    pc/(a**3*cos.H_of_a(a)),fac*(cos.rhob0*db+cos.nbar0*dc*retained)]
        sol=solve_ivp(linear,(ev.AI,1.),[amp,0.,0.,0.],rtol=5e-12,atol=1e-18,method="DOP853")
        last=history[-1]
        result["linear_errors"]=[last["baryon_mode"]/sol.y[0,-1]-1,last["cold_mode"]/sol.y[2,-1]-1]
        assert sol.success and max(abs(t) for t in result["linear_errors"])<.002
    return result
