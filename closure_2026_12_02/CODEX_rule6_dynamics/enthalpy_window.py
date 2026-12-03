"""Test the available clock redshift versus the target circular-speed integral.

Native radii are in kpc, velocities in km/s and masses in solar masses. The
budget applies to outward polarization and a specified outer clock chemical
potential, independent of the particular stiffness on this slice.
"""
import json
import math
from pathlib import Path
import sys

from scipy.integrate import quad
from annulus import SOURCE, BASE, C_LIGHT

F1A = BASE / "closure_2026_11_07/F1A_primary_cmb_audit/f1a.json"
KR1 = BASE / "closure_2026_11_08/KR1_running_k_mass/kr1.json"


def dbi_window(i0, mu, lam, z, n_ratio):
    """Exact c² log(Q_inner/Q_initial) for a finite density ratio."""
    pole = 1/math.sqrt(lam)
    zeta = i0 * (1+z)**3 / (2*mu**2)

    def distance_from_pole(x):
        h = math.hypot(pole, x)
        return pole**3 / (h*(h+x))

    outer = distance_from_pole(zeta)
    inner = distance_from_pole(n_ratio*zeta)
    window = C_LIGHT**2 * math.log1p((outer-inner)/(1 + pole-outer))
    def sound_squared(log_ratio):
        x = zeta*math.exp(log_ratio)
        r = math.hypot(1, math.sqrt(lam)*x)
        return C_LIGHT**2 * x / ((1+x/r)*r**3)
    direct = quad(sound_squared,0,math.log(n_ratio),epsabs=1e-13)[0]
    assert math.isclose(window,direct,rel_tol=3e-13)
    return window


def assess(row, z, omega, clock):
    r_m, mb, a0 = row["rM_kpc"], row["M_solar"], row["a0_km2_s2_kpc"]
    edge = row["R3_kpc"]
    left, right = 0.65*edge, 0.9*edge
    G = a0*r_m**2 / mb
    rho0 = 3 * 0.1**2 * omega/(8*math.pi*G)
    ref = rho0*(1+z)**3
    volume = 4*math.pi/3 * (left**3-(0.5*edge)**3)
    charge = mb*(math.hypot(0.5,left/r_m) - 0.5)
    ratio = charge / (volume*ref)
    assert ratio > 1
    compact = quad(lambda r: G*mb*(0.5+math.hypot(0.5,r/r_m))/r**2,left,right)[0]
    target = compact + row["potential_needed_km2_s2"]
    i0 = 3*(100/C_LIGHT)**2*omega
    d0_allow = dbi_window(i0,clock["mu"],clock["lam"],z,ratio)
    # For K ~ (Q-1)^2, Q-1 scales exactly as charge. Use the native BBN lower limit.
    mu_bbn = clock["mu_bbn"]
    qout = i0 * (1+z)**3 / (2*mu_bbn**2)
    quad_allow = C_LIGHT**2 * math.log1p((ratio-1)*qout/(1+qout))
    # Continuous KR1 growth floor, over its declared cosmic redshift range.
    # Charge is proportional to (1+z)^3. For a normalized convex kinetic
    # sector the recombination abundance caps the initial Q in this integral.
    end_ratio = (1+z)**3 * ratio
    start_ratio = max((1+z)**3, 4**3)
    assert start_ratio < end_ratio < 1101**3
    q_upper = 1 + .001/(1 - start_ratio/1101**3)
    frac = q_upper * i0 * (end_ratio-start_ratio)/(2*630.957**2)
    assert 0 < frac < 1
    growth_allow = -C_LIGHT**2 * math.log1p(-frac)
    vmin = math.sqrt(target/math.log(ratio))
    return dict(logMb=row["logMb"], target=target, density_ratio=ratio,
                z_high=(1+z)*ratio**(1/3)-1, rms_sound_min=vmin,
                d0_window=d0_allow, quadratic_window=quad_allow,
                growth_window=growth_allow, target_minus_growth=target-growth_allow)


def main():
    data = json.loads(SOURCE.read_bytes())
    fit, candidates = json.loads(F1A.read_text()), json.loads(KR1.read_text())
    kd = json.loads((BASE / "closure_2026_11_06/KD1_unpinned_kq_dust/kd1.json").read_text())
    output = {}
    for name, group in data["static"].items():
        foot, zstr = name.split("_z")
        z = float(zstr)
        omega = fit[foot]["best_B2"]["oc"]
        clock = dict(candidates["footings"][foot]["D0"],
                     mu_bbn=kd["footings"][foot]["B1"]["mu_B1b"])
        rows = [assess(row,z,omega,clock) for row in group["uncapped_cells"]]
        small = [r for r in rows if r["d0_window"] < r["target"]]
        quad_fails = sum(r["quadratic_window"] < r["target"] for r in rows)
        ex = min(rows,key=lambda r:abs(r["logMb"]-10))
        speeds = [r["rms_sound_min"] for r in rows]
        output[name] = dict(cells=len(rows),D0_fails=len(small),quadratic_fails=quad_fails,
                            growth_window_below_target=sum(r["growth_window"]<r["target"] for r in rows),
                            sound_min_range=[min(speeds),max(speeds)],
                            uniform_13_insufficient=sum(s>13 for s in speeds),
                            nearest_logMb10=ex)
    assert sum(r["cells"] for r in output.values())==1173
    Path(sys.argv[1]).write_text(json.dumps(output,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
