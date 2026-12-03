"""July's instantaneous response around the Sun. Run: python3 check.py"""
import hashlib
import json
import math
from decimal import Decimal, getcontext
from pathlib import Path


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
AU = 149597870700.0
GM = 1.3271244e20
CENTURY_MAS = 36525 * 86400 * 180 / math.pi * 3600 * 1000
PLANETS = {"Mars": (1.52371034, 0.09339410, -0.04, 0.15),
           "Saturn": (9.53667594, 0.05386179, 0.15, 0.65)}
FOOTINGS = {"canonical": 9.36e-11, "alternate": 1.13e-10}
OBSERVED_EXTERNAL = 1.9 * FOOTINGS["canonical"]


def secular_rate(axis, eccentricity, radial_out, count):
    """First-order Gauss apsidal rate, integrated in eccentric anomaly."""
    mean_motion = math.sqrt(GM / axis**3)
    samples = []
    for i in range(count):
        cos_e = math.cos(2 * math.pi * (i + 0.5) / count)
        radius = axis * (1 - eccentricity * cos_e)
        samples.append(radial_out(radius) * (cos_e - eccentricity))
    return (-math.sqrt(1 - eccentricity**2) / (mean_motion * axis * eccentricity)
            * math.fsum(samples) / count * CENTURY_MAS)


def quadrupole(radius, a0, external, count):
    """P2 projection of outward radial anomaly at fixed Sun-centred radius."""
    d = Decimal
    r, a, ext = map(lambda value: d(str(value)), (radius, a0, external))
    central = d(str(GM)) / r**2

    def radial(z):
        net = (central**2 + ext**2 - 2 * central * ext * z).sqrt()
        return a * (-central + ext*z) / (net * (1 + (1+a/net).sqrt()))

    # Even projection removes the dipole, including any uniform solar acceleration.
    # Subtract a constant before quadrature; its exact P2 moment is zero.
    offset = radial(d(0))
    total = d(0)
    for i in range(count + 1):
        z = d(i) / count
        even = (radial(z) + radial(-z)) / 2 - offset
        weight = 1 if i in (0, count) else (4 if i % 2 else 2)
        total += weight * even * (3*z*z-1) / 2
    p2 = 5 * total / (3*count)
    return float(3 * p2 / (2*r))


def run():
    getcontext().prec = 48
    results = {}
    for footing, a0 in FOOTINGS.items():
        # Invert g_obs^2 = g_N^2 + a0*g_N for the same observed Galactic field.
        external = 2*OBSERVED_EXTERNAL**2 / (a0 + math.hypot(a0, 2*OBSERVED_EXTERNAL))
        planets = {}
        for planet, (axis_au, e, centre, width) in PLANETS.items():
            axis = axis_au * AU
            def july_radial(r):
                return -a0 / (1 + math.sqrt(1 + a0*r*r/GM))
            rate = secular_rate(axis, e, july_radial, 1024)
            assert abs(rate - secular_rate(axis, e, july_radial, 2048)) < 1e-8
            limit = -a0/2 * math.sqrt(1-e*e) / math.sqrt(GM/axis) * CENTURY_MAS
            assert abs(rate/limit - 1) < 1e-6
            gm_control = secular_rate(axis, e, lambda r: -a0/2*(axis/r)**2, 1024)
            assert abs(gm_control) < 1e-8
            q = quadrupole(axis, a0, external, 256)
            assert abs(q/quadrupole(axis, a0, external, 512)-1) < 2e-8
            weak_q = -a0/(4*axis)*(external/(GM/axis**2))**2
            assert abs(q/weak_q - 1) < 5e-6
            planets[planet] = dict(radial_inward_m_s2=-july_radial(axis),
                                   apsidal_mas_century=rate,
                                   INPOP10a_centre_and_halfwidth_mas_century=[centre,width],
                                   ratio_to_larger_absolute_interval_endpoint=abs(rate)/(abs(centre)+width),
                                   effective_Q2_radial_s2=q)
        results[footing] = dict(a0_m_s2=a0,external_newtonian_m_s2=external,planets=planets)

    # Most generous edge of the archived lunar-drift window on each footing.
    # For this diagnostic only, apply its real part to the undiluted force excess.
    # Use Newtonian mean motion; at fixed radius the enhanced circular speed
    # increases the frequency, decreasing the response of this one-pole filter.
    for footing, corner in (("canonical", 2.211e-14), ("alternate", 1.832e-14)):
        rows = {}
        for sep_au in (7000,10000,20000,30000):
            omega = math.sqrt(1.5*GM/(sep_au*AU)**3)
            retained = 1/(1+(omega/corner)**2)
            rows[sep_au] = dict(omega_rad_s=omega,reactive_fraction=retained,
                                illustrative_speed_ratio=math.sqrt(1+(1.1015**2-1)*retained))
        results[footing]["circular_gate_example"] = rows

    files = [HERE/"check.py",ROOT/"real_research/PREREGISTERED_EMPIRICAL_FLEET_2026-07.md",
             ROOT/"real_research/reviews/wb_dr4_prereg_framework_curve.py",
             ROOT/"prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md"]
    results["input_sha256"] = {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
                               for p in files}
    print(json.dumps(results,indent=2))


if __name__ == "__main__":
    run()
