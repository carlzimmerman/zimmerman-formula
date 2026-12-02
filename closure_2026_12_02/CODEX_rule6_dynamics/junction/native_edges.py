"""Read four uncapped XJ1 galaxy edges from the native library at redshift zero.

Use python3 -B path/to/native_edges.py from the repository root. The two
target baryon masses select the nearest actual galaxy mass, without interpolation.
"""
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface"))
import xj1_lib2 as xj

G = 6.67430e-11
C = 299792458.0
MSUN = 1.98892e30
KPC = 3.0856775814913673e19
CALIBRATION = {"canonical": (9.3603e-11, 0.0217), "alt": (1.1312e-10, 0.0229)}


def inspect_edge(Z, foot, target):
    F = Z["F"]
    hubble = F["h"]
    cut = xj.X.vstar(foot, 0)
    haloes = [h for h in Z["L"]["HB"] if F["v_vir"](h) <= cut
              and Z["regime"](h, foot) == "galaxy"]
    def log_mass(h):
        return math.log10(Z["Mb_fold"](h, foot) / hubble)
    halo = min(haloes, key=lambda h: abs(log_mass(h) - target))
    radii, profile, info = xj.exact_fn(foot, 0, cut, xj.COL_K[3])(halo)
    edge = info["R_set"]
    mult = info["t"]
    def law(r):
        return float(F["phantom"](Z["Mb_fold"](halo, foot), r, F["a0c"](foot)))
    def ref(r):
        return (1 - F["FB"]) * float(F["M_L"](halo, r))
    native = profile - Z["Bar"](halo, foot, radii)
    idx = info["i_set"]
    assert 0 < idx < len(radii) - 1
    assert math.isclose(native[idx], law(edge), rel_tol=1e-10)
    assert math.isclose(native[-1], law(edge) + mult * (ref(radii[-1]) - ref(edge)),
                        rel_tol=1e-10)
    def slopes(relative_step):
        step = relative_step * edge
        def diff(f):
            return (f(edge + step) - f(edge - step)) / (2 * step)
        return diff(law), mult * diff(ref)
    inner, outer = slopes(2e-5)
    coarse = slopes(2e-4)
    assert all(math.isclose(a, b, rel_tol=2e-7) for a, b in zip((inner, outer), coarse))

    rad_unit = 1000 * KPC / hubble
    radius = edge * rad_unit
    Pi = inner * MSUN / (hubble * rad_unit) / (4 * math.pi * radius**2)
    pol = law(edge) * MSUN / hubble / (4 * math.pi * radius**2)
    a0, length_kpc = CALIBRATION[foot]
    ratio = 4 * math.pi * G * pol / a0
    assert 0 < ratio < 1
    W = a0**2 * (-ratio - math.log1p(-ratio)) / (4 * math.pi * G)
    gamma_L = 2 * math.pi * G * (length_kpc * KPC)**2
    rho_de = 4 * a0**2 / (G * C**2)
    assert Pi > rho_de
    force = a0 * ratio / (1 - ratio)
    d = force * pol
    # Q rho c^2 from E3 on the nominal mu_K=0 law face, in SI units.
    energy_per_volume = Pi * (C**2 + gamma_L * Pi) + d
    print(f"{foot:9s} {log_mass(halo):9.6f} {radius/KPC:10.6f} "
          f"{inner/outer:10.6f} {Pi/rho_de:10.3f} {gamma_L * Pi**2/(2*W):11.4e} "
          f"{d/energy_per_volume:12.4e}")


if __name__ == "__main__":
    xj.install()
    Z = xj.X.rec()
    Z["set_z"](0)
    print("footing   log10_Mb    R3_kpc       h        Pi/rho_DE    gammaF/W  d/(Q rho c²)")
    for footing in CALIBRATION:
        for target in (9.4, 10.45):
            inspect_edge(Z, footing, target)
