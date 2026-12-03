"""Bound the fields on each star and at Saturn aphelion, in units of a0."""
from math import sqrt

AU = 149597870700.0
SOLAR_GM = 1.3271244e20
EXTERNAL_OBSERVED = 1.9 * 9.36e-11


def bounds(a0):
    observed = EXTERNAL_OBSERVED / a0
    external = (sqrt(1 + 4 * observed**2) - 1) / 2
    per_star = 0.75 * SOLAR_GM / a0
    saturn_aphelion = 9.53667594 * (1 + 0.05386179) * AU
    return (
        external + per_star / (2000 * AU)**2,
        external + per_star / (7000 * AU)**2,
        SOLAR_GM / saturn_aphelion**2 / a0 - external,
    )


if __name__ == "__main__":
    for name, a0 in (("canonical", 9.36e-11), ("alternate", 1.13e-10)):
        binary_2k, binary_7k, saturn = bounds(a0)
        assert binary_7k < binary_2k < 16 < 32 < saturn
        print(f"{name}: maxima at 2 and 7 kAU {binary_2k:.5f}, {binary_7k:.5f}; "
              f"Saturn aphelion lower bound {saturn:.1f}")
