"""OPD1: hand checks of the published rule as coded, of the made-up disc and of its width. -> opd1_curve_check.out"""
from opd1_lib import *
z = np.geomspace(1e-3, 10, 5); say("no outside pull -> no change:", np.abs(c20(z, 0.)).max() < 1e-12, np.abs(cm22(z, 0.)).max() < 1e-12)
def c21(y, eN): C = np.sqrt(1 + eN / 4); D = 1 + eN / y; return .5 * np.log10((.5 + np.sqrt(D * D / 4 + D / y) - np.sqrt(eN) * C / y) / nu0(y))
e = .053; say("2020 eq. 6 against 2021 eq. 2 (they must be one rule):", np.round(c20(z, e), 5), np.round(c21(z, toN(e)), 5)); say("deep limit along the line, Newton x (1 + e) / e / (1 + 1 / (1 + e)) at tiny z:", round(10 ** (2 * c20(1e-6, .05)) * nu0(1e-6), 2), "wanted", round(1.05 / .05 / (1 + 1 / 1.05), 2))
# the one-line equation itself, solved without their formula: g mu(g + e) + e [mu(g + e) - mu(e)] = z
def line(z, e):
    mu = lambda g: g / (1 + g); lo, hi = 0., 50.
    for _ in range(80): m = (lo + hi) / 2; hi, lo = (m, lo) if m * mu(m + e) + e * (mu(m + e) - mu(e)) > z else (hi, m)
    return .5 * np.log10(m / z / nu0(z))
say("same from the equation itself:", np.round([line(t, e) for t in z], 5))
for a, b in ((8.5, 9.1), (9.5, 9.6), (10.5, 9.9)):
    R, s, zz = curve(a, b); V = np.sqrt(zz * nu0(zz) * AK * R); w = width(R, s, V, .2); say(f"stars 1e{a}, hydrogen 1e{b}: hydrogen edge {10 ** (.506 * b - 3.293) / 2:.1f} kpc, top speed {V.max():.0f} km/s, speed at edge {np.interp(1, R / R[np.argmin(abs(R - 10 ** (.506 * b - 3.293) / 2))], V):.0f}, law's flat speed {(KP * 10 ** a + KP * 1.33 * 10 ** b) ** .25 * AK ** .25:.0f}, width W20 over 2 sin i {w / 2 / .85:.0f}; own pull z at half / whole edge {np.interp(.5, R / (10 ** (.506 * b - 3.293) / 2), zz):.3f} / {np.interp(1., R / (10 ** (.506 * b - 3.293) / 2), zz):.3f}; change of log speed at e = 0.053: at half {c20(np.interp(.5, R / (10 ** (.506 * b - 3.293) / 2), zz), .053):+.4f}, at edge {c20(np.interp(1., R / (10 ** (.506 * b - 3.293) / 2), zz), .053):+.4f}, in the width {float(effect('c20', np.array([a]), np.array([b]), np.array([.053]))[0]):+.4f}")
save("opd1_curve_check.out")
