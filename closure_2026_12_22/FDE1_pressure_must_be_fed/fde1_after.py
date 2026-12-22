#!/usr/bin/env python3
"""FDE1, after the criteria and after fde1.out: the other payer. The criteria let only the dark energy pay for the medium.
The cold part can pay as well. No frozen word comes from here. Run: python3 fde1_after.py (seconds). MUTATE=1: the vacuum pays after all; the checks
on the expansion must fail. (The first version of section 2 expected the free directions' pressure to show up; a constant pressure
is a cosmological constant, so nothing shows up. The expectation was wrong and is corrected here, the history is unchanged.)"""
import os, sys
import numpy as np
MUT = os.environ.get("MUTATE") == "1"
OL, OM, FB = 0.685, 0.315, 1 / 6.41                     # record's shares; cold = 5.41 x ordinary
OC = OM * (1 - FB); KM = {"canonical": .456, "alt": .377}; ok = []
def check(n, c): ok.append(bool(c)); print(("PASS  " if c else "FAIL  ") + n)
CASES = {"bead on a line": (2.0, 0.0), "three directions, bound in one": (4.0, 2 / 3), "tied sideways": (5.0, 0.0)}     # energy, net pressure per n k T
def P(k, foot): return k * k / (4 * np.pi) * (OL if foot == "canonical" else 1.0)       # in units of today's critical density

print("== 1. what the medium holds today, if the cold part paid for all of it")
for foot in KM:
    for kn, k in (("1/2", .5), ("measured", KM[foot])):
        for cn, (e, pi) in CASES.items():
            p = P(k, foot); med = e * p; fed = (e + pi) * p
            aend = (OC / fed) ** (1 / 3)
            u = np.linspace(0, np.log(aend), 20001); H = np.sqrt(OM * np.exp(-3 * u) + OL)
            t = ((1 / H[1:] + 1 / H[:-1]) / 2 * np.diff(u)).sum() * 14.4        # Gyr, H0 = 67.9
            print(f"   {foot:9s} kappa {kn:8s} {cn:31s}: {med/OC*100:5.1f} per cent of the cold part, {med/OM*100:4.1f} of all matter; {'enough until' if aend > 1 else 'NOT ENOUGH, a ='} {aend:.2f} times today's size ({t:.0f} Gyr)")

print("\n== 2. does the expansion notice? cold part loses what the medium gains; P constant in time")
def history(e, pi, p, n=20000):
    """cold density c(u): c' = -3 c - 3 (e + pi) p. Start at a = 0.01 from the early (microwave background) amount."""
    s = e + pi; us = np.linspace(np.log(.01), 0, n + 1)
    M = OM * np.exp(-3 * us)                               # everything that thins like matter, early normalisation
    lost = s * p * (1 - np.exp(-3 * (us - us[0])))         # exact solution of l' = -3 l + 3 s p, l = 0 at the start
    vac = OL
    if MUT: return us, M, M + e * p + vac - 3 * s * p * us, 0 * lost      # the vacuum pays: it fades by 3 s p per e-fold
    return us, M, M - lost + e * p + vac, lost
for cn, (e, pi) in CASES.items():
    p = P(.5, "canonical"); us, M, tot, lost = history(e, pi, p)
    # fed since a = 0.01; before that the medium is taken as already in place, so compare the slopes with a plain dust + constant universe
    base = M + OL + (tot - M - OL)[-1]                      # same constant part today
    dev = np.abs(np.sqrt(tot / base) - 1).max()
    d = np.gradient(tot, us); wdark = d + 3 * M                                # = -3 (rho + p) of all that is not early matter
    print(f"   {cn:31s}: largest change of H(z) since a = 0.01: {dev:.2e}; leftover slope today in terms of 1 + w: {-wdark[-2]/3/OL:.4f} (if the vacuum paid: {(e+pi)*p/OL:.4f})")
    check(f"the expansion does not notice: {cn}", abs(wdark[-2] / 3 / OL) < 2e-4 and dev < 1e-6)

print("\n== 3. growth of structure (corrected after the review: the first version left out the loss itself)")
def grow(f0):
    """x = excess density / early matter, th = inflow. A loss that is even everywhere leaves the excess alone, but what still flows is
    only the cold part that is left: x' = -(1 - f) th, th' = -(2 + H'/H) th - 1.5 Om(a) x, f = f0 a^3, f0 = share of matter spent."""
    n = 4000; us = np.linspace(np.log(1e-3), 0, n + 1); h = us[1] - us[0]; y = np.array([1e-3, -1e-3])
    def F(u, y):
        m = OM * np.exp(-3 * u); E = m + OL
        return np.array([-(1 - f0 * np.exp(3 * u)) * y[1], -(2 - 1.5 * m / E) * y[1] - 1.5 * m / E * y[0]])
    for u in us[:-1]:
        a = F(u, y); b = F(u + h / 2, y + h / 2 * a); c = F(u + h / 2, y + h / 2 * b); d = F(u + h, y + h * c)
        y = y + h / 6 * (a + 2 * b + 2 * c + d)
    return y[0]
g0 = grow(0.0)
print("   loss that follows the local expansion: cold density plus s P thins like matter at every place, so growth is unchanged (0 per cent)")
for foot in KM:
    for cn, (e, pi) in CASES.items():
        f = (e + pi) * P(.5, foot) / OM
        print(f"   {foot:9s} kappa 1/2 {cn:31s}: spent {(e+pi)*P(.5,foot)/OC*100:4.1f} per cent of the cold part; loss even everywhere: structure lower by {100*(1-grow(f)/g0):.2f} per cent today")
check("growth without the medium at a = 1 is the usual 0.79 of the matter-only case", abs(g0 / 1.0 - .79) < .01)

print("\n== 4. empty regions: cold density must exceed what the medium needs where it is made")
for foot in KM:
    for cn, (e, pi) in CASES.items():
        need = (e + pi) * P(.5, foot) / OC
        print(f"   {foot:9s} kappa 1/2 {cn:31s}: at least {need:.2f} of the mean cold density today")
print("\n== 5. not fed at all (from the review): the medium thins, a0 = sqrt(4 pi G P) falls")
E1 = np.sqrt(OM * 8 + OL)
for cn, (e, pi) in CASES.items():
    n = 1.5 * (e + pi) / e                                  # e P thins as 3 (e + pi) P per e-fold, heat per piece fixed
    eta = n * np.log(2) / np.log(E1)
    print(f"   {cn:31s}: a0 goes as a^-{n:.2f}; at z = 1 it was {2**n:.2f} times today's; eta {eta:.2f}, {'inside' if 0 <= eta <= 1.82 else 'outside'} the record's 0 to 1.82")

print("\n== 6. constant w from DESI and supernovae WITHOUT the microwave background (from the review), vacuum pays")
W = {"+Pantheon+": (-.914, .040), "+Union3": (-.866, .052), "+DES Y5": (-.872, .039)}
for foot in KM:
    for cn, (e, pi) in CASES.items():
        x = (e + pi) * P(.5, foot) / OL
        print(f"   {foot:9s} kappa 1/2 {cn:31s}: w >= {-1+x:.4f}; distances " + " ".join(f"{(-1+x-m)/q:+.2f}" for m, q in W.values()))
print(f"\n{sum(ok)} of {len(ok)} checks pass"); sys.exit(0 if all(ok) else 1)
