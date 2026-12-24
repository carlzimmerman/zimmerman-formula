"""GWP14, beside the vote (FROZEN_CRITERIA.md section 5): what the drag does to the small satellites of the Milky Way. No vote.
Every satellite with a published orbit (Pace, Erkal and Li 2022, arXiv:2205.05699, Table 3, with the Large Magellanic Cloud) starts at its farthest point in a flat rotation curve and is slowed by the calm charge of our galaxy: each of its charges loses speed at .5 k 200 km/s rho(r), rho = V^2 / (4 pi G r^2), the law's own halo. Said: how many reach 8 kpc within 1, 2, 4 and 8 Gyr, and where they were 8 Gyr ago.
A steady stream of satellites that last 8 Gyr or more would have a quarter of them, at most, in their last 2 Gyr.
python3 -B gwp14_satellites.py -> gwp14_satellites.out. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED."""
import numpy as np, math, os
HERE = os.path.dirname(os.path.abspath(__file__)); G, CM, GYR = 4.30091e-6, 2.0891e-10, 1.02271
# name, least and greatest distance from the galactic centre in kpc
T = """Draco 58.0 106.3|Ursa Minor 55.7 99.8|Sculptor 44.9 145.7|Sextans 82.2 143.7|Carina 77.9 108.1|Fornax 76.7 152.7|Leo I 47.5 401.5|Leo II 61.4 230.0|Segue 1 19.8 47.9|Segue 2 18.0 48.2|Willman 1 16.2 41.9|Ursa Major I 49.9 103.5|Ursa Major II 41.4 83.3|Coma Berenices 42.5 68.1|Bootes I 37.9 71.7|Bootes II 35.8 176.3|Tucana II 44.8 114.4|Tucana III 1.0 42.0|Reticulum II 37.0 69.6|Hydrus I 45.8 142.8|Triangulum II 12.2 85.6|Grus I 48.9 204.7|Horologium I 67.6 81.3|Hercules 67.4 253.8|Canes Venatici I 84.5 229.8|Canes Venatici II 47.5 234.0|Crater II 24.0 138.1|Antlia II 38.2 137.2|Aquarius II 55.1 145.9|Bootes III 7.8 97.9|Carina II 29.2 176.0|Carina III 28.8 230.1|Draco II 21.4 90.8|Grus II 27.2 64.6|Hydra II 99.2 237.3|Leo IV 66.8 153.7|Phoenix II 84.6 174.2|Reticulum III 55.1 164.1|Sagittarius II 68.7 93.1|Tucana IV 32.1 52.7|Tucana V 30.8 70.5"""


def orbit(rp, ra, k, V, back=0, tmax=8.):
    """from the farthest point: forward, the time until r < 8 kpc (tmax if never); back, the greatest distance in the 3 Gyr that end tmax ago"""
    vt2 = 2 * V * V * math.log(ra / rp) / ((ra / rp) ** 2 - 1)
    r, vr, L = ra, 0., ra * math.sqrt(vt2)
    c = .5 * k * CM * 200 * V * V / (4 * math.pi * G)
    s, t, hi = -1 if back else 1, 0., 0.
    f = lambda r, vr, L: (vr, L * L / r ** 3 - V * V / r - s * c / r ** 2 * vr, -s * c / r ** 2 * L)
    while t < tmax:
        h = .002 * r / V
        a = f(r, vr, L)
        b = f(r + .5 * h * a[0], vr + .5 * h * a[1], L + .5 * h * a[2])
        r, vr, L = r + h * b[0], vr + h * b[1], L + h * b[2]
        t += h / GYR
        if t > tmax - 3: hi = max(hi, r)
        if not back and r < 8: return t
        if back and r > 2000: return r
    return hi if back else tmax


if __name__ == "__main__":
    LG = []
    def say(s): print(s, flush=True); LG.append(s)
    Z = [(" ".join(x.split()[:-2]), float(x.split()[-2]), float(x.split()[-1])) for x in T.split("|")]
    a = orbit(50., 100., 0., 190.)
    say("%d satellites. Known answer: with no drag an orbit from 50 to 100 kpc is %s" % (len(Z), "still there after 8 Gyr" if a >= 8 else "GONE: FAULT"))
    say("the drag at 60 kpc with k 75 and 190 km/s: %.3f of the speed per Gyr" % (.5 * 75 * CM * 200 * 190 ** 2 / (4 * math.pi * G * 60 ** 2) * GYR))
    for V in (190., 230.):
        for k in (25., 50., 75., 100.):
            q = [(n, orbit(rp, ra, k, V)) for n, rp, ra in Z]
            t = np.array([x[1] for x in q])
            say("speed of the curve %3.0f km/s, k %3.0f: gone within 1, 2, 4, 8 Gyr: %d %d %d %d of %d; share in the last 2 Gyr %.2f; first: %s" % (V, k, *(int((t < x).sum()) for x in (1, 2, 4, 8)), len(Z), (t < 2).mean(), ", ".join("%s %.1f" % x for x in sorted(q, key=lambda x: x[1])[:6])))
    say("8 Gyr ago, k 75, 190 km/s, greatest distance in kpc: " + ", ".join("%s %.0f" % (n, orbit(rp, ra, 75., 190., back=1)) for n, rp, ra in Z[:8]))
    say("GWP14; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
    open(HERE + "/gwp14_satellites.out", "w").write("\n".join(LG) + "\n")
