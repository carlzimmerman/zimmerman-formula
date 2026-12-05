#!/usr/bin/env python3
"""gamma_toy.py -- a TOY simulation of wide binary stars, for understanding only.

THIS IS A TOY. It is not the project's registered pipeline, and none of its numbers is a result about real stars or
about gravity. It shows three things:

  1. How gamma is measured: the sky-projected speed of one star around the other, divided by the speed Newton's
     gravity predicts from the two masses and the projected separation, compared with the same ratio for mock
     Newtonian pairs.
  2. That a planted boost is recovered: make every orbit faster by a factor gamma and the method reads that gamma back.
  3. That hidden companions also read gamma > 1: give some stars an unseen close companion (its extra mass and the
     wobble it causes) and the method reads gamma above 1 although gravity in the toy is exactly Newton's.

Needs only Python 3 and numpy. Fixed seed. Runs in a few seconds:

    python3 gamma_toy.py

Writes (inside this folder only):
    data/toy_summary.csv          gamma read in each case, its bootstrap error, the truth, pass/fail of the known answers
    data/toy_params.csv           the toy's settings (all TOY choices)
    data/toy_hist.csv             the distribution of the speed ratio in each case (chart C3)
    data/toy_pairs_newton.csv     mock pair tables in the format gamma_from_pairs.py reads
    data/toy_pairs_boost.csv
    data/toy_pairs_companions.csv
    toy_known_answers.out         the printed report

Assumptions (TOY): thermal eccentricities (f(e) = 2e) for every orbit; the project found that flat versus thermal
eccentricities moves its excess statistic r_b by about 0.12 (lane DR4SX1), so the eccentricity law matters for real data.
The bootstrap error leaves out the reference median's own Monte Carlo error (about 0.1-0.2 %), negligible here.

Units: masses in solar masses, separations in astronomical units (AU; 1 AU = Earth-Sun distance), speeds in km/s.
"""
import csv, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
SEED = 20261205
V_AU = 29.7847            # sqrt(G * M_sun / 1 AU) in km/s: Earth's orbital speed
K_PM = 4.74047            # km/s per (mas/yr x kpc)

N_PAIRS = 20000           # pairs kept per case (projected separation 2,000-30,000 AU)
GAMMA_BOOST = 1.17        # the planted boost (TOY choice, inside the range discussed in the explainer)
F_COMP = 0.25             # TOY: fraction of pairs where one star hides a close companion
COMP_Q = (0.05, 0.40)     # TOY: companion mass / host mass, uniform
COMP_A = (10.0, 300.0)    # TOY: companion orbit size in AU, log-uniform (periods of decades to millennia, long against
                          # Gaia's few-year baseline), and never more than a tenth of the wide orbit (a stable triple)
S_RANGE = (2000.0, 30000.0)
N_BOOT = 400
OUT = []


def say(s=""):
    print(s); OUT.append(s)


def kepler_E(M, e):
    """Solve Kepler's equation E - e sin E = M (vectorised Newton iterations)."""
    E = M + e * np.sin(M)
    for _ in range(60):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return E


def random_rotations(rng, n):
    """Uniformly random 3-D rotation matrices (from random unit quaternions)."""
    q = rng.standard_normal((n, 4)); q /= np.linalg.norm(q, axis=1)[:, None]
    w, x, y, z = q.T
    return np.stack([
        np.stack([1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)], -1),
        np.stack([2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)], -1),
        np.stack([2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)], -1)], 1)


def orbits(rng, n, a, mtot):
    """Relative position (AU) and velocity (km/s) of n Kepler orbits, thermal eccentricities, random phase and view."""
    e = np.sqrt(rng.uniform(0, 1, n))                 # thermal: f(e) = 2e
    E = kepler_E(rng.uniform(0, 2 * np.pi, n), e)
    fac = np.sqrt(1 - e * e)
    r = np.stack([a * (np.cos(E) - e), a * fac * np.sin(E), np.zeros(n)], -1)
    vscale = V_AU * np.sqrt(mtot / a) / (1 - e * np.cos(E))
    v = np.stack([-vscale * np.sin(E), vscale * fac * np.cos(E), np.zeros(n)], -1)
    R = random_rotations(rng, n)
    return np.einsum("nij,nj->ni", R, r), np.einsum("nij,nj->ni", R, v)   # the sky is the x-y plane


def make_case(rng, case):
    """Return a dict of arrays for N_PAIRS pairs with projected separation in S_RANGE."""
    keep = {k: [] for k in ("s", "vx", "vy", "m1", "m2", "d", "hidden")}
    got = 0
    while got < N_PAIRS:
        n = 4 * N_PAIRS
        m1 = rng.uniform(0.4, 1.2, n); m2 = m1 * rng.uniform(0.3, 1.0, n)
        a = np.exp(rng.uniform(np.log(500.0), np.log(200000.0), n))   # log-uniform orbit sizes (scale-free)
        hidden = np.zeros(n, bool); mc = np.zeros(n)
        if case == "companions":
            hidden = rng.uniform(0, 1, n) < F_COMP
            host_is_1 = rng.uniform(0, 1, n) < 0.5
            mhost = np.where(host_is_1, m1, m2)
            mc = np.where(hidden, mhost * rng.uniform(*COMP_Q, n), 0.0)
        r, v = orbits(rng, n, a, m1 + m2 + mc)          # the wide orbit feels the true total mass, companion included
        if case == "boost":
            v = GAMMA_BOOST * v                         # the planted boost: every orbit faster by GAMMA_BOOST
        if case == "companions":
            ain_hi = np.minimum(COMP_A[1], a / 10.0)        # keep the inner orbit well inside the wide one
            ain = np.exp(rng.uniform(np.log(COMP_A[0]), np.log(ain_hi), n))
            _, vin = orbits(rng, n, ain, mhost + mc)
            wobble = (mc / (mhost + mc))[:, None] * vin  # the visible host's reflex motion (companion assumed dark)
            sign = np.where(host_is_1, -1.0, 1.0)[:, None]   # relative velocity = v2 - v1
            v = v + np.where(hidden[:, None], sign * wobble, 0.0)
        s = np.hypot(r[:, 0], r[:, 1])
        ok = (s >= S_RANGE[0]) & (s < S_RANGE[1])
        d = 1000.0 * rng.uniform(0.05 ** 3, 0.2 ** 3, n) ** (1 / 3)   # distance 50-200 pc, uniform in volume
        for k, x in (("s", s), ("vx", v[:, 0]), ("vy", v[:, 1]), ("m1", m1), ("m2", m2), ("d", d), ("hidden", hidden)):
            keep[k].append(x[ok])
        got += int(ok.sum())
    return {k: np.concatenate(x)[:N_PAIRS] for k, x in keep.items()}


def speed_ratio(p):
    """The observer's ratio: projected speed over Newton's speed from the VISIBLE masses and projected separation."""
    return np.hypot(p["vx"], p["vy"]) / (V_AU * np.sqrt((p["m1"] + p["m2"]) / p["s"]))


def reference_median(rng, n=400000):
    """Median speed ratio of Newtonian pairs. For log-uniform orbit sizes it does not depend on mass or separation."""
    a = np.exp(rng.uniform(np.log(500.0), np.log(200000.0), n)); m = np.ones(n)
    r, v = orbits(rng, n, a, m)
    s = np.hypot(r[:, 0], r[:, 1]); ok = (s >= S_RANGE[0]) & (s < S_RANGE[1])
    return float(np.median(np.hypot(v[ok, 0], v[ok, 1]) / (V_AU * np.sqrt(1.0 / s[ok]))))


def gamma_hat(rng, x, ref):
    g = np.median(x) / ref
    boot = np.array([np.median(x[rng.integers(0, len(x), len(x))]) for _ in range(N_BOOT)]) / ref
    return float(g), float(boot.std(ddof=1))


def write_pairs(path, p):
    """Write a mock pair table in the format gamma_from_pairs.py reads (see README for the columns)."""
    plx = 1000.0 / p["d"]                                   # parallax in milliarcseconds
    mu = 1000.0 / (K_PM * p["d"])                           # mas/yr per km/s at this distance
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["sep_arcsec", "parallax_mas", "pmra_rel_masyr", "pmdec_rel_masyr", "mass1_msun", "mass2_msun"])
        for i in range(len(plx)):
            w.writerow([f"{p['s'][i] * plx[i] / 1000.0:.6f}", f"{plx[i]:.6f}", f"{p['vx'][i] * mu[i]:.7f}",
                        f"{p['vy'][i] * mu[i]:.7f}", f"{p['m1'][i]:.3f}", f"{p['m2'][i]:.3f}"])


def main():
    os.makedirs(DATA, exist_ok=True)
    rng = np.random.default_rng(SEED)
    say("gamma_toy.py -- a TOY for understanding; not the project's pipeline; no number here is a result.")
    say(f"seed {SEED}; {N_PAIRS} pairs per case at projected separation 2,000-30,000 AU; thermal eccentricities;")
    say(f"random orbit phases and viewing angles; no measurement noise. Companion case: {F_COMP:.0%} of pairs, mass "
        f"{COMP_Q[0]}-{COMP_Q[1]} of the host, orbit {COMP_A[0]:.0f}-{COMP_A[1]:.0f} AU.")
    ref = reference_median(np.random.default_rng(SEED + 1))
    say(f"reference median speed ratio of Newtonian pairs: {ref:.4f}")
    cases = [("newton", 1.0), ("boost", GAMMA_BOOST), ("companions", 1.0)]
    rows, ratios, ok_all = [], {}, True
    for case, truth in cases:
        p = make_case(rng, case)
        x = speed_ratio(p); ratios[case] = x
        g, sg = gamma_hat(rng, x, ref)
        if case == "companions":
            passed = g - 1.0 > 2 * sg       # known answer: reads ABOVE 1 although gravity is Newton's
            rule = "reads above 1 by more than 2 errors"
        else:
            passed = abs(g - truth) < 2 * sg
            rule = "within 2 errors of the truth"
        ok_all &= passed
        say(f"  {case:11s} truth gamma {truth:.2f}  read {g:.4f} +- {sg:.4f}  ({rule}: {'PASS' if passed else 'FAIL'})"
            + (f"  [pairs hiding a companion: {int(p['hidden'].sum())}]" if case == "companions" else ""))
        rows.append([case, truth, round(g, 4), round(sg, 4), rule, "PASS" if passed else "FAIL"])
        write_pairs(os.path.join(DATA, f"toy_pairs_{case}.csv"), p)
    with open(os.path.join(DATA, "toy_summary.csv"), "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["case", "true_gravity_gamma", "gamma_read", "bootstrap_error", "known_answer", "result"])
        w.writerows(rows); fh.write(f"# reference median {ref:.4f}; seed {SEED}; TOY\n")
    with open(os.path.join(DATA, "toy_params.csv"), "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["parameter", "value"])
        w.writerows([["seed", SEED], ["pairs_per_case", N_PAIRS], ["gamma_boost", GAMMA_BOOST], ["companion_fraction", F_COMP],
                     ["companion_mass_ratio_lo", COMP_Q[0]], ["companion_mass_ratio_hi", COMP_Q[1]],
                     ["companion_orbit_au_lo", COMP_A[0]], ["companion_orbit_au_hi", COMP_A[1]],
                     ["separation_au_lo", S_RANGE[0]], ["separation_au_hi", S_RANGE[1]], ["reference_median", round(ref, 4)]])
    edges = np.arange(0.0, 3.0001, 0.05)
    with open(os.path.join(DATA, "toy_hist.csv"), "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["lo", "hi"] + [c for c, _ in cases])
        H = {c: np.histogram(ratios[c], edges)[0] / (len(ratios[c]) * 0.05) for c, _ in cases}
        for i in range(len(edges) - 1):
            w.writerow([f"{edges[i]:.2f}", f"{edges[i + 1]:.2f}"] + [f"{H[c][i]:.5f}" for c, _ in cases])
    for c, _ in cases:
        say(f"  {c:11s} share of pairs with speed ratio above 1.5: {np.mean(ratios[c] > 1.5):.3f}")
    say("KNOWN ANSWERS: " + ("ALL PASS" if ok_all else "FAILED"))
    open(os.path.join(HERE, "toy_known_answers.out"), "w").write("\n".join(OUT) + "\n")
    sys.exit(0 if ok_all else 1)


if __name__ == "__main__":
    main()
