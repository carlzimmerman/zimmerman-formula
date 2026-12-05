#!/usr/bin/env python3
"""gamma_from_pairs.py -- measure gamma, simply, from a table of wide binary pairs.

SIMPLIFIED. This is NOT the project's registered pipeline (that lives in the repository under
dr4_push_2026_11_05/ and its release-day folder) and it will NOT reproduce the registered numbers: it has no
measurement-noise model, no selection cuts, no hidden-companion model and no perspective correction. It shows the idea.

Input: a CSV file with one row per pair and these columns (names must match):
    sep_arcsec        angle between the two stars on the sky, in arcseconds
    parallax_mas      parallax of the pair, in milliarcseconds (distance in parsecs = 1000 / parallax)
    pmra_rel_masyr    proper motion of star 2 minus star 1, east-west component, in milliarcseconds per year
    pmdec_rel_masyr   the same, north-south component
    mass1_msun        mass of star 1, in solar masses
    mass2_msun        mass of star 2, in solar masses

For each pair it computes
    s        = projected separation in AU        = sep_arcsec * 1000 / parallax_mas
    v        = projected relative speed in km/s  = 4.74047 * |relative proper motion| * (1 / parallax_mas)   [mas/yr x kpc]
    v_Newton = sqrt(G (m1 + m2) / s)              = 29.7847 km/s * sqrt((m1 + m2) / s)
    ratio    = v / v_Newton
and then gamma in each separation bin = median(ratio) / median(ratio of Newtonian mock pairs), with a bootstrap error.
The Newtonian mock pairs are drawn here (thermal eccentricities, random phases and viewing angles, log-uniform orbit
sizes); for such a population the ratio's distribution does not depend on mass or separation.
The result depends on the assumed eccentricity distribution (thermal here, f(e) = 2e). The project found that flat
versus thermal eccentricities moves its excess statistic r_b by about 0.12 (lane DR4SX1).

Usage:
    python3 gamma_from_pairs.py data/toy_pairs_boost.csv          # gamma per separation bin, written to work/
    python3 gamma_from_pairs.py --check                           # known answers on the toy's mock tables

Needs only Python 3 and numpy. Fixed seed.
"""
import csv, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
V_AU = 29.7847
K_PM = 4.74047
BINS_KAU = [2, 3, 5, 7, 10, 15, 20, 30]
SEED = 7
N_BOOT = 400


def load(path):
    with open(path) as fh:
        rows = [r for r in csv.DictReader(fh)]
    col = lambda k: np.array([float(r[k]) for r in rows])
    plx = col("parallax_mas")
    s = col("sep_arcsec") * 1000.0 / plx
    v = K_PM * np.hypot(col("pmra_rel_masyr"), col("pmdec_rel_masyr")) / plx
    ratio = v / (V_AU * np.sqrt((col("mass1_msun") + col("mass2_msun")) / s))
    return s, ratio


def newton_reference(rng, n=400000):
    """Median speed ratio of Newtonian mock pairs with projected separation 2,000-30,000 AU."""
    e = np.sqrt(rng.uniform(0, 1, n))
    M = rng.uniform(0, 2 * np.pi, n); E = M.copy()
    for _ in range(60):
        E -= (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    a = np.exp(rng.uniform(np.log(500.0), np.log(200000.0), n))
    x, y = a * (np.cos(E) - e), a * np.sqrt(1 - e * e) * np.sin(E)
    k = V_AU * np.sqrt(1.0 / a) / (1 - e * np.cos(E))
    vx, vy = -k * np.sin(E), k * np.sqrt(1 - e * e) * np.cos(E)
    # random viewing direction: rotate the orbit plane by a random rotation, keep the sky (first two) components
    u = rng.standard_normal((n, 4)); u /= np.linalg.norm(u, axis=1)[:, None]
    w, p, q, r = u.T
    R0 = np.stack([1 - 2 * (q * q + r * r), 2 * (p * q - r * w)], -1)
    R1 = np.stack([2 * (p * q + r * w), 1 - 2 * (p * p + r * r)], -1)
    X = np.stack([x, y], -1); V = np.stack([vx, vy], -1)
    sx, sy = (R0 * X).sum(1), (R1 * X).sum(1); ux, uy = (R0 * V).sum(1), (R1 * V).sum(1)
    s = np.hypot(sx, sy); ok = (s >= 2000) & (s < 30000)
    return float(np.median(np.hypot(ux[ok], uy[ok]) / (V_AU * np.sqrt(1.0 / s[ok]))))


def gamma_bins(s, ratio, ref, rng):
    out = []
    edges = [(BINS_KAU[i], BINS_KAU[i + 1]) for i in range(len(BINS_KAU) - 1)] + [(BINS_KAU[0], BINS_KAU[-1])]
    for lo, hi in edges:
        x = ratio[(s >= 1000 * lo) & (s < 1000 * hi)]
        g = np.median(x) / ref
        b = np.array([np.median(x[rng.integers(0, len(x), len(x))]) for _ in range(N_BOOT)]) / ref
        out.append((lo, hi, len(x), float(g), float(b.std(ddof=1))))
    return out


def run(path, ref, rng, quiet=False):
    s, ratio = load(path)
    res = gamma_bins(s, ratio, ref, rng)
    if not quiet:
        print(f"{os.path.basename(path)}: {len(s)} pairs (SIMPLIFIED method; not the registered pipeline)")
        for lo, hi, n, g, e in res:
            tag = "  all" if (lo, hi) == (BINS_KAU[0], BINS_KAU[-1]) else ""
            print(f"  {lo:>2}-{hi:<2} kAU  n {n:6d}  gamma {g:.4f} +- {e:.4f}{tag}")
    return res


def main():
    rng = np.random.default_rng(SEED)
    ref = newton_reference(np.random.default_rng(SEED + 1))
    if len(sys.argv) > 1 and sys.argv[1] == "--check":
        # Known answers: the toy's mock tables, whose true gamma is 1 (Newton) and 1.17 (planted boost).
        summ = {r["case"]: r for r in csv.DictReader(l for l in open(os.path.join(HERE, "data", "toy_summary.csv")) if not l.startswith("#"))}
        lines, ok = [f"gamma_from_pairs.py --check  (reference median {ref:.4f}, seed {SEED})"], True
        for case in ("newton", "boost", "companions"):
            res = run(os.path.join(HERE, "data", f"toy_pairs_{case}.csv"), ref, rng, quiet=True)
            lo, hi, n, g, e = res[-1]
            truth = float(summ[case]["true_gravity_gamma"])
            if case == "companions":
                passed = g - 1 > 2 * e; rule = "reads above 1 by more than 2 errors (gravity is Newton's)"
            else:
                passed = abs(g - truth) < 2 * e; rule = f"within 2 errors of the true {truth:.2f}"
            bins = "  ".join(f"{r[3]:.3f}" for r in res[:-1])
            lines.append(f"  {case:11s} all bins {g:.4f} +- {e:.4f}  {rule}: {'PASS' if passed else 'FAIL'};  per bin {bins}")
            ok &= passed
        lines.append("CHECK: " + ("ALL PASS" if ok else "FAILED"))
        print("\n".join(lines)); open(os.path.join(HERE, "gamma_from_pairs_check.out"), "w").write("\n".join(lines) + "\n")
        sys.exit(0 if ok else 1)
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    res = run(sys.argv[1], ref, rng)
    os.makedirs(os.path.join(HERE, "work"), exist_ok=True)
    out = os.path.join(HERE, "work", "gamma_bins_" + os.path.basename(sys.argv[1]))
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["s_lo_kau", "s_hi_kau", "n_pairs", "gamma", "bootstrap_error"]); w.writerows(res)
    print(f"written: work/{os.path.basename(out)}")


if __name__ == "__main__":
    main()
