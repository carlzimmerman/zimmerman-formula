"""Independent SPARC and kappa arithmetic checks. Python 3.9+, standard library.

Run from any directory. Reads project tables, imports no project code.
The optional JSON file must be new. All results are descriptive.
"""
import argparse
from bisect import bisect_right
import json
from math import hypot, log1p, log10, pi, sqrt
from pathlib import Path
from statistics import mean, median

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "real_research/data"
DEC21 = ROOT / "closure_2026_12_21"
HALOS = DEC21 / "NWT_new_ways_to_a_theory/NWT33_wanted_share/nwt33_count.json"
KAPPAS = DEC21 / "LCK_coupling_lock/LCK3_kappa_consistency/lck3_inputs.json"
G, MSUN, KPC = 6.67430e-11, 1.98847e30, 3.0856775814913673e19
RHO_CRIT = 3 * (70 / KPC)**2 / (8*pi*G) * KPC**3 / MSUN
SCALES = (9.3603e-11, 1.1312e-10)
NAMES = ("baryons", "canonical", "alternate", "bare_halo")
GRID = range(30, 121)


def require(test, why):
    if not test:
        raise ValueError(why)


def kappa(rows):
    # Recompute LCK3. Use the side of an asymmetric interval facing the mean.
    data = [r for r in rows.values() if r["role"] == "representative"]
    require(len(data) == 5, "expected five representative estimates")
    center = 0.5
    for _ in range(50):
        w = []
        for r in data:
            if r["kind"] == "sym":
                error = hypot(r["stat"], r["sys"])
            else:
                error = r["k"] - r["lo"] if center < r["k"] else r["hi"] - r["k"]
            w.append(1 / error**2)
        new = sum(r["k"] * a for r, a in zip(data, w)) / sum(w)
        if abs(new - center) < 1e-12:
            return dict(estimate=new, se=1/sqrt(sum(w)),
                        chi2=sum(a*(r["k"]-new)**2 for r, a in zip(data, w)))
        center = new
    raise ValueError("kappa iteration did not settle")


def halo_parameters(mb, table):
    # Interpolate log halo-to-baryon ratio, constant ratio outside table.
    x, y = table["gal_lgMb"], table["gal_lgM200"]
    t = log10(mb)
    i = min(max(bisect_right(x, t)-1, 0), len(x)-2)
    f = min(1, max(0, (t-x[i])/(x[i+1]-x[i])))
    m = mb * 10**((1-f)*(y[i]-x[i]) + f*(y[i+1]-x[i+1]))
    c = 5.71 * (m*0.7/2e12)**(-0.084)
    r200 = (3*m/(800*pi*RHO_CRIT))**(1/3)
    return c, r200, G*MSUN*m*(5.41/6.41)/(log1p(c)-c/(1+c))


def valid(row, u):
    r, v, _, gas, disc, bulge = row
    return r > 0 and v > 0 and gas*abs(gas) + u*(disc**2 + 1.4*bulge**2) > 0


def score(rows, lum, hi, u, table):
    c, r200, amp = halo_parameters((u*lum + 1.33*hi)*1e9, table)
    weight = 0.0
    sums = [0.0]*4
    n = 0
    for row in rows:
        if not valid(row, u):
            continue
        r, v, err, gas, disc, bulge = row
        rm = r*3.0857e19  # rounded kpc convention of the QX8 acceleration arrays
        g = (gas*abs(gas) + u*(disc**2 + 1.4*bulge**2))*1e6/rm
        obs = v*v*1e6/rm
        x = c*min(r/r200, 1)
        models = [g] + [(g + sqrt(g*g + 4*a*g))/2 for a in SCALES]
        models.append(g + amp*(log1p(x)-x/(1+x))/rm**2)
        w = (max(1, v)/max(1, err))**2
        for j, pred in enumerate(models):
            sums[j] += w*log10(obs/pred)**2
        weight += w
        n += 1
    require(weight > 0, "no usable points")
    return [(s/weight, weight, n, u) for s in sums]


def fit(rows, lum, hi, table):
    grid = [score(rows, lum, hi, k/100, table) for k in GRID]
    return [min(col, key=lambda t: t[0]) for col in zip(*grid)]


def summarize(records):
    out = {}
    for name, data in zip(NAMES, zip(*records)):
        errors, weights, n, u = zip(*data)
        out[name] = dict(galaxies=len(n), points=sum(n),
                         pooled=sqrt(sum(a*b for a,b in zip(errors,weights))/sum(weights)),
                         equal_galaxy=sqrt(mean(errors)), median_ml=median(u),
                         at_limit=sum(v in (0.30,1.20) for v in u),
                         five_largest_share=sum(sorted(weights)[-5:])/sum(weights))
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--json", type=Path, help="optionally save a new JSON file")
    args = p.parse_args()
    table = json.loads(HALOS.read_text())
    meta = {t[0]: t for t in (s.split() for s in (DATA/"SPARC_Lelli2016c.mrt").read_text().splitlines())
            if len(t) == 19}
    fitted, fixed, outer = [], [], []
    nraw = 0
    for path in sorted((DATA/"sparc_data").glob("*_rotmod.dat")):
        t = meta[path.name.removesuffix("_rotmod.dat")]
        lum, hi = float(t[7]), float(t[13])
        rows = sorted(tuple(map(float, s.split()[:6])) for s in path.read_text().splitlines()
                      if s.strip() and not s.lstrip().startswith("#"))
        nraw += len(rows)
        fitted.append(fit(rows, lum, hi, table))
        fixed.append(score(rows, lum, hi, 0.50, table))
        # Require a common positive baryonic acceleration across all grid nodes.
        # The expression is increasing in u, so the first node suffices.
        good = [r for r in rows if valid(r, 0.30)]
        if len(good) < 6:
            continue
        half = len(good)//2
        require(good[half-1][0] < good[half][0], "a tied radius crosses the split")
        train = fit(good[:half], lum, hi, table)
        outer.append([score(good[half:], lum, hi, q[3], table)[i] for i,q in enumerate(train)])
    require((len(fitted), nraw) == (175, 3391), "SPARC sample changed")
    result = dict(raw_points=nraw, fitted=summarize(fitted), fixed=summarize(fixed),
                  outer=summarize(outer), outer_wins_vs_bare_halo={
                      NAMES[i]: sum(q[i][0] < q[3][0] for q in outer) for i in (1,2)},
                  kappa={k: kappa(v) for k,v in json.loads(KAPPAS.read_text()).items()
                         if k in ("canonical", "alt")})
    for key, expected in [("fitted", (0.25282,0.05409,0.05372,0.06835)),
                          ("fixed", (0.45440,0.11243,0.10288,0.13570))]:
        for name, ref in zip(NAMES, expected):
            require(abs(result[key][name]["pooled"]-ref) < 1e-5, "disagreement for "+name)
    for k, ref in [("canonical", 0.456), ("alt", 0.377)]:
        require(abs(result["kappa"][k]["estimate"]-ref) < 0.0005, "check LCK3 inputs")
    print("sample       model       galaxies points   pooled  equal-galaxy  (rms dex)")
    for sample in ("fitted","fixed","outer"):
        for name, q in result[sample].items():
            print(f"{sample:12} {name:11} {q['galaxies']:8} {q['points']:6} "
                  f"{q['pooled']:8.5f} {q['equal_galaxy']:13.5f}")
    print("Outer wins over bare halo", result["outer_wins_vs_bare_halo"])
    print("Kappa", result["kappa"])
    if args.json:
        with args.json.open("x") as f:
            json.dump(result, f, indent=2, sort_keys=True)
            f.write("\n")


if __name__ == "__main__":
    main()
