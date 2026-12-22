#!/usr/bin/env python3
"""WBC18 addendum E: how many stars share a host pair's distance and motion? (rules in ADDENDUM_E_YOUNG_GROUPS.md; information only)

fetch  from GAVO, per host pair: DR4 stars in the sky cells within 2 pc that pass the published parallax rule against the pair and lie
       in a box around its motion, wide enough for the four shifted motions; the Pleiades come first
table  counts, expected chance members, words and controls -> WBC18_young_groups.csv. Columns ending in _slow (only neighbours slower
       than the companion's own speed limit) and _good (only parallax/error of 20 or more) were added after the first result.
Usage: python3 -I wbc18_young.py CACHE_DIR fetch K N      python3 -I wbc18_young.py CACHE_DIR table
"""
import csv
import io
import math
import sys
import time
from pathlib import Path

import healpy

sys.path.insert(0, str(Path(__file__).resolve().parent))
from wbc18_common import GAVO, HERE, angsep, curl, num, read_csv, write_csv  # noqa: E402
from wbc18_fields import mass  # noqa: E402
from wbc18_groups import weighted  # noqa: E402

IN, MID, OUT, VMAX, SHIFT, YIELD = 0.2, 0.5, 2.0, 3.0, 10.0, 0.05  # pc, pc, pc, km/s, km/s, share of searched pairs with a companion
LEVEL = 7  # HEALPix level of the sky cells, 0.21 square degrees each
KMS = 4.74047e-3  # km/s per (mas/yr x pc)
SHIFTS = {"+RA": (1, 0), "-RA": (-1, 0), "+Dec": (0, 1), "-Dec": (0, -1)}
COLS = "source_id,ra,dec,parallax,parallax_error,pmra,pmdec,pmra_error,pmdec_error,phot_g_mean_mag"
PLEIADES = dict(key="Pleiades", ra=56.75, dec=24.12, plx=7.36, err=0.02, pm=(20.0, -45.5), rv=5.5, thirds=[])


def pairs():
    """Host pairs of the passing stars: centre and motion of the centre of mass, weighted parallax, radial velocity if any."""
    V = {r["source_id"]: r for r in read_csv(HERE / "WBC18_gaia_dr4.csv")}
    out = {}
    for r in read_csv(HERE / "WBC18_verdicts.csv"):
        if r["verdict"] not in ("NEW", "PASS_SIMBAD_PENDING"):
            continue
        k = f"{r['sid_A']}_{r['sid_B']}"
        if k not in out:
            a, b = V[r["sid_A"]], V[r["sid_B"]]
            p, e, _ = weighted((a, b))
            ma, mb = (float(mass(num(x["phot_g_mean_mag"]) - 5 * math.log10(100 / p))) for x in (a, b))
            f = ma / (ma + mb)
            q = {c: f * num(a[c]) + (1 - f) * num(b[c]) for c in ("ra", "dec", "pmra", "pmdec")}
            rv = next((num(V[s]["radial_velocity"]) for s in (r["sid_A"], r["sid_B"], r["third_sid"]) if not math.isnan(num(V[s]["radial_velocity"]))), None)
            out[k] = dict(key=k, ra=q["ra"], dec=q["dec"], plx=p, err=e, pm=(q["pmra"], q["pmdec"]), rv=rv, thirds=[])
        out[k]["thirds"].append((r["third_sid"], r["group"], num(r["sep_AU"]), num(r["v_esc" if r["group"] == "newtonian" else "v_esc_fw"])))
    return [PLEIADES] + list(out.values())


def axes(ra, dec):
    a, d = math.radians(ra), math.radians(dec)
    return ((-math.sin(a), math.cos(a), 0.0), (-math.sin(d) * math.cos(a), -math.sin(d) * math.sin(a), math.cos(d)),
            (math.cos(d) * math.cos(a), math.cos(d) * math.sin(a), math.sin(d)))


def turned(t, ra, dec):
    """The pair's space motion as proper motion (km/s in RA and Dec) at another place of the sky."""
    p, q, r = axes(t["ra"], t["dec"])
    k = KMS * 1000 / t["plx"]
    v = [k * t["pm"][0] * p[i] + k * t["pm"][1] * q[i] + (t["rv"] or 0.0) * r[i] for i in range(3)]
    p, q, _ = axes(ra, dec)
    return sum(x * y for x, y in zip(v, p)), sum(x * y for x, y in zip(v, q))


def query(t):
    """Sky cells that cover the 2 pc circle, and the other conditions of the query."""
    d = 1000 / t["plx"]
    rad = math.degrees(OUT / d)
    edge = [turned(t, t["ra"] + rad * math.cos(w) / math.cos(math.radians(t["dec"])), t["dec"] + rad * math.sin(w)) for w in (k * math.pi / 8 for k in range(16))]
    edge.append(turned(t, t["ra"], t["dec"]))
    w = VMAX + SHIFT + 1.0
    box = [(f(e[i] for e in edge) + s * w) / (KMS * d) for i in (0, 1) for f, s in ((min, -1), (max, 1))]
    cells = healpy.query_disc(2 ** LEVEL, healpy.ang2vec(t["ra"], t["dec"], lonlat=True), math.radians(rad), inclusive=True, fact=4, nest=True)
    return (sorted(map(int, cells)),
            f"parallax > 5*parallax_error and abs(parallax-{t['plx']:.5f}) < 3*sqrt(parallax_error*parallax_error+{t['err'] ** 2 + 0.05 ** 2:.7f}) "
            f"and pmra between {box[0]:.3f} and {box[1]:.3f} and pmdec between {box[2]:.3f} and {box[3]:.3f}")


def ask(cond, pix, level):
    """The stars of some sky cells, by Gaia id: the upper bits of an id are the HEALPix cell. The server stops a query after 20 s;
    then the cells are asked one by one, and a single cell in four parts. None if the server does not answer."""
    f, R = 2 ** 35 * 4 ** (12 - level), []
    for x in pix:
        if R and R[-1][1] == x * f - 1:
            R[-1][1] = (x + 1) * f - 1
        else:
            R.append([x * f, (x + 1) * f - 1])
    q = f"select {COLS} from gaia.dr4lite where ({' or '.join(f'source_id between {x} and {y}' for x, y in R)}) and {cond}"
    for i in range(4):
        o = curl(["-X", "POST", GAVO] + [x for y in ("REQUEST=doQuery", "LANG=ADQL", "FORMAT=csv", "MAXREC=200000", "QUERY=" + q) for x in ("--data-urlencode", y)], 60)
        time.sleep(0.5)
        if o.startswith("source_id"):
            return list(csv.DictReader(io.StringIO(o)))
        if "timed out" in o:
            parts = [([x], level) for x in pix] if len(pix) > 1 else [([4 * pix[0] + j], level + 1) for j in range(4)]
            got = [ask(cond, *x) for x in parts] if level < 11 else [None]
            return None if None in got else [r for g in got for r in g]
        time.sleep(10 * (i + 1))
    return None


def fetch(cache, k, n):
    bad = 0
    for t in pairs()[k::n]:
        f = cache / f"group_{t['key']}.csv"
        if f.exists() and f.stat().st_size:
            continue
        t0 = time.time()
        cells, cond = query(t)
        rows = ask(cond, cells, LEVEL)
        if rows is None:
            bad += 1
            print("NO ANSWER", t["key"], flush=True)
        else:
            write_csv(f, rows, COLS.split(","))
            print(t["key"], len(rows), "rows", f"{time.time() - t0:.0f}s", flush=True)
    print("part done;", bad, "without an answer", time.strftime("%H:%M"))
    return bad


def tail(n, mean):
    """Poisson probability of n or more."""
    return 1.0 if n == 0 else max(0.0, 1 - sum(math.exp(-mean + k * math.log(mean) - math.lgamma(k + 1)) for k in range(n))) if n < 30 else 0.0


def in_group(n, others):
    m = max(sum(others) / len(others), 0.25)
    return n >= 4 and tail(n, m) < 1e-3


def count(t, rows, good=False, vmax=VMAX):
    """Neighbours from 0.2 to 2 pc, from 0.2 to 0.5 pc, and from 0.2 to 2 pc for each shifted motion."""
    d = 1000 / t["plx"]
    S = []
    for r in rows:
        ra, dec = num(r["ra"]), num(r["dec"])
        s = angsep(t["ra"], t["dec"], ra, dec) / 206264.806 * d
        if IN <= s < OUT and (not good or num(r["parallax"]) >= 20 * num(r["parallax_error"])):
            e = turned(t, ra, dec)
            S.append((s, KMS * d * num(r["pmra"]) - e[0], KMS * d * num(r["pmdec"]) - e[1]))
    n = lambda x, y, lim: sum(s < lim and math.hypot(a - x, b - y) < vmax for s, a, b in S)  # noqa: E731
    return n(0, 0, OUT), n(0, 0, MID), [n(SHIFT * x, SHIFT * y, OUT) for x, y in SHIFTS.values()]


def density(n, inner):
    return max(n / (math.pi * (OUT ** 2 - IN ** 2)), inner / (math.pi * (MID ** 2 - IN ** 2)))


def table(cache):
    P, out, away, away_good, lost, missing = pairs(), [], 0, 0, [], []
    share = lambda E: f"{E / (E + YIELD):.3f}"  # noqa: E731
    for t in P:
        f = cache / f"group_{t['key']}.csv"
        if not f.exists():
            missing.append(t["key"])
            continue
        rows = read_csv(f)
        N, Nin, sh = count(t, rows)
        G, Gin, gs = count(t, rows, good=True)
        dens = density(N, Nin)
        away += sum(in_group(x, sh[:i] + sh[i + 1:]) for i, x in enumerate(sh))
        away_good += sum(in_group(x, gs[:i] + gs[i + 1:]) for i, x in enumerate(gs))
        if t is PLEIADES:
            print("PASS" if N >= 100 else "FAIL", f"control: {N} stars share the Pleiades' distance and motion; shifted motions {sh}")
            good = N >= 100
            continue
        ids = {r["source_id"] for r in rows}
        for s, tier, sep, limit in t["thirds"]:
            if s not in ids:
                lost.append(s)
            area = math.pi * (sep / 206264.806) ** 2
            E, slow = dens * area, count(t, rows, vmax=min(limit, VMAX))[0]
            g = in_group(N, sh)
            risk = E / (E + YIELD)
            out.append(dict(third_sid=s, group=tier, pair=t["key"], d_pc=f"{1000 / t['plx']:.1f}", sep_AU=f"{sep:.0f}", rv_used="" if t["rv"] is None else f"{t['rv']:.1f}",
                            N=N, N_inner=Nin, N_shifted=" ".join(map(str, sh)), density_per_pc2=f"{dens:.3f}", expected=f"{E:.2e}", share_at_risk=share(E),
                            N_slow=slow, share_at_risk_slow=share(E * slow / N if N else 0.0), N_good=G, N_shifted_good=" ".join(map(str, gs)), share_at_risk_good=share(density(G, Gin) * area),
                            word=("IN_GROUP" + ("; AT_RISK" if risk > 0.10 else "")) if g else "NO_SIGN_OF_A_GROUP"))
    if missing:
        sys.exit(f"{len(missing)} fields are missing; nothing written")
    ok = good and not lost and not away
    print("PASS" if not lost else "FAIL", f"control: the companion itself is in the reply for {len(out) - len(lost)} of {len(out)}", lost)
    print("PASS" if not away else "FAIL", f"control: {away} of {4 * len(P)} shifted motions look like a group; with well measured stars only (added afterwards) {away_good}")
    write_csv(HERE / "WBC18_young_groups.csv", sorted(out, key=lambda r: -float(r["share_at_risk"])))
    print(len(out), "stars:", {w: sum(r["word"] == w for r in out) for w in sorted({r["word"] for r in out})}, "| expected chance members, all together:", f"{sum(float(r['expected']) for r in out):.3f}")
    for r in sorted(out, key=lambda r: -float(r["share_at_risk"])):
        if r["word"] != "NO_SIGN_OF_A_GROUP" or float(r["share_at_risk"]) > 0.02:
            print("  ", r["third_sid"], r["group"][:4], f"{r['d_pc']} pc, {r['sep_AU']} AU, N {r['N']} ({r['N_inner']} within 0.5 pc), shifted {r['N_shifted']}, expected {r['expected']}, share at risk {r['share_at_risk']}", r["word"],
                  f"| slower than its limit: {r['N_slow']}, share {r['share_at_risk_slow']} | well measured: {r['N_good']}, shifted {r['N_shifted_good']}, share {r['share_at_risk_good']}")
    return 0 if ok else 1


if __name__ == "__main__":
    c = Path(sys.argv[1])
    c.mkdir(parents=True, exist_ok=True)
    sys.exit(table(c) if sys.argv[2] == "table" else fetch(c, int(sys.argv[3]), int(sys.argv[4])))
