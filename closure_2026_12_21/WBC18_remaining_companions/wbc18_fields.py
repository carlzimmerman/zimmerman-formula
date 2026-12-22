#!/usr/bin/env python3
"""WBC18 step 7: decoys in each companion's own Gaia field, and the recomputed gravity groups (FROZEN_CRITERIA.md).

fetch   one DR4 cone per host pair (centre = midpoint, radius = 30*plx_pair + half the host separation + 2"), from
        gaiadr4.all_source_astrometry with G from gaiadr4.gaia_source and the reliability flags
gavo    the same cones from GAVO's gaia.dr4lite, for fields ESA did not return and for the comparison
flags   ESA's reliability flags, by id, for the bound rows of the GAVO fields (GAVO's copy has no flags)
screen  the published selection (WBC14_fields.py), rewritten with text ids: real host motion and 8 shifted motions
        (10 and 20 km/s in +-RA, +-Dec); first compares both servers on every field both returned; then uses ESA's field
        where there is one, GAVO's otherwise; writes WBC18_field_rows.csv and WBC18_decoy.csv
codecheck  the published screen() on the same files; every row must match

Usage: python3 -I wbc18_fields.py CACHE_DIR fetch|gavo K N   (part K of N; CACHE_DIR/esa and CACHE_DIR/gavo)
       python3 -I wbc18_fields.py CACHE_DIR flags|screen
       python3 wbc18_fields.py CACHE_DIR codecheck
"""
import math
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from wbc18_common import ESA, GAVO, HERE, ROOT, WIN1, angsep, curl, num, read_csv, tap, write_csv  # noqa: E402

DECOYS = [(0, 0, "real")] + [(k + 1, v, d) for k, (v, d) in enumerate((v, d) for v in (10, 20) for d in ("+RA", "-RA", "+Dec", "-Dec"))]
G_SI, MSUN, AU, A0, A0_ALT = 6.67430e-11, 1.98892e30, 1.495978707e11, 9.36e-11, 1.13e-10
COLS = ("a.source_id,a.ra,a.dec,a.parallax,a.parallax_error,a.pmra,a.pmdec,a.pmra_error,a.pmdec_error,g.phot_g_mean_mag,"
        "a.in_gaia_source,a.quality_flag,a.unreliable_astrometry")
LITE = "source_id,ra,dec,parallax,parallax_error,pmra,pmdec,pmra_error,pmdec_error,phot_g_mean_mag"
KEYS = ("ra", "dec", "parallax", "parallax_error", "pmra", "pmdec", "pmra_error", "pmdec_error", "phot_g_mean_mag")
_x = np.linspace(-1.46, 0.99, 4000)  # Banik+2024 eq. 6, as in wide_binary_pipeline.mass_of_MG
_m = 4.887 - 5.693 * _x + 0.4164 * _x ** 2 + 0.9611 * _x ** 3


def mass(MG):
    return np.exp(np.interp(np.clip(MG, 0.6, 11.1), _m[::-1], _x[::-1]))


def pairs():
    """Host pairs of the 185 with fresh DR4 values: (A, B, values of A, values of B, pair parallax, separation)."""
    V = {r["source_id"]: r for r in read_csv(HERE / "WBC18_gaia_dr4.csv")}
    out = {}
    for r in read_csv(WIN1 / "win1_candidates_185.csv"):
        k = (r["sid_A"], r["sid_B"])
        if k not in out:
            a, b = ({q: num(V[s][q]) for q in KEYS} for s in k)
            out[k] = (a, b, 0.5 * (a["parallax"] + b["parallax"]), angsep(a["ra"], a["dec"], b["ra"], b["dec"]))
    return out


def fetch(cache, server, k, n):
    bad = 0
    for (sa, sb), (a, b, plx, th) in list(pairs().items())[k::n]:
        f = cache / f"field_{sa}_{sb}.csv"
        if f.exists() and f.stat().st_size:
            continue
        ra, dec, rad = 0.5 * (a["ra"] + b["ra"]), 0.5 * (a["dec"] + b["dec"]), (30 * plx + 0.5 * th + 2) / 3600
        if abs(a["ra"] - b["ra"]) > 180:
            sys.exit("pair across RA 0: midpoint needs care")
        if server == ESA:
            q = (f"select {COLS} from gaiadr4.all_source_astrometry a left join gaiadr4.gaia_source g on g.source_id=a.source_id "
                 f"where 1=contains(point('ICRS',a.ra,a.dec),circle('ICRS',{ra:.8f},{dec:.8f},{rad:.6f}))")
        else:
            q = f"select {LITE} from gaia.dr4lite where 1=contains(point('ICRS',ra,dec),circle('ICRS',{ra:.8f},{dec:.8f},{rad:.6f}))"
        t = time.time()
        for i in range(7):
            extra = [] if server == ESA else ["--data-urlencode", "MAXREC=200000"]
            o = curl(["-X", "POST", server, "--data-urlencode", "REQUEST=doQuery", "--data-urlencode", "LANG=ADQL",
                      "--data-urlencode", "FORMAT=csv", "--data-urlencode", "QUERY=" + q] + extra, 240)
            if o.startswith("source_id") and sa in o and sb in o:  # the two hosts lie inside their own cone
                f.with_suffix(".tmp").write_text(o)
                f.with_suffix(".tmp").rename(f)
                print(sa, o.count("\n") - 1, "stars", f"{time.time() - t:.0f}s", flush=True)
                break
            time.sleep(10 * (i + 1))
        else:
            bad += 1
            print("NO ANSWER", sa, sb, flush=True)
        time.sleep(1.0)
    print("part done;", bad, "fields without an answer")
    return bad


def screen_one(key, host, rows):
    """All rows of the published selection for one field, real and shifted motions, with bound and clean-geometry marks."""
    (sa, sb), (a, b, plx_pair, _) = key, host
    rows = [r for r in rows if r["source_id"] not in key]
    X = {q: np.array([num(r[q]) for r in rows], float) for q in KEYS}
    A = np.array([angsep(a["ra"], a["dec"], x, y) for x, y in zip(X["ra"], X["dec"])])
    B = np.array([angsep(b["ra"], b["dec"], x, y) for x, y in zip(X["ra"], X["dec"])])
    H = {q: np.where(A <= B, a[q], b[q]) for q in KEYS}
    th = np.minimum(A, B)
    dm = 0.5 * (1000 / a["parallax"] + 1000 / b["parallax"])
    MG = lambda G: G - 5 * math.log10(dm / 10)  # noqa: E731
    with np.errstate(invalid="ignore", divide="ignore"):
        fin = np.all([np.isfinite(X[q]) for q in KEYS[2:]], axis=0) & (X["phot_g_mean_mag"] < 22) & (th <= 30 * plx_pair)
        dpar = np.abs(H["parallax"] - X["parallax"]) / np.hypot(H["parallax_error"], X["parallax_error"])
        orb = 0.44428 * H["parallax"] ** 1.5 * th ** -0.5
        Mt = mass(MG(a["phot_g_mean_mag"])) + mass(MG(b["phot_g_mean_mag"])) + mass(MG(X["phot_g_mean_mag"]))
        sep = th * dm
        vesc = 42.1 * np.sqrt(Mt / sep)
        y = G_SI * Mt * MSUN / (sep * AU) ** 2
        vfw, vfw2 = (math.sqrt(2) * 29.7847 * np.sqrt(Mt / sep) * (1 + a0 / y) ** 0.25 for a0 in (A0, A0_ALT))
    clean = (abs(a["parallax"] - b["parallax"]) / max(a["parallax"], b["parallax"]) < 0.10) & (th > 0.1) & (sep <= 32000) & (X["parallax"] > 0)
    out = []
    for k, v, d in DECOYS:
        s = v * H["parallax"] / 4.74047
        with np.errstate(invalid="ignore", divide="ignore"):
            dr = H["pmra"] + s * {"+RA": 1, "-RA": -1}.get(d, 0) - X["pmra"]
            dd = H["pmdec"] + s * {"+Dec": 1, "-Dec": -1}.get(d, 0) - X["pmdec"]
            dmu = np.hypot(dr, dd)
            er, ed = np.hypot(H["pmra_error"], X["pmra_error"]), np.hypot(H["pmdec_error"], X["pmdec_error"])
            sig = np.where(dmu > 0, np.hypot(er * dr, ed * dd) / np.where(dmu > 0, dmu, 1), np.hypot(er, ed))
            keep = fin & (dpar < 3) & ((dmu < 5 * sig) | (dmu < orb + 2 * sig))
        for i in np.flatnonzero(keep):
            vr = 4.74047e-3 * dmu[i] * dm
            out.append(dict(sid_A=sa, sid_B=sb, decoy=k, v_shift=v, direction=d, third_sid=rows[i]["source_id"], G=X["phot_g_mean_mag"][i], th_min=th[i],
                            sep_AU=sep[i], v_rel=vr, v_esc=vesc[i], v_esc_fw=vfw[i], v_esc_fw_alt=vfw2[i], N_bound=bool(vr < vesc[i]),
                            FW_only=bool(vesc[i] <= vr < vfw[i]), clean_geom=bool(clean[i]),
                            R=(rows[i].get("in_gaia_source"), rows[i].get("quality_flag"), rows[i].get("unreliable_astrometry")) == ("true", "0", "false")))
    return out


def field(cache, server, k):
    f = cache / server / f"field_{k[0]}_{k[1]}.csv"
    return read_csv(f) if f.exists() and f.stat().st_size else None


def flags(cache, ids=()):
    """Known reliability flags; asks ESA for the ids that are not known yet."""
    f = cache / "flags.csv"
    F = {r["source_id"]: r for r in read_csv(f)} if f.exists() else {}
    todo = sorted(set(ids) - F.keys())
    for i in range(0, len(todo), 150):
        r = tap("select source_id,in_gaia_source,quality_flag,unreliable_astrometry from gaiadr4.all_source_astrometry "
                f"where source_id in ({','.join(todo[i:i + 150])})")
        if r is None:
            print("NO ANSWER for a batch of flags")
            continue
        blank = dict(in_gaia_source="", quality_flag="", unreliable_astrometry="")  # asked, but not in ESA's astrometry table
        F.update({i: dict(source_id=i, **blank) for i in todo[i:i + 150]})
        F.update({x["source_id"]: x for x in r})
        write_csv(f, list(F.values()))
        time.sleep(1.5)
    return F


def screen(cache, P, server, F=None):
    """Rows of every field one server returned; for GAVO the flags come from F."""
    K = {}
    for k, h in P.items():
        rows = field(cache, server, k)
        if rows is None:
            continue
        if server == "gavo":
            rows = [r | {q: v for q, v in (F or {}).get(r["source_id"], {}).items()} for r in rows]
        K[k] = screen_one(k, h, rows)
    return K


def counted(rows):
    return [r for r in rows if (r["N_bound"] or r["FW_only"]) and r["clean_geom"]]


def main():
    cache, mode = Path(sys.argv[1]), sys.argv[2]
    for d in ("esa", "gavo"):
        (cache / d).mkdir(parents=True, exist_ok=True)
    if mode in ("fetch", "gavo"):
        return fetch(cache / ("esa" if mode == "fetch" else "gavo"), ESA if mode == "fetch" else GAVO, int(sys.argv[3]), int(sys.argv[4]))
    P = pairs()
    if mode == "flags":
        want = {r["third_sid"] for rows in screen(cache, P, "gavo").values() for r in counted(rows)}
        F = flags(cache, want)
        print(len(want), "stars in bound rows;", len(want - F.keys()), "without flags")
        return len(want - F.keys())
    if mode == "codecheck":
        return codecheck(cache, P)
    F = flags(cache)
    E, V = screen(cache, P, "esa"), screen(cache, P, "gavo", F)
    lost = {r["third_sid"] for rows in V.values() for r in counted(rows)} - F.keys()
    if lost:
        sys.exit(f"{len(lost)} stars without flags; run the flags mode first")
    sig = lambda rows: {(r["decoy"], r["third_sid"], r["N_bound"], r["FW_only"]) for r in counted(rows) if r["R"]}  # noqa: E731
    both = E.keys() & V.keys()
    same = sum(sig(E[k]) == sig(V[k]) for k in both)
    ok = same == len(both) >= 10
    print("PASS" if ok else "FAIL", f"ESA and GAVO give the same reliable bound rows, real and shifted, in {same} of {len(both)} fields that both returned "
          f"({sum(len(sig(E[k])) for k in both)} rows)")
    use = {k: ("ESA" if k in E else "GAVO" if k in V and ok else "missing") for k in P}
    B = [r | dict(server=use[k]) for k in P if use[k] != "missing" for r in counted(E[k] if use[k] == "ESA" else V[k])]
    write_csv(HERE / "WBC18_field_rows.csv", [{k: f"{v:.6g}" if isinstance(v, float) else v for k, v in r.items()} for r in B])
    tier = {r["third_sid"]: r["group"] for r in read_csv(HERE / "WBC18_groups.csv")}
    out = []
    for r in read_csv(WIN1 / "win1_candidates_185.csv"):
        k, s = (r["sid_A"], r["sid_B"]), r["third_sid"]
        f = [x for x in B if (x["sid_A"], x["sid_B"]) == k]
        col = "FW_only" if tier[s] == "framework_only" else "N_bound"
        me = [x for x in f if x["third_sid"] == s and x["decoy"] == 0]
        dec = [x for x in f if x["decoy"] > 0 and x["R"]]
        same = sum(x[col] for x in dec)
        out.append(dict(third_sid=s, group=tier[s], field=use[k], recovered="yes" if me and me[0][col] else "no", reliable="yes" if me and me[0]["R"] else "no",
                        own_field_decoys=len(dec), own_field_decoys_same_group=same, BUSY_FIELD="yes" if same else "no"))
    write_csv(HERE / "WBC18_decoy.csv", out)
    print("fields used:", {v: sum(x == v for x in use.values()) for v in ("ESA", "GAVO", "missing")})
    for k, v, d in DECOYS:
        s = [x for x in B if x["decoy"] == k and x["R"]]
        print(f"motion {k} {v:2d} km/s {d:5s} reliable: Newtonian-bound {sum(x['N_bound'] for x in s):4d} framework-only {sum(x['FW_only'] for x in s):3d}")
    print("recovered", sum(x["recovered"] == "yes" for x in out), "of", len(out), "; reliable", sum(x["reliable"] == "yes" for x in out), "; busy fields",
          sum(x["BUSY_FIELD"] == "yes" for x in out))
    return not ok


def codecheck(cache, P):
    """The published function on the same files: ESA fields and GAVO fields."""
    bad = 0
    for server in ("esa", "gavo"):
        K = screen(cache, P, server)
        bad += compare_code(cache / server, {k: P[k] for k in K}, [r for v in K.values() for r in v], server)
    return bad


def compare_code(cache, P, K, server):
    import pandas as pd
    sys.path.insert(0, str(ROOT / "closure_2026_12_18/WBC14_wbc13_verification"))
    import WBC14_fields as W
    rows = []
    for (sa, sb), (a, b, plx, th) in P.items():
        rows.append(dict(sid_A=int(sa), sid_B=int(sb), plx_pair=plx, th_AB=th, rmax=30 * plx, **{k + "_A": v for k, v in a.items()}, **{k + "_B": v for k, v in b.items()}))
    D = pd.DataFrame(rows)
    D["sid_A"], D["sid_B"] = D.sid_A.astype("int64"), D.sid_B.astype("int64")
    pub = {(str(r.sid_A), int(r.decoy), str(r.third_sid)): r for r in W.screen(D, cache).itertuples()}
    mine = {(r["sid_A"], r["decoy"], r["third_sid"]): r for r in K}
    worst, flags = 0.0, 0
    for k in pub.keys() & mine.keys():
        p, m = pub[k], mine[k]
        worst = max([worst] + [abs(getattr(p, q) / m[q] - 1) for q in ("sep_AU", "v_rel", "v_esc", "v_esc_fw")])
        flags += (bool(p.N_bound), bool(p.FW_only), bool(p.clean_geom)) != (m["N_bound"], m["FW_only"], m["clean_geom"])
    ok = pub.keys() == mine.keys() and worst < 1e-6 and not flags
    print("PASS" if ok else "FAIL", f"code check on {len(P)} {server} fields: published screen {len(pub)} rows, this code {len(mine)}, in common {len(pub.keys() & mine.keys())}; "
          f"largest relative difference {worst:.1e}; different marks {flags}")
    return not ok


if __name__ == "__main__":
    sys.exit(main())
