#!/usr/bin/env python3
"""MPD6 sample fetch (FROZEN_CRITERIA.md section 1). ESA Gaia archive, anonymous TAP async only (no login). For each of
24 equal source_id ranges: a COUNT(*) of the range, then the rows; the file's row count must equal the count. Each
range's ADQL, count, rows and sha256 go to mpd6_fetch.log in the lane; the rows go to the data folder given (outside
git). A range already on disk with a logged sha256 is not re-queried.

    python3 -I -B mpd6_fetch.py DATA_DIR
Information only; adopts nothing.
"""
import os, sys, time, hashlib, csv, io, urllib.request, urllib.parse, re

TAP = "https://gea.esac.esa.int/tap-server/tap/async"
HERE = os.path.dirname(os.path.abspath(__file__))
STEP = 288230376151711744
EDGES = [i * STEP for i in range(25)]
assert EDGES[-1] == 6917529027641081856
WHERE = """WHERE g.parallax >= 1.2 AND g.parallax_over_error >= 10 AND g.ruwe < 1.4 AND g.bp_rp >= 0.9
AND g.phot_g_mean_mag + 5*LOG10(ABS(g.parallax) + 0.000000001) - 10 BETWEEN -1.5 AND 4.0"""
FROM = "FROM gaiadr4.gaia_source AS g LEFT OUTER JOIN gaiadr4.all_source_rvs AS r ON r.source_id = g.source_id"
COLS = """g.source_id, g.ra, g.dec, g.l, g.b, g.parallax, g.parallax_error, g.tentative_parallax_bias, g.pmra, g.pmdec,
g.pmra_error, g.pmdec_error, g.pmra_pmdec_corr, g.parallax_pmra_corr, g.parallax_pmdec_corr, g.phot_g_mean_mag, g.bp_rp,
g.ag, g.ebpminrp, g.extinction_origin, g.ruwe, g.radial_velocity, g.radial_velocity_error, g.radial_velocity_origin,
g.rv_renormalised_gof, r.rv_chisq_pvalue, r.rv_nb_stat_transits_robust"""
RANGE = "\nAND g.source_id >= {lo} AND g.source_id < {hi}"
LOGF = os.path.join(HERE, "mpd6_fetch.log")


def P(s):
    line = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()) + " " + s
    print(line, flush=True); open(LOGF, "a").write(line + "\n")


def run(q, timeout_s=3600):
    data = urllib.parse.urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", PHASE="RUN", MAXREC="2000000", QUERY=q)).encode()
    class NoRedir(urllib.request.HTTPRedirectHandler):
        def redirect_request(self, *a, **k):
            return None
    op = urllib.request.build_opener(NoRedir)
    try:
        r = op.open(urllib.request.Request(TAP, data=data), timeout=120); loc = r.headers["Location"]
    except urllib.error.HTTPError as e:
        loc = e.headers.get("Location")
        if not loc:
            raise
    t0 = time.time()
    while True:
        ph = urllib.request.urlopen(loc + "/phase", timeout=60).read().decode().strip()
        if ph in ("COMPLETED", "ERROR", "ABORTED"):
            break
        if time.time() - t0 > timeout_s:
            raise RuntimeError("timeout")
        time.sleep(10)
    if ph != "COMPLETED":
        txt = urllib.request.urlopen(loc, timeout=60).read().decode(errors="replace")
        m = re.findall(r"Because: ([^\]]{0,300})", txt)
        raise RuntimeError(f"phase {ph}: {m[:1]}")
    return urllib.request.urlopen(loc + "/results/result", timeout=600).read()


def fetch_split(lo, hi, tag, depth):
    """Departure D1 (transport only): a range whose job is ABORTED is fetched in four sub-ranges, recursively up to three
    levels, and the pieces are joined in source_id order under one header."""
    q = f"SELECT {COLS}\n{FROM}\n{WHERE}{RANGE.format(lo=lo, hi=hi)}"
    try:
        r = run(q)
        if depth:
            P(f"{tag} sub-range (level {depth}) fetched ({len(r)} bytes): source_id >= {lo} AND < {hi}")
        return r
    except RuntimeError as e1:
        if "ABORTED" not in str(e1) or depth >= 3:
            raise
    P(f"{tag} job ABORTED at level {depth} for source_id >= {lo} AND < {hi}; split in four")
    raw = b""; step = (hi - lo) // 4
    for j in range(4):
        l2 = lo + j * step; h2 = hi if j == 3 else l2 + step
        rj = fetch_split(l2, h2, tag, depth + 1)
        if not raw:
            raw = rj
        else:
            body = rj.split(b"\n", 1)[1] if b"\n" in rj else b""
            if raw and not raw.endswith(b"\n"):
                raw += b"\n"
            raw += body
    return raw


def main():
    out = sys.argv[1]; os.makedirs(out, exist_ok=True)
    done = open(LOGF).read() if os.path.exists(LOGF) else ""
    tot = 0
    for i in range(24):
        lo, hi = EDGES[i], EDGES[i + 1]; f = os.path.join(out, f"mpd6_dr4_range{i:02d}.csv")
        tag = f"range {i:02d}:"
        if os.path.exists(f) and f"{tag} OK" in done:
            n = sum(1 for _ in open(f)) - 1; tot += n; P(f"{tag} on disk ({n} rows), skipped"); continue
        for wait in (60, 300, 600, 1200, None):
            try:
                cq = f"SELECT COUNT(*) AS n {FROM}\n{WHERE}{RANGE.format(lo=lo, hi=hi)}"
                cnt = int(run(cq).decode().split()[1])
                q = f"SELECT {COLS}\n{FROM}\n{WHERE}{RANGE.format(lo=lo, hi=hi)}"
                raw = fetch_split(lo, hi, tag, 0)
                open(f + ".part", "wb").write(raw); os.replace(f + ".part", f)
                n = sum(1 for _ in csv.reader(io.StringIO(raw.decode()))) - 1
                h = hashlib.sha256(raw).hexdigest()
                if n != cnt:
                    raise RuntimeError(f"rows {n} != COUNT {cnt}")
                P(f"{tag} OK rows {n} = COUNT {cnt}; sha256 {h}; file {os.path.basename(f)}; query:\n{q}")
                tot += n; break
            except Exception as e:
                P(f"{tag} FAILED ({type(e).__name__}: {str(e)[:300]})")
                if wait is None:
                    P(f"{tag} giving up"); break
                time.sleep(wait)
    cq = f"SELECT COUNT(*) AS n {FROM}\n{WHERE}"
    try:
        T = int(run(cq).decode().split()[1])
    except Exception as e:
        T = -1; P(f"total COUNT failed ({type(e).__name__})")
    P(f"TOTAL rows on disk {tot}; total COUNT {T}; {'MATCH' if tot == T else 'MISMATCH'}")


if __name__ == "__main__":
    main()
