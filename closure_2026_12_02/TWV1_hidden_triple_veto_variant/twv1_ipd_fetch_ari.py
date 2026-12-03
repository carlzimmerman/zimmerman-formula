#!/usr/bin/env python3
"""TWV1 A2 fetch (AMENDMENT_A2.md section 1): ipd_gof_harmonic_amplitude for the 14,832 component ids of the base
catalogue, ARI Heidelberg Gaia TAP mirror (departure D3), anonymous, synchronous, at most 1,999 ids per call. Waits while any release-chain fetch is
alive. On HTTP 429 / server error: wait 600 s, at most 6 tries per call. Logs carry no personal paths."""
import sys
sys.dont_write_bytecode = True
import csv, datetime, hashlib, os, subprocess, time
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
CAT = REPO / "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/wide_binaries_dr4.csv"
OUT = HERE / "data" / "twv1_ipd_gof.fits"
CHAIN = ("q1_cones_dr4", "g5_parallel_fetch", "fetch_nss_dr4", "fetch_extract")
CHUNK = 1999


def log(m): print(datetime.datetime.utcnow().strftime("%H:%M:%SZ"), m, flush=True)


def chain_alive():
    me = {os.getpid(), os.getppid()}
    out = subprocess.run(["ps", "-axo", "pid=,command="], capture_output=True, text=True).stdout
    for line in out.splitlines():
        pid, _, cmd = line.strip().partition(" ")
        if int(pid) in me: continue
        if any(c in cmd for c in CHAIN) and "grep" not in cmd: return True
    return False


def main():
    while chain_alive():
        log("release-chain fetch alive; waiting 120 s"); time.sleep(120)
    log("no release-chain fetch alive; starting")
    import pyvo
    S = pyvo.dal.TAPService("https://gaia.ari.uni-heidelberg.de/tap")
    from astropy.table import vstack
    ids = sorted({int(r[k]) for r in csv.DictReader(open(CAT)) for k in ("source_id1", "source_id2")})
    log(f"ids {len(ids)}")
    parts = []
    for i in range(0, len(ids), CHUNK):
        q = ("SELECT source_id, ipd_gof_harmonic_amplitude, ipd_gof_harmonic_phase FROM gaiadr4.gaia_source "
             "WHERE source_id IN (" + ",".join(map(str, ids[i:i + CHUNK])) + ")")
        part = HERE / "data" / "parts" / f"call_{i // CHUNK + 1:02d}.fits"
        if part.exists():
            from astropy.table import Table
            parts.append(Table.read(str(part))); log(f"call {i // CHUNK + 1}: cached"); continue
        for attempt in range(1, 7):
            try:
                t = S.run_sync(q).to_table(); parts.append(t)
                part.parent.mkdir(parents=True, exist_ok=True); t.write(str(part))
                log(f"call {i // CHUNK + 1}: {len(t)} rows"); break
            except Exception as e:
                log(f"call {i // CHUNK + 1} attempt {attempt}: {type(e).__name__}: {str(e).splitlines()[0][:200]}")
                if attempt == 6: log("gave up"); return 1
                time.sleep(600)
    t = vstack(parts)
    OUT.parent.mkdir(exist_ok=True)
    t.write(OUT, overwrite=True)
    h = hashlib.sha256(OUT.read_bytes()).hexdigest()
    (OUT.parent / "twv1_ipd_gof.fits.sha256").write_text(f"{h}  twv1_ipd_gof.fits\n")
    log(f"rows {len(t)}; sha256 {h}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
