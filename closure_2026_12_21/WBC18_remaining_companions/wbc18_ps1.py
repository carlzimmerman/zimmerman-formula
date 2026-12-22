#!/usr/bin/env python3
"""WBC18 step 8: Pan-STARRS DR2 position (VizieR II/389, CfA mirror) against the DR4 position moved with the DR4 motion.

Rule and thresholds of WBC14 check 3 (WBC10_ps1.py), unchanged: 3" cone; CONSISTENT if the offset from the moved position is
below 200 mas and, when the star moved more than 300 mas, smaller than the offset from the unmoved position; otherwise
INCONSISTENT; nothing within 3" = NO_DETECTION; Dec <= -30 = NO_PS1. A lookup that got no complete reply = PS1_PENDING.
Usage: python3 -I wbc18_ps1.py CACHE_DIR fetch K N | table
Control: 12 stars WBC14 passed and its 19 INCONSISTENT ones must get the same status; its 13 NO_DETECTION ones are listed.
"""
import math
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from wbc18_common import B262, EPOCH, HERE, RULER, VIZIER, WIN1, angsep, curl, move, num, read_csv, write_csv  # noqa: E402
from wbc18_get_gaia import control_sets  # noqa: E402


def stars():
    V = {r["source_id"]: r for f in ("WBC18_gaia_dr4.csv", "WBC18_gaia_dr4_controls.csv") for r in read_csv(HERE / f)}
    C = control_sets()
    ctrl = [t[0] for k in ("ps1_pass", "ps1_inconsistent", "ps1_no_detection") for t in C[k]]
    return [(s, V[s]) for s in [r["third_sid"] for r in read_csv(WIN1 / "win1_candidates_185.csv")] + ctrl], set(ctrl)


def fetch(cache, k, n):
    bad = 0
    for s, v in stars()[0][k::n]:
        f = cache / f"{s}.txt"
        if f.exists() or num(v["dec"]) <= -30:
            continue
        for a in range(6):
            o = curl(["-G", VIZIER, "--data-urlencode", "-source=II/389/ps1_dr2", "--data-urlencode", f"-c={v['ra']} {num(v['dec']):+.10f}",
                      "--data-urlencode", "-c.rs=3", "--data-urlencode", "-out=objID,RAJ2000,DEJ2000,Epoch,Nd"], 60)
            if "#Name: II/389/ps1_dr2" in o and "Error=" not in o:
                f.write_text(o)
                break
            time.sleep(4 * (a + 1))
        else:
            bad += 1
            print("NO ANSWER", s, flush=True)
        time.sleep(0.4)
    print("done;", bad, "without an answer")
    return bad


def classify(s, v, cache):
    dec, ra, pa, pd = (num(v[k]) for k in ("dec", "ra", "pmra", "pmdec"))
    r = dict(third_sid=s, dec=v["dec"])
    if dec <= -30:
        return dict(r, status="NO_PS1")
    f = cache / f"{s}.txt"
    if not f.exists():
        return dict(r, status="PS1_PENDING")
    best, on = None, False
    for line in f.read_text().split("\n"):
        if RULER.match(line):
            on = True
        elif on and line.strip() and not line.startswith("#"):
            c = [x.strip() for x in line.split("\t")]
            try:
                a, d, ep = float(c[1]), float(c[2]), 2000 + (float(c[3]) - 51544.5) / 365.25
            except (ValueError, IndexError):
                continue
            x, y = move(ra, dec, pa, pd, ep)
            h = (angsep(a, d, x, y) * 1000, angsep(a, d, ra, dec) * 1000, ep, c[4], math.hypot(pa, pd) * abs(ep - EPOCH))
            best = h if best is None or h[0] < best[0] else best
    if best is None:
        return dict(r, status="NO_DETECTION")
    ok = best[0] < 200 and (best[4] <= 300 or best[0] < best[1])
    return dict(r, status="CONSISTENT" if ok else "INCONSISTENT", ps1_epoch=f"{best[2]:.3f}", n_det=best[3], resid_pm_mas=f"{best[0]:.1f}",
                resid_zero_mas=f"{best[1]:.1f}", lever_mas=f"{best[4]:.1f}")


def main():
    cache, mode = Path(sys.argv[1]), sys.argv[2]
    cache.mkdir(parents=True, exist_ok=True)
    if mode == "fetch":
        return fetch(cache, int(sys.argv[3]), int(sys.argv[4]))
    S, ctrl = stars()
    R = {s: classify(s, v, cache) for s, v in S}
    old = {r["third_sid"]: r["status"] for r in read_csv(B262 / "WBC14_ps1.csv")}
    cols = ["third_sid", "dec", "status", "ps1_epoch", "n_det", "resid_pm_mas", "resid_zero_mas", "lever_mas"]
    write_csv(HERE / "WBC18_ps1.csv", [r for s, r in R.items() if s not in ctrl], cols)
    write_csv(HERE / "WBC18_ps1_control.csv", [dict(R[s], wbc14_status=old[s]) for s in sorted(ctrl)], cols + ["wbc14_status"])
    n = {}
    for s, r in R.items():
        if s not in ctrl:
            n[r["status"]] = n.get(r["status"], 0) + 1
    print("185 stars:", n)
    same = {k: [R[s]["status"] == k for s in ctrl if old[s] == k] for k in ("CONSISTENT", "INCONSISTENT")}
    ok = all(all(v) and len(v) >= 10 for v in same.values())
    print("PASS" if ok else "FAIL", "control: same status as WBC14 for", ", ".join(f"{sum(v)} of {len(v)} {k}" for k, v in same.items()))
    lost = [s for s in ctrl if old[s] == "NO_DETECTION"]
    print(f"NOTE WBC14 marked {len(lost)} stars NO_DETECTION; here {sum(R[s]['status'] == 'CONSISTENT' for s in lost)} of them are detected and CONSISTENT, "
          f"{sum(R[s]['status'] == 'INCONSISTENT' for s in lost)} INCONSISTENT, {sum(R[s]['status'] == 'NO_DETECTION' for s in lost)} not detected")
    return not ok


if __name__ == "__main__":
    sys.exit(main())
