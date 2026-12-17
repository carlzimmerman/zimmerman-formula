#!/usr/bin/env python3
"""WBC10 imaging check (FROZEN_CRITERIA.md section 3): Pan-STARRS DR2 mean position (VizieR II/389,
CfA mirror) vs the DR4 position moved with the DR4 proper motion, for every target with Dec > -30.
Status: CONSISTENT (residual vs PM < 200 mas and, if the PM lever > 300 mas, smaller than the zero-motion
residual), INCONSISTENT, NO_DETECTION (nothing within 3"), FAILED (VizieR error), NO_PS1 (Dec <= -30).
DR4 positions/PMs are fetched fresh from ESA TAP (reference epoch 2017.5).
Usage: python3 WBC10_ps1.py targets.csv out.csv
"""
import io, math, subprocess, sys, time
import pandas as pd

VIZ = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
GAIA = "https://gea.esac.esa.int/tap-server/tap/sync"


def curl(args, timeout=90):
    return subprocess.run(["curl", "-s", "-m", str(timeout)] + args, capture_output=True, text=True).stdout


def dr4(ids):
    out = []
    for i in range(0, len(ids), 300):
        q = ("select source_id,ra,dec,pmra,pmdec,ref_epoch from gaiadr4.all_source_astrometry where source_id in ("
             + ",".join(str(x) for x in ids[i:i + 300]) + ")")
        for a in range(4):
            o = curl(["-X", "POST", GAIA, "--data-urlencode", "REQUEST=doQuery", "--data-urlencode", "LANG=ADQL",
                      "--data-urlencode", "FORMAT=csv", "--data-urlencode", "QUERY=" + q], 300)
            if o.startswith("source_id"):
                out.append(pd.read_csv(io.StringIO(o))); break
            time.sleep(5)
    return pd.concat(out)


def main():
    T = pd.read_csv(sys.argv[1]).drop_duplicates("third_sid")
    D = dr4(T.third_sid.astype("int64").tolist()).set_index("source_id")
    f = lambda a, d, a0, d0: math.hypot((a - a0) * math.cos(math.radians(d0)) * 3.6e6, (d - d0) * 3.6e6)  # noqa: E731
    rows = []
    for t in T.itertuples():
        c = D.loc[int(t.third_sid)]
        r = dict(third_sid=int(t.third_sid), dec=c.dec)
        if c.dec <= -30:
            r["status"] = "NO_PS1"; rows.append(r); continue
        o = ""
        for a in range(3):
            o = curl(["-G", VIZ, "--data-urlencode", "-source=II/389/ps1_dr2", "--data-urlencode", f"-c={c.ra} {c.dec:+}",
                      "--data-urlencode", "-c.rs=3", "--data-urlencode", "-out=objID,RAJ2000,DEJ2000,Epoch,Nd"])
            if "objID" in o or "#INFO" in o and "QUERY_STATUS" not in o:
                break
            time.sleep(4)
        L = [l.split("\t") for l in o.split("\n") if l and not l.startswith("#")]
        if not L or "objID" not in L[0][0]:
            r["status"] = "FAILED" if "#" not in o else "NO_DETECTION"; rows.append(r); print(r, flush=True); continue
        best = None
        for x in L[3:]:
            try:
                ra, de, mjd = float(x[1]), float(x[2]), float(x[3])
            except (ValueError, IndexError):
                continue
            ep = 2000 + (mjd - 51544.5) / 365.25; dt = ep - float(c.ref_epoch)
            rp = c.ra + c.pmra * dt / 3.6e6 / math.cos(math.radians(c.dec)); dp = c.dec + c.pmdec * dt / 3.6e6
            v = (f(ra, de, rp, dp), f(ra, de, c.ra, c.dec), ep, x[4].strip(), math.hypot(c.pmra, c.pmdec) * abs(dt))
            best = v if best is None or v[0] < best[0] else best
        if best is None:
            r["status"] = "NO_DETECTION"
        else:
            r.update(ps1_epoch=best[2], n_det=best[3], resid_pm_mas=best[0], resid_zero_mas=best[1], lever_mas=best[4])
            r["status"] = "CONSISTENT" if best[0] < 200 and (best[4] <= 300 or best[0] < best[1]) else "INCONSISTENT"
        rows.append(r); print(r, flush=True); time.sleep(0.5)
    pd.DataFrame(rows).to_csv(sys.argv[2], index=False)


if __name__ == "__main__":
    main()
