#!/usr/bin/env python3
"""WBC6 epoch / imaging check (FROZEN_CRITERIA.md section 3) and novelty-target table.

For each target C: fresh DR4 astrometry (ESA TAP), DR3 and DR2 positions of the same star, and an
external survey position: Pan-STARRS DR2 mean object (VizieR II/389) for Dec > -30, else Legacy Surveys DR10
tractor (NOIRLab Data Lab TAP). Residuals are against the DR4 position propagated with the DR4
proper motion, and against zero motion. Writes the epoch table and the targets CSV for WBC5_novelty.py.

Usage: python3 WBC6_epoch.py --out-dir DIR
"""
import argparse
import io
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

GAIA = "https://gea.esac.esa.int/tap-server/tap/sync"
DATALAB = "https://datalab.noirlab.edu/tap/sync"
VIZ = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"  # PS1 DR2 mean objects, VizieR II/389 (MAST API returned HTTP 500)
T = [("w2_c10_994", 6798197072173560320), ("w2_c02_89", 1363126412484710656), ("w3_ch03_346", 1683531286297878528),
     ("w3_ch09_80", 5641219336032982144), ("w3_ch09_567", 5929389823190005504), ("w3_ch09_973", 6175059719104616064)]
REPO = Path(__file__).resolve().parents[2]


def curl(args, timeout=120):
    return subprocess.run(["curl", "-s", "-m", str(timeout)] + args, capture_output=True, text=True).stdout


def adql(url, q, tries=3):
    for a in range(tries):
        out = curl(["-X", "POST", url, "--data-urlencode", "REQUEST=doQuery", "--data-urlencode", "LANG=ADQL",
                    "--data-urlencode", "FORMAT=csv", "--data-urlencode", "QUERY=" + q])
        s = out.lstrip()
        if s and not s.startswith("<") and not s.startswith("{") and "\n" in s and not s.lower().startswith(("internal server error", "error")):
            return pd.read_csv(io.StringIO(out))
        time.sleep(3 + 3 * a)
    return None


def prop(ra, dec, pmra, pmdec, dt):
    """DR4 position moved by dt years (small-angle; pmra includes cos dec)."""
    return ra + pmra * dt / 3.6e6 / np.cos(np.radians(dec)), dec + pmdec * dt / 3.6e6


def resid(ra, dec, ra0, dec0):
    return (ra - ra0) * np.cos(np.radians(dec0)) * 3.6e6, (dec - dec0) * 3.6e6  # mas


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--out-dir", required=True)
    a = ap.parse_args(); out = Path(a.out_dir); out.mkdir(parents=True, exist_ok=True)
    w2 = pd.read_csv(REPO / "closure_2026_12_16/WBC2_wave7A_companion_sweep/WBC2_new8.csv")
    w3 = pd.read_csv(REPO / "closure_2026_12_16/WBC3_chae_companion_sweep/WBC3_chae_new4.csv")
    host = pd.concat([w2[["third_sid", "sid_A", "sid_B"]], w3[["third_sid", "sid_A", "sid_B"]]])
    rows, targ = [], []
    for label, sid in T:
        h = host[host.third_sid == sid].iloc[0]
        ids = f"{sid},{int(h.sid_A)},{int(h.sid_B)}"
        D = adql(GAIA, "select source_id,ra,dec,parallax,parallax_error,pmra,pmdec,pmra_error,pmdec_error,ref_epoch,"
                       f"ruwe,ipd_frac_multi_peak from gaiadr4.all_source_astrometry where source_id in ({ids})")
        if D is None:
            rows.append(dict(label=label, source="Gaia DR4", status="FAILED")); continue
        c = D[D.source_id == sid].iloc[0]
        A = D[D.source_id == h.sid_A].iloc[0]; B = D[D.source_id == h.sid_B].iloc[0]
        ep0 = float(c.ref_epoch)
        targ.append(dict(label=label, sid_C=sid, ra=c.ra, dec=c.dec, pmra=c.pmra, pmdec=c.pmdec, sid_A=int(h.sid_A),
                         sid_B=int(h.sid_B), ra_A=A.ra, dec_A=A.dec, ra_B=B.ra, dec_B=B.dec))
        rows.append(dict(label=label, source="Gaia DR4 all_source_astrometry", epoch=ep0, ra=c.ra, dec=c.dec,
                         status="REF", note=f"plx {c.parallax:.3f}+-{c.parallax_error:.3f}; "
                         f"pm ({c.pmra:.2f}, {c.pmdec:.2f}) mas/yr; ruwe {c.ruwe:.3f}; ipd {c.ipd_frac_multi_peak}"))
        mu = np.hypot(c.pmra, c.pmdec)

        def add(src, ep, ra, dec, note, independent):
            r1 = resid(ra, dec, *prop(c.ra, c.dec, c.pmra, c.pmdec, ep - ep0))
            r0 = resid(ra, dec, c.ra, c.dec)
            dpm, dz = float(np.hypot(*r1)), float(np.hypot(*r0))
            lever = mu * abs(ep0 - ep)
            if not independent:
                st = "NOT_INDEPENDENT"
            elif dpm < 200 and (lever <= 300 or dpm < dz):
                st = "CONSISTENT"
            else:
                st = "INCONSISTENT"
            rows.append(dict(label=label, source=src, epoch=ep, ra=ra, dec=dec, resid_pm_mas=dpm, resid_zero_pm_mas=dz,
                             pm_lever_mas=lever, status=st, note=note))

        n3 = adql(GAIA, f"select dr3_source_id from gaiadr4.dr3_neighbourhood where source_id={sid} order by angular_distance")
        if n3 is not None and len(n3):
            d3 = int(n3.dr3_source_id.iloc[0])
            g3 = adql(GAIA, f"select ra,dec,pmra,phot_g_mean_mag from gaiadr3.gaia_source where source_id={d3}")
            if g3 is not None and len(g3):
                add("Gaia DR3 gaia_source", 2016.0, g3.ra[0], g3.dec[0], f"dr3 id {d3}; 5p" if np.isfinite(g3.pmra[0]) else f"dr3 id {d3}; 2p", False)
            n2 = adql(GAIA, f"select dr2_source_id from gaiadr3.dr2_neighbourhood where dr3_source_id={d3} order by angular_distance")
            if n2 is not None and len(n2):
                d2 = int(n2.dr2_source_id.iloc[0])
                g2 = adql(GAIA, f"select ra,dec,pmra from gaiadr2.gaia_source where source_id={d2}")
                if g2 is not None and len(g2):
                    add("Gaia DR2 gaia_source", 2015.5, g2.ra[0], g2.dec[0], f"dr2 id {d2}", False)
        if c.dec > -30:
            q = curl(["-G", VIZ, "--data-urlencode", "-source=II/389/ps1_dr2", "--data-urlencode", f"-c={c.ra} {c.dec:+}",
                      "--data-urlencode", "-c.rs=3", "--data-urlencode", "-out=objID,RAJ2000,DEJ2000,Epoch,Nd,rmag,imag,zmag,ymag"])
            lines = [l for l in q.split("\n") if l and not l.startswith("#")]
            if len(lines) < 2 or "objID" not in lines[0]:
                rows.append(dict(label=label, source="Pan-STARRS DR2", status="FAILED", note=q[:120])); continue
            hdr = lines[0].split("\t"); data = [l.split("\t") for l in lines[3:] if len(l.split("\t")) == len(hdr)]
            if not data:
                rows.append(dict(label=label, source="Pan-STARRS DR2", status="NO_DETECTION")); continue
            P = pd.DataFrame(data, columns=[h.strip() for h in hdr])
            for k in ("RAJ2000", "DEJ2000", "Epoch"):
                P[k] = P[k].astype(float)
            P["ep"] = 2000.0 + (P.Epoch - 51544.5) / 365.25
            P["d"] = [np.hypot(*resid(r.RAJ2000, r.DEJ2000, *prop(c.ra, c.dec, c.pmra, c.pmdec, r.ep - ep0))) for r in P.itertuples()]
            p = P.sort_values("d").iloc[0]
            if p.d > 1000:
                rows.append(dict(label=label, source="Pan-STARRS DR2", status="NO_DETECTION", note=f"nearest {p.d:.0f} mas")); continue
            add("Pan-STARRS DR2 mean (VizieR II/389)", float(p.ep), p.RAJ2000, p.DEJ2000,
                f"objID {p.objID.strip()}; Nd {p.Nd.strip()}; r {p.rmag.strip()} i {p.imag.strip()} z {p.zmag.strip()} y {p.ymag.strip()}", True)
        else:
            L = adql(DATALAB, "select ls_id,ra,dec,ref_epoch,ref_cat,ref_id,type,mag_r,mag_z,nobs_r,nobs_z from ls_dr10.tractor "
                              f"where dec between {c.dec - 0.001} and {c.dec + 0.001} and ra between {c.ra - 0.001 / np.cos(np.radians(c.dec))} and {c.ra + 0.001 / np.cos(np.radians(c.dec))}")
            if L is None:
                rows.append(dict(label=label, source="Legacy Surveys DR10", status="FAILED")); continue
            if not len(L):
                n = adql(DATALAB, "select count(*) as n from ls_dr10.tractor where dec between "
                         f"{c.dec - 0.02} and {c.dec + 0.02} and ra between {c.ra - 0.02 / np.cos(np.radians(c.dec))} and {c.ra + 0.02 / np.cos(np.radians(c.dec))}")
                st = "NO_COVERAGE" if n is not None and int(n.n[0]) == 0 else "NO_DETECTION"
                rows.append(dict(label=label, source="Legacy Surveys DR10", status=st, note="no tractor source within 0.02 deg" if st == "NO_COVERAGE" else "")); continue
            L["d"] = [np.hypot(*resid(r.ra, r.dec, c.ra, c.dec)) for r in L.itertuples()]
            l_ = L.sort_values("d").iloc[0]
            ref = str(l_.ref_cat).strip()
            gaia_fixed = ref.upper().startswith("G")  # Gaia-matched: astrometry taken from Gaia, not independent
            ep = float(l_.ref_epoch) if float(l_.ref_epoch) > 0 else 2017.0
            add("Legacy Surveys DR10 tractor", ep, l_.ra, l_.dec,
                f"ls_id {l_.ls_id}; type {l_.type}; ref_cat {ref or '-'}; mag_r {l_.mag_r}; mag_z {l_.mag_z}", not gaia_fixed)
    E = pd.DataFrame(rows); E.to_csv(out / "WBC6_epoch_imaging.csv", index=False)
    pd.DataFrame(targ).to_csv(out / "WBC6_novelty_targets.csv", index=False)
    print(E.drop(columns=[c for c in ("ra", "dec") if c in E]).to_string(index=False))


if __name__ == "__main__":
    sys.exit(main())
