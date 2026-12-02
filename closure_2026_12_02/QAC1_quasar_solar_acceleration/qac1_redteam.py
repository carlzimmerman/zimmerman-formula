"""QAC1 red-team variants on the DR4 glide (information only; written AFTER the DR4 fit was printed).

The frozen labels of qac1_dr4.out are not changed by anything here. These variants only ask whether the
measured g_R (2.67e-10 m/s^2, above both registered bands) is an artefact of a selection choice:
  V1 unreliable_astrometry sources kept (the frozen rule drops them)
  V2 5-parameter (31) only / 6-parameter (95) only
  V3 |b| > 30 deg (stellar contamination near the plane would add a reflex-motion pattern)
  V4 G < 20 only (bright, best measured)
  V5 sources also in the DR3 rehearsal selection (same source_id), fitted with DR4 proper motions
Baseline l_max = 3, the frozen clipping and weighting. kappa = 1/2 FITTED. Footings never pooled. Adopts nothing.
"""
import os, sys
import numpy as np
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import qac1_fit as Q
from astropy.table import Table
from astropy.coordinates import SkyCoord
import astropy.units as u


def raw(rel):
    t = Table.read(os.path.join(HERE, "data", f"{rel}_crf_pm.fits"))
    f = lambda n: np.ma.filled(np.ma.asarray(t[n]).astype(float), np.nan)
    d = {n: f(n) for n in ("ra", "dec", "pmra", "pmdec", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "phot_g_mean_mag")}
    d["source_id"] = np.asarray(t["source_id"]).astype(np.int64)
    if "unreliable_astrometry" in t.colnames:
        ua = np.ma.filled(np.ma.asarray(t["unreliable_astrometry"]), False).astype(str)
        d["unrel"] = np.isin(np.char.lower(ua), ["true", "1"])
        d["params"] = np.asarray(np.ma.filled(np.ma.asarray(t["astrometric_params"]), -1)).astype(int)
    ok = np.ones(len(t), bool)
    for n in ("pmra", "pmdec", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "ra", "dec"):
        ok &= np.isfinite(d[n])
    d["finite"] = ok
    return d


def run(tag, d, m):
    D = Q.Data(d["ra"][m], d["dec"][m], d["pmra"][m], d["pmdec"][m], d["pmra_error"][m], d["pmdec_error"][m],
               d["pmra_pmdec_corr"][m], d["phot_g_mean_mag"][m], lmax=3)
    c = Q.convert(Q.fit(D, 3))
    Q.show(f"{tag} (N {m.sum()})", c)
    return c


if __name__ == "__main__":
    Q.P("== QAC1 red team (information only, after the DR4 fit; labels unchanged) ==")
    d4 = raw("dr4")
    base = d4["finite"] & ~d4["unrel"]
    b = SkyCoord(ra=d4["ra"] * u.deg, dec=d4["dec"] * u.deg).galactic.b.deg
    Q.P(f"dr4 rows {len(base)}: finite {d4['finite'].sum()}, unreliable_astrometry true {d4['unrel'].sum()}, "
        f"params 31 {np.sum(d4['params'] == 31)}, 95 {np.sum(d4['params'] == 95)}")
    out = {}
    out["V0 frozen baseline"] = run("V0 frozen baseline", d4, base)
    out["V1 unreliable kept"] = run("V1 unreliable kept", d4, d4["finite"])
    out["V2a params 31"] = run("V2a params 31", d4, base & (d4["params"] == 31))
    out["V2b params 95"] = run("V2b params 95", d4, base & (d4["params"] == 95))
    out["V3 |b| > 30"] = run("V3 |b| > 30", d4, base & (np.abs(b) > 30))
    out["V4 G < 20"] = run("V4 G < 20", d4, base & (d4["phot_g_mean_mag"] < 20))
    d3 = raw("dr3")
    common = np.isin(d4["source_id"], d3["source_id"][d3["finite"]])
    out["V5 in DR3 selection"] = run("V5 in DR3 selection", d4, base & common)
    out["V6 not in DR3 selection"] = run("V6 not in DR3 selection", d4, base & ~common)
    Q.P("g_R by variant (e-10 m/s^2):")
    for k, c in out.items():
        Q.P(f"  {k:28s} {c['gR']*1e10:.3f} +- {c['s_gR']*1e10:.3f}   A {c['A']:.3f}")
