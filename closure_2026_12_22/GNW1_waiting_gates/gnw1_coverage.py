"""GNW1: how many of G13a's 109 heavy eRASS1 clusters lie on DECADE's public shear sky? Counts only; reads no shear.
python3 -B gnw1_coverage.py          positions: X7's 326 clusters; sky map: SUP1's DECADE counts per HEALPix cell (NSIDE 64, nested)."""
import os, io, urllib.parse, urllib.request
import numpy as np, healpy as hp
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")
d = np.load(os.path.join(R, "rebuild_2026_10_22/X7_cluster_core_significance/x7_measure_percluster.npz"), allow_pickle=True)
ra, de, z, mg = [np.array(d[k], float) for k in ("ra", "dec", "z", "Mgas500")]
h = np.zeros(len(ra), bool); h[np.argsort(mg)[-109:]] = True; N = de > -10
m = np.genfromtxt(os.path.join(R, "_external_data/sup1/map.csv"), delimiter=",", skip_header=1).astype(int)
A = np.zeros(12 * 64**2); A[m[:, 0]] = m[:, 1]                       # thousands of selected shapes per cell
def on(nest): return A[hp.ang2pix(64, ra, de, nest=nest, lonlat=True)] > 4
c = on(True)
print(f"clusters {len(ra)}, heavy {h.sum()}: KiDS-North {(h & N).sum()}, KiDS-South {(h & ~N).sum()}")
print(f"heavy on DECADE sky: north {(h & N & c).sum()}, south {(h & ~N & c).sum()}")
zz = np.linspace(0, .6, 6001); E = 1 / np.sqrt(.3 * (1 + zz)**3 + .7)
D = np.concatenate([[0], np.cumsum((E[1:] + E[:-1]) / 2 * np.diff(zz))]) * 299792.458 / 70
th = np.degrees(3.5 * (1 + z) / np.interp(z, zz, D)); s = h & c
n = A[hp.ang2pix(64, ra, de, nest=True, lonlat=True)] * 1000 / hp.nside2pixarea(64, degrees=True)
print(f"shapes within 3.5 Mpc of those: about {(np.pi * th**2 * n)[s].sum():.0f}; median {np.median(n[s]) / 3600:.1f} per square arcminute")
def live(i):
    p = int(hp.ang2pix(64, ra[i], de[i], nest=True, lonlat=True))
    q = f"SELECT COUNT(*) AS n FROM delve_dr3.decade_shear WHERE nest4096 BETWEEN {p * 4096} AND {p * 4096 + 4095} AND mcal_sel_noshear>0 AND mcal_flags=0 AND flags_footprint=1 AND flags_foreground=0"
    u = "https://datalab.noirlab.edu/query/query?" + urllib.parse.urlencode(dict(sql=q, ofmt="csv", **{"async": "False"}))
    t = urllib.request.urlopen(urllib.request.Request(u, headers={"X-DL-AuthToken": "anonymous.0.0.anon_access"}), timeout=110).read().decode()
    return int(t.split()[-1]), int(A[p] * 1000)
k = [np.flatnonzero(h & N & c)[0], np.flatnonzero(h & N & c)[-1], np.flatnonzero(h & ~N)[0]]
for i, w in zip(k, ("north", "north", "south")):
    try: a, b = live(i); print(f"live count, {w} cluster's cell: {a} (map {b}) {'OK' if abs(a - b) <= 1000 else 'DIFFERS'}")
    except Exception as e: print("live count failed:", type(e).__name__, str(e)[:80])
print(f"SABOTAGE map read in the wrong cell order: {(h & N & on(False)).sum()} of {(h & N).sum()} (must differ from the count above)")
