"""WCP1: where to cut the full WALLABY maps. HIPASS galaxies in the public tiles that have both halves (WLR1), off the Milky Way, not in the pilot. No speed is set beside a mass here.
python3 -B wcp1_targets.py. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED."""
import os, csv, numpy as np, astropy.units as u
from astropy.coordinates import SkyCoord
H = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(H, "..", ".."); L = np.load(os.path.join(R, "_external_data", "wlr1", "sel.npz")); T = [t for t in csv.DictReader(open(os.path.join(R, "closure_2026_12_26", "WLR1_wallaby_release_count", "tiles.csv"))) if t["halves"] == "AB"]
k = np.where(L["inn"] & ~L["pil"] & (L["bg"] > 18))[0]; c = SkyCoord(L["ra"][k], L["dec"][k], unit="deg"); tc = SkyCoord([float(t["ra"]) for t in T], [float(t["dec"]) for t in T], unit="deg"); rows = []; mb = 0
for i, a in zip(k, c):
    lon, lat = a.spherical_offsets_to(tc); q = np.where((abs(lon.deg) < 2.2) & (abs(lat.deg) < 2.2))[0]; j = q[np.argmin(a.separation(tc[q]).deg)] if len(q) else np.argmin(a.separation(tc).deg); w = float(L["w"][i]); w = w if w > 0 else 300.; half = w / 2 + 200; n = int(2 * half / 3.95)          # km/s to 18.5 kHz channels
    mb += 100 * 100 * n * 4 * 2 / 1e6; rows.append([str(L["name"][i]), "%.4f" % L["ra"][i], "%.4f" % L["dec"][i], int(L["v"][i]), T[j]["tile"], T[j]["quality"], T[j]["sb"], n])
csv.writer(open(os.path.join(H, "wcp1_targets.csv"), "w")).writerows([["hipass", "ra", "dec", "v_sun", "tile", "quality", "sb", "channels"]] + rows)
print("targets %d in %d tiles, %d of them in tiles marked GOOD; cut-outs of 10 x 10 arcmin, both halves: about %.1f GB in all, %.0f MB each" % (len(rows), len({r[4] for r in rows}), sum(r[5] == "GOOD" for r in rows), mb / 1e3, mb / len(rows)))
