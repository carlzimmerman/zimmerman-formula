"""TIDN: clusters are drawn out along the disc. How much of that must show when the same shapes are measured from the grid of right ascension and declination, or from the ecliptic? A pattern along the disc, seen from another frame's axis, keeps the share <cos 2D>, D the angle between the two axes at each cluster. Of the real shapes only the stored Q is used.
python3 -B -W ignore tidn_frames.py -> tidn_frames.out"""
import os, sys, numpy as np; H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(H, "..", "TID2_the_shape_of_star_clusters")); from tid2_lib import *
import astropy.units as u; from astropy.coordinates import SkyCoord
c, m = clusters(); O = np.load(os.path.join(BIG2, "real_shapes.npz"))["all"]; k = ~c.seen664.values & np.isfinite(O[:, 0]); v = 1.2 / 2 / c.n.values; OUT = []
g = SkyCoord(c.l.values * u.deg, c.b.values * u.deg, frame="galactic"); e = SkyCoord((c.l.values + 1e-3 / np.cos(np.radians(c.b.values))) * u.deg, c.b.values * u.deg, frame="galactic")        # a tiny step along l
for nm, fr in (("right ascension and declination", "icrs"), ("ecliptic", "barycentrictrueecliptic")):
    a = g.transform_to(fr).position_angle(e.transform_to(fr)).rad - np.pi / 2; C = np.cos(2 * a)        # angle of the l direction from the other frame's east, turned by the same hand for all
    one, w = mean(O[k, 0], v[k])[0][0], mean(C[k], v[k])[0][0]; OUT.append("%s: mean of cos 2D over the clusters %+.3f; a shape of %.4f along the disc in every cluster leaves %+.4f from that axis" % (nm, w, one, one * w))
print("\n".join(OUT)); open(os.path.join(H, "tidn_frames.out"), "w").write("\n".join(OUT) + "\n")
