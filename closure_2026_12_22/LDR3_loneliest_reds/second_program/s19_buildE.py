"""Step 19 (final look): sample E, and D again when star masses are raised with redshift. No speed is printed; speeds go to dv_E.npz.
E: DESI redshifts (z 0.012 to 0.175, whole sky) that are not in the group catalogue, round the loneliest red hosts of A and B off D's strip.
Dropped, as for D: anything within 3 arcsec of a catalogue galaxy, second redshifts within 3 arcsec of each other.
Then, from yes/no windows only: share of close ones measured, number profile, chance floor. Windows that leave the file's redshift range are made up by their width (farweight).
usage: s19_buildE.py E | D        LDR3_TEST=1: D's own data cut in redshift as E's are, to test this program"""
from sample import *
from scipy.spatial import cKDTree
import glob, time
nm = sys.argv[1]
TEST = bool(os.environ.get("LDR3_TEST"))
P = Log("s19_%s%s%s" % (nm, "_test" if TEST else "", "_dr" + DR if DR else ""))
t0 = time.time()
PRG = dict(bright=0, dark=1, backup=2, other=3)
raw_ = os.path.join(REPO, "_external_data", "ldr3_zpix_2026_12_22")
if nm == "D" or TEST:
    q = np.load(os.path.join(REPO, "_external_data", "ldr3", "strip_zpix.npz"))
    ra, de, z = q["ra"], q["de"], q["z"]
    pg = np.zeros(len(z), int)
    if TEST:
        k = (z > ZLIM[0]) & (z < ZLIM[1])
        ra, de, z, pg = ra[k], de[k], z[k], pg[k]
else:
    assert os.path.exists(os.path.join(raw_, "COMPLETE.txt")), "the file is not complete"
    f0 = os.path.join(CACHE, "zpixE.npz")
    if not os.path.exists(f0):
        L, T_ = [], []
        for f in sorted(glob.glob(os.path.join(raw_, "raw", "*.csv"))):
            x = np.genfromtxt(f, delimiter=",", skip_header=1, dtype=[("t", "i8"), ("ra", "f8"), ("de", "f8"), ("z", "f8"), ("p", "U8")])
            x = np.atleast_1d(x)
            L.append(np.c_[x["ra"], x["de"], x["z"], [PRG.get(y, 3) for y in x["p"]]])
            T_.append(x["t"])
        L, T_ = np.concatenate(L), np.concatenate(T_)
        np.savez(f0, x=L[:, :3], p=L[:, 3].astype("i1"), t=T_)
    q = np.load(f0)
    ra, de, z = q["x"].T
    pg = q["p"].astype(int)
    P("rows %d, different targets %d, z %.4f to %.4f, by program" % (len(ra), len(np.unique(q["t"])), z.min(), z.max()), dict(zip(PRG, np.bincount(pg, minlength=4).tolist())))
u = unit(ra, de)
D = np.load(os.path.join(CACHE, "desi.npz"))
d, j = cKDTree(unit(D["ra"], D["de"])).query(u)
new = d > chord(3.)
P("within 3 arcsec of a catalogue galaxy", (~new).sum(), "; left", new.sum())
g = ~new & D["f0"][j]
P("   same galaxy, both redshifts: agree within 0.001 in %.4f of %d" % (np.mean(np.abs(z[g] - D["z"][j[g]]) < .001), g.sum()))
g = ~new & (D["ra"][j] > 0) & D["meas"][j] & ~D["f0"][j]
P("   the same for catalogue redshifts taken from elsewhere: %.4f of %d" % (np.mean(np.abs(z[g] - D["z"][j[g]]) < .001), g.sum()))
k = np.flatnonzero(new)
pp = cKDTree(u[k]).query_pairs(chord(3.), output_type="ndarray")
dbl = np.zeros(len(k), bool)
dbl[pp.max(1)] = True
k = k[~dbl]
P("second redshifts within 3 arcsec dropped", dbl.sum(), "; left", len(k))
# nearest catalogue galaxy with a redshift within 200 km/s: is a new redshift a piece of a bigger galaxy? (used only by a row of the attack)
h = raw("desi")[0]
kk = k
k = k[(z[k] > .012) & (z[k] < .2)]
reg = region(nm, h["ra"], h["de"])
H = np.flatnonzero((h["mx"] < -1.0) & reg & (h["z"] < .16))
uh = unit(h["ra"][H], h["de"][H])
T = cKDTree(u[k])
L = T.query_ball_point(uh, 2*np.sin(1./h["da"][H]/2))
n = np.array([len(x) for x in L])
i = np.repeat(np.arange(len(H)), n)
j = np.concatenate([np.asarray(x, int) for x in L])
v = C*(z[k[j]] - h["z"][H[i]])/(1 + h["z"][H[i]])
r = ang(u[k[j]], uh[i])*h["da"][H[i]]*1e3
w = np.abs(v) < 8500
sv = "strip" if nm == "D" else nm
np.savez(os.path.join(CACHE, "nb_%s.npz" % fsv(sv)), I=H[i[w]], J=k[j[w]], R=r[w], win=np.abs(v[w]) < 2000, ra=ra[k[j[w]]], de=de[k[j[w]]], pg=pg[k[j[w]]], **(dict(box=np.load(os.path.join(CACHE, "nb_strip.npz"))["box"]) if nm == "D" else {}))
np.savez(os.path.join(CACHE, "dv_%s.npz" % fsv(sv)), V=v[w])
P("   neighbours kept", w.sum(), "%.0f s" % (time.time() - t0))
if DR:
    s = pick(nm, limit="p90")
    P("%s with star masses raised with redshift (%s): lone hosts %d, with new companions %d, pairs %d" % (nm, DR, len(s["hosts"]), len(np.unique(s["h"])), len(s["R"])))
    sys.exit()
assert nm == "E"
# measured share by angle: unrelated new redshifts per area round lone reds, over the wide mean
import s5_profile as s5
te = s5.TC["td"]
L = cKDTree(u[kk]).query_ball_point(uh, chord(300.))
n = np.array([len(x) for x in L])
a = np.repeat(np.arange(len(H)), n)
b = np.concatenate([np.asarray(x, int) for x in L])
th = np.degrees(ang(u[kk[b]], uh[a]))*3600
v2 = C*np.abs(z[kk[b]] - h["z"][H[a]])/(1 + h["z"][H[a]])
y = np.histogram(th[v2 > 3000], te)[0]
s_ = y/(te[1:]**2 - te[:-1]**2)
cn = s_/s_[-3:].mean()
P("new redshifts, unrelated ones per area by angle over the wide mean:", np.round(cn, 3), "+-", np.round(cn/np.sqrt(np.maximum(y, 1)), 3))
s5.TC["tE"], s5.TC["cE"] = te, np.clip(cn, .1, 1.05)
from prof import fitbreak, WIDE
from core import cells
PF = dict(np.load(os.path.join(CACHE, "prof.npz")))
s = pick("E", limit="p90", window=False)
FE = s5.FE
y, e, a, b = s5.counts(s, FE)
sl = s5.powfit(y, e, FE)
P("E: companions per ring", np.round(y), "+-", np.round(e), "| projected slope %.2f +- %.2f" % sl[:2])
PF["one_E"] = np.array([sl[0] + 1])
wd = pick("E", limit="p90", window=False, rr=(30., 1000.))
y, e, a, b = s5.counts(wd, WIDE)
p, dp, c2 = fitbreak(y, e)
PF["E"] = np.array(p)
P("E: 3-D slopes %.2f +- %.2f inside, %.2f +- %.2f outside 200 kpc, chi2 %.1f" % (p[0], dp[0], p[1], dp[1], c2))
for t, (lo, hi) in enumerate(((10.3, 10.9), (10.9, 11.2), (11.2, 11.8))):
    y, e, _, _ = s5.counts(wd, WIDE, (wd["m"] >= lo) & (wd["m"] < hi))
    p, dp, c2 = fitbreak(y, e)
    PF["E%d" % t] = np.array(p)
    P("     star mass %.1f-%.1f: %.2f +- %.2f, %.2f +- %.2f" % (lo, hi, p[0], dp[0], p[1], dp[1]))
V = np.abs(speeds(s))
near, far = V < 2000, (V > 3000) & (V < 8000)
c = cells(s["R"], s["m"], (10.9, 11.2))
f = .4*np.bincount(c[far], s["fw"][far], minlength=12)/np.maximum(np.bincount(c[near], minlength=12), 1)
s5.TC["floor_E"] = np.clip(f, .01, .95)
P("E: chance floor by ring and star mass", np.round(f.reshape(3, 4), 2).tolist(), "pairs", np.bincount(c[near], minlength=12).reshape(3, 4).tolist())
np.savez(os.path.join(CACHE, "profile.npz"), **s5.TC)
np.savez(os.path.join(CACHE, "prof.npz"), **PF)
s = pick("E", limit="p90")
P("E: lone hosts %d, with new companions %d, pairs %d; of the pairs, round hosts of A %d, of B %d; median z %.3f; by program (bright dark backup other)" % (len(s["hosts"]), len(np.unique(s["h"])), len(s["R"]), np.isfinite(s["vd"]).sum(), (~np.isfinite(s["vd"])).sum(), np.median(s["z"])), np.bincount(np.load(os.path.join(CACHE, "nb_E.npz"))["pg"][s["k"]], minlength=4).tolist(), "(%.0f s)" % (time.time() - t0))
P("   pairs by star mass 10.3 10.6 10.9 11.1 11.3 11.5 11.8:", np.histogram(s["m"], [10.3, 10.6, 10.9, 11.1, 11.3, 11.5, 11.8])[0].tolist())
o = np.load(os.path.join(CACHE, "nb_E.npz"))
q = np.load(os.path.join(CACHE, "nb_strip.npz"))
if not TEST:
    x = np.load(os.path.join(REPO, "_external_data", "ldr3", "strip_zpix.npz"))
    sd = pick("D", limit="p90")
    dd = cKDTree(unit(x["ra"], x["de"])[q["J"][sd["k"]]]).query(unit(o["ra"], o["de"])[s["k"]])[0]
    P("   companions of E that are companions of D too: %d; hosts in both: %d" % ((dd < chord(1.)).sum(), len(np.intersect1d(s["h"], sd["h"]))))
