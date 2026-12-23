"""Step 12 (addendum A1): sample D. DESI redshifts on the strip that are not in the group catalogue, round the loneliest red hosts of A and B.
Dropped: anything within 3 arcsec of any catalogue galaxy, and second redshifts within 3 arcsec of each other. Speeds go to dv_strip.npz; none is printed.
Then: share of close ones measured, profile and chance floor of D from yes/no windows, as in step 5."""
from sample import *
from scipy.spatial import cKDTree
import time
P = Log("s12")
t0 = time.time()
q = np.load(os.path.join(REPO, "_external_data", "ldr3", "strip_zpix.npz"))
ra, de, z = q["ra"], q["de"], q["z"]
u = unit(ra, de)
D = np.load(os.path.join(CACHE, "desi.npz"))
box = np.array([ra.min(), ra.max(), de.min(), de.max()])
c = np.flatnonzero((D["ra"] > box[0] - .1) & (D["ra"] < box[1] + .1) & (D["de"] > box[2] - .1) & (D["de"] < box[3] + .1))
d, j = cKDTree(unit(D["ra"][c], D["de"][c])).query(u)
new = d > chord(3.)
P("strip redshifts", len(ra), "; within 3 arcsec of a catalogue galaxy", (~new).sum(), "; left", new.sum())
# of those that are in the catalogue: does the redshift agree with the measured one, and what do unmeasured ones say
g = ~new & (D["f0"][c[j]])
P("   same galaxy, both redshifts: agree within 0.001 in %.4f of %d" % (np.mean(np.abs(z[g] - D["z"][c[j[g]]]) < .001), g.sum()))
k = np.flatnonzero(new)
pp = cKDTree(u[k]).query_pairs(chord(3.), output_type="ndarray")
dbl = np.zeros(len(k), bool)
dbl[pp.max(1)] = True
P("second redshifts within 3 arcsec dropped", dbl.sum())
k = k[~dbl]
k = k[(z[k] > .02) & (z[k] < .2)]
h = raw("desi")[0]
H = np.flatnonzero((h["mx"] < -1.0) & (h["ra"] > box[0]) & (h["ra"] < box[1]) & (h["de"] > box[2]) & (h["de"] < box[3]) & (h["z"] < .16))
uh = unit(h["ra"][H], h["de"][H])
T = cKDTree(u[k])
L = T.query_ball_point(uh, 2*np.sin(1./h["da"][H]/2))
n = np.array([len(x) for x in L])
i = np.repeat(np.arange(len(H)), n)
j = np.concatenate([np.asarray(x, int) for x in L])
v = C*(z[k[j]] - h["z"][H[i]])/(1 + h["z"][H[i]])
r = ang(u[k[j]], uh[i])*h["da"][H[i]]*1e3
w = np.abs(v) < 8500
np.savez(os.path.join(CACHE, "nb_strip.npz"), I=H[i[w]], J=k[j[w]], R=r[w], win=np.abs(v[w]) < 2000, box=box)
np.savez(os.path.join(CACHE, "dv_strip.npz"), V=v[w])
# measured share by angle: unrelated new redshifts per area round all lone reds of the strip, over the wide mean
import s5_profile as s5
te = s5.TC["td"]
th = np.degrees(r/1e3/h["da"][H[i]])*3600
far = np.abs(v) > 3000
kk = np.flatnonzero(new)[~dbl]          # all redshifts, to z 0.6
L = cKDTree(u[kk]).query_ball_point(uh, chord(300.))
n = np.array([len(x) for x in L])
a = np.repeat(np.arange(len(H)), n)
b = np.concatenate([np.asarray(x, int) for x in L])
th = np.degrees(ang(u[kk[b]], uh[a]))*3600
v2 = C*np.abs(z[kk[b]] - h["z"][H[a]])/(1 + h["z"][H[a]])
y = np.histogram(th[v2 > 3000], te)[0]
s_ = y/(te[1:]**2 - te[:-1]**2)
cn = s_/s_[-3:].mean()
P("new redshifts, unrelated ones per area by angle over the wide mean:", np.round(cn, 3), "+-", np.round(cn/np.sqrt(y), 3))
s5.TC["tn"], s5.TC["cn"] = te, np.clip(cn, .1, 1.05)
from prof import fitbreak, WIDE
from core import cells
PF = dict(np.load(os.path.join(CACHE, "prof.npz")))
s = pick("D", limit="p90", window=False)
FE = s5.FE
y, e, a, b = s5.counts(s, FE)
sl = s5.powfit(y, e, FE)
P("D: companions per ring", np.round(y), "+-", np.round(e), "| projected slope %.2f +- %.2f" % sl[:2])
PF["one_D"] = np.array([sl[0] + 1])
wd = pick("D", limit="p90", window=False, rr=(30., 1000.))
y, e, a, b = s5.counts(wd, WIDE)
p, dp, c2 = fitbreak(y, e)
PF["D"] = np.array(p)
P("D: 3-D slopes %.2f +- %.2f inside, %.2f +- %.2f outside 200 kpc, chi2 %.1f" % (p[0], dp[0], p[1], dp[1], c2))
for t, (lo, hi) in enumerate(((10.3, 10.9), (10.9, 11.2), (11.2, 11.8))):
    y, e, _, _ = s5.counts(wd, WIDE, (wd["m"] >= lo) & (wd["m"] < hi))
    p, dp, c2 = fitbreak(y, e)
    PF["D%d" % t] = np.array(p)
V = np.abs(speeds(s))
near, far = V < 2000, (V > 3000) & (V < 8000)
c = cells(s["R"], s["m"], (10.9, 11.2))
f = .4*np.bincount(c[far], minlength=12)/np.maximum(np.bincount(c[near], minlength=12), 1)
s5.TC["floor_D"] = np.clip(f, .01, .95)
P("D: chance floor by ring and star mass", np.round(f.reshape(3, 4), 2).tolist(), "pairs", np.bincount(c[near], minlength=12).reshape(3, 4).tolist())
np.savez(os.path.join(CACHE, "profile.npz"), **s5.TC)
np.savez(os.path.join(CACHE, "prof.npz"), **PF)
s = pick("D", limit="p90")
P("D: lone hosts on the strip %d, with new companions %d, pairs %d; of the pairs, round hosts of A %d, of B %d; median z %.3f  (%.0f s)" % (len(s["hosts"]), len(np.unique(s["h"])), len(s["R"]), np.isfinite(s["vd"]).sum(), (~np.isfinite(s["vd"])).sum(), np.median(s["z"]), time.time() - t0))
P("   pairs by star mass 10.3 10.6 10.9 11.1 11.3 11.5 11.8:", np.histogram(s["m"], [10.3, 10.6, 10.9, 11.1, 11.3, 11.5, 11.8])[0].tolist())
