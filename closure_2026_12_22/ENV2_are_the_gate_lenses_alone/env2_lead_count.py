"""ENV2, own count by the lead, written without the two programs' code: how many lenses of the gate's own list have a forbidden neighbour, for the frozen tube and for tighter ones; and the same in the simulation with true distances. Reads no shear. Information only.
MASKED=1 MASS=MASS_BEST python3 -B env2_lead_count.py REPOSITORY -> env2_lead_count.out; needs numpy, scipy, astropy and the data on disk."""
import glob, os, sys, time
import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree
t0 = time.time(); R = os.path.abspath(sys.argv[1]); X = os.path.join(R, "_external_data"); C = 299792.458; D = np.pi / 180
zz = np.linspace(0, 1, 5001); e = 1 / np.sqrt(.3 * (1 + zz) ** 3 + .7); cc = np.r_[0, np.cumsum(.5 * (e[1:] + e[:-1]) * np.diff(zz))] * C / 70; chi = lambda z: np.interp(z, zz, cc)
uv = lambda a, d: np.c_[np.cos(d * D) * np.cos(a * D), np.cos(d * D) * np.sin(a * D), np.sin(d * D)]
z = np.concatenate([np.genfromtxt(f, delimiter=",", skip_header=1, usecols=(1, 2, 3)) for f in sorted(glob.glob(os.path.join(X, "sls4_desi_dr1_kidsn_2026_11_20", "*.csv")))]); z = z[(z[:, 2] > .001) & (z[:, 2] < .6)]
a = fits.open(os.path.join(X, "lam1_kids_bright_2026_11_03", "KiDS_DR4_brightsample.fits"))[1].data; b = fits.open(os.path.join(X, "lam1_kids_bright_2026_11_03", "KiDS_DR4_brightsample_LePhare.fits"))[1].data
assert np.array_equal(a["ID"], b["ID"]); q = ((a["masked"] == 0) | (os.environ.get("MASKED") == "1")) & (np.abs(a["DECJ2000"]) < 8) & (b[os.environ.get("MASS", "MASS_MED")] > 7) & (a["zphot_ANNz2"] > .01)
ra, de, zp, m = (np.array(v[q], float) for v in (a["RAJ2000"], a["DECJ2000"], a["zphot_ANNz2"], b[os.environ.get("MASS", "MASS_MED")]))
T = cKDTree(uv(z[:, 0], z[:, 1])); d, j = T.query(uv(ra, de), distance_upper_bound=1 / 3600 * D); g = np.isfinite(d); zs = z[j[g], 2]; ra, de, zp, m = ra[g], de[g], zp[g], m[g]
m = m + 2 * np.log10(chi(zs) * (1 + zs) / (chi(zp) * (1 + zp)))                                   # same light, real distance
L = np.load(os.path.join(R, "real_research/data/lensing_rar/lr_lenses.npz")); n = np.abs(L["dec"]) < 8; dl, il = cKDTree(uv(ra, de)).query(uv(L["ra"][n], L["dec"][n]), distance_upper_bound=.3 / 3600 * D); ok = np.isfinite(dl)
lens = np.unique(il[ok]); lens = lens[(zs[lens] > .05) & (zs[lens] < .5)]; print(f"galaxies with a real redshift {len(zs):,}; gate lenses in the north {n.sum():,}, with one {len(lens):,}")
rng = np.random.default_rng(1); al = np.where((zs > .05) & (zs < .5) & (m > 8.5) & (m < 11))[0]; ctl = rng.choice(al, 40000, replace=False)
U = uv(ra, de); K = cKDTree(U)
def nearest(i, zi):                                                                                # for each galaxy: neighbours above a tenth (and above its own mass) in tubes
    o = {}; ang = 3 / (chi(zi) / (1 + zi)); cuts = {"3 Mpc, 500 km/s": (3, 500, -1), "3 Mpc, 200 km/s": (3, 200, -1), "1 Mpc, 500 km/s": (1, 500, -1), "0.5 Mpc, 500 km/s": (.5, 500, -1), "3 Mpc, 500 km/s, heavier than the lens": (3, 500, 0), "1 Mpc, 500 km/s, heavier than the lens": (1, 500, 0)}
    for k in cuts: o[k] = np.zeros(len(i), bool)
    for s in range(0, len(i), 4000):
        ii = i[s:s + 4000]; P = K.query_ball_point(U[ii], ang[s:s + 4000]); c = np.array([len(p) for p in P]); r = np.repeat(np.arange(len(ii)), c) + s; jj = np.concatenate([np.array(p, int) for p in P]); q = jj != i[r]; r, jj = r[q], jj[q]
        dv = C * np.abs(zs[jj] - zi[r]) / (1 + zi[r]); k = dv < 500; r, jj, dv = r[k], jj[k], dv[k]; rp = np.sqrt(((U[jj] - U[i[r]]) ** 2).sum(1)) * chi(zi[r]) / (1 + zi[r]); dm = m[jj] - m[i[r]]
        for nm, (R_, V_, M_) in cuts.items(): o[nm][r[(rp < R_) & (dv < V_) & (dm > M_)]] = True
    return o
oL, oC = nearest(lens, zs[lens]), nearest(ctl, zs[ctl]); shift = lens.copy(); zf = zs[rng.permutation(lens)]; oS = nearest(lens, zf)   # last: same places and masses, redshift of another lens
print(f"{'share with a neighbour above a tenth of the mass':44s} gate lenses | any galaxy | same place, other lens's redshift")
for k in oL: print(f"  {k:42s} {oL[k].mean():.3f}       | {oC[k].mean():.3f}      | {oS[k].mean():.3f}")
G = np.load(os.path.join(R, "closure_2026_12_21/NWT_new_ways_to_a_theory/NWT31R_blind_review/cache/um_gal.npz"))["G"].astype(float); x = np.mod(G[:, :3], 250.) * (1 - 1e-12); ms = G[:, 6]; h = .7; a_ = .842842; f = h / a_
S = rng.choice(np.where((ms > 10) & (ms < 11))[0], 6000, replace=False); W = cKDTree(x, boxsize=250.); al1 = np.array([(ms[p] > ms[i] - 1).sum() > 1 for i, p in zip(S, W.query_ball_point(x[S], 3 * f))])
print(f"simulation, all galaxies 10 to 11 (log star mass, down to the box's limit {ms.min():.1f}), true distances: a neighbour above a tenth inside a 3 Mpc sphere {al1.mean():.3f}"); print(f"[{time.time() - t0:.0f} s]")
