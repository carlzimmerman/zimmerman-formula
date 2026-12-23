"""PRH1 step 3: bent light round the sky's hosts, host by host, in 11 rings of 50 kpc to 2.26 Mpc. DECADE: sup2_sky.py's sources; KiDS: Legacy sources. Main rule: sources more than 0.3 behind the host (step 'near': 0.2). Random points: 25 per host (amendment A1; 5 at first) in the same patch of right ascension.
python3 -B prh1_shear.py decade|kids [near] -> _external_data/prh1/shear_<sky><near>.npz. Prints counts and the cross signal's scatter only, never the tangential signal. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, ctypes; from prh1_hosts import *; sys.path.insert(0, os.path.join(UP, "FSK1_crowding_on_fresh_sky")); sys.path.insert(0, os.path.join(UP, "SUP2_pairs_on_new_sky"))
from concurrent.futures import ThreadPoolExecutor; from fsk1_shear import legacy, randoms, CELL, PREF, Mpc, CH, KG2SUN, DC as DCF; WF = os.path.join(X, "fsk1")
nm = sys.argv[1]; DZ = .2 if "near" in sys.argv else .3; ED = np.geomspace(50, 50 * 2 ** 5.5, 12) / 1e3; NP, NR = 20, 25; h = np.load(os.path.join(W, "hosts_sky.npz")); k = h["kids"] if nm == "kids" else ~h["kids"]; ra, de, z = h["ra"][k], h["dec"][k], h["z"][k]; LIB = ctypes.CDLL(os.path.join(X, "wfi7", "wfi7_loop.so")); RA0 = 95.
if nm == "kids": G_ = legacy(); sky = np.load(os.path.join(WF, "sky.npz")); mask = sky["FRESH"] | sky["OLD"]; q = np.quantile(ra, np.linspace(0, 1, NP + 1)); q[0], q[-1] = 0, 360
else: I_ = np.load(os.path.join(X, "sup2", "grid_A.npz")); G_ = (np.load(os.path.join(X, "sup2", "sources_A.npy"), mmap_mode="r"), I_["i"], *(int(I_[c]) for c in ("nx", "ny")), *(float(I_[c]) for c in ("r0", "d0"))); sky = np.load(os.path.join(X, "sup2", "sky_A.npz")); ra = RA0 + (ra - RA0) % 360; q = np.quantile(ra, np.linspace(0, 1, NP + 1)); q[0], q[-1] = RA0 - 9, RA0 + 369
S_ = np.ascontiguousarray(G_[0]); pt = np.clip(np.searchsorted(q, ra, "right") - 1, 0, NP - 1)
def run(ra, de, z, NT=4):
    vp = lambda a: a.ctypes.data_as(ctypes.c_void_p); l_, d_ = ctypes.c_long, ctypes.c_double; n, nk = len(ra), len(ED) - 1; O = np.zeros((n, 5, nk)); t = np.zeros(1); a = [np.ascontiguousarray(x, "f8") for x in (ra, de, z, DCF(z), ED)]; ct = np.linspace(0, n, 8 * NT + 1).astype(int)
    f = lambda x: LIB.loop(l_(int(x[0])), l_(int(x[1])), *(vp(v) for v in a[:4]), vp(S_), l_(S_.shape[1]), vp(G_[1]), l_(G_[2]), l_(G_[3]), d_(G_[4]), d_(G_[5]), d_(CELL), vp(a[4]), l_(nk), d_(PREF * Mpc), d_(CH), d_(DZ), d_(0.), d_(1.), l_(2), l_(0), vp(t), vp(O))
    with ThreadPoolExecutor(NT) as ex: list(ex.map(f, zip(ct[:-1], ct[1:])))
    O[:, :2] *= KG2SUN; return O
def rnd(rng):
    if nm == "kids": return randoms(mask, sky, q, pt, rng, NR)
    F = sky["F"]; c = float(sky["c"]); a, b = np.nonzero(F); dc = np.cos(np.radians(float(sky["D0"]) + (b + .5) * c)); rr = float(sky["R0"]) + a * c; pp = np.tile(pt, NR); out = np.zeros((len(pp), 2)); kk = np.clip(np.searchsorted(q, rr, "right") - 1, 0, NP - 1)
    for p in range(NP): w = np.flatnonzero(pp == p); po = np.flatnonzero(kk == p); t = rng.choice(po, len(w), p=dc[po] / dc[po].sum()); out[w] = np.c_[float(sky["R0"]) + (a[t] + rng.random(len(w))) * c, float(sky["D0"]) + (b[t] + rng.random(len(w))) * c]
    return out
O = run(ra, de, z); Xr = rnd(np.random.default_rng(3)); Or = sum(run(Xr[i * len(ra):(i + 1) * len(ra), 0], Xr[i * len(ra):(i + 1) * len(ra), 1], z) for i in range(NR)); np.savez(os.path.join(W, f"shear_{nm}{'near' if DZ < .25 else ''}.npz"), O=O, Or=Or, pt=pt, idx=np.flatnonzero(k))
P(f"{nm}, sources {DZ} behind: hosts {len(ra):,}, sources per host inside 1 Mpc {O[:, 3, :8].sum(1).mean():.0f}; sources round hosts over random points (weights), by ring: {np.round(NR * O[:, 2].sum(0) / Or[:, 2].sum(0), 3)}; {time.time() - T0:.0f} s")
