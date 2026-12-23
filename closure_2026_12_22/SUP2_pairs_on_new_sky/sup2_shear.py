"""SUP2 step 2: FSK1's shear loop round systems, shifted singles and random points. Prints no signal. python3 -B sup2_shear.py <part>_<sky> <2|3> [far] -> _external_data/sup2/<part>_<sky>/sums<k>.npz. KiDS: SUP1's random points and seeds, five draws; DECADE: the sources of sup2_sky.py, all at their bin's mean redshift. far = the two farthest bins only."""
import os, sys, time, ctypes; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "FSK1_crowding_on_fresh_sky"))
from fsk1_shear import np, run, legacy, grid, randoms, patches, DC, KG2SUN, W as WF, NP
W = os.path.join(HERE, "..", "..", "_external_data", "sup2"); T0 = time.time(); nm, k = sys.argv[1:3]; far = len(sys.argv) > 3; O_ = os.path.join(W, nm); m = np.load(os.path.join(O_, "mem.npz")); LIB = ctypes.CDLL(os.path.join(WF, f"loop_0.{k}.so")); kids = nm.split("_")[1].startswith("kids"); RA0 = 95.; con = (lambda r: r) if kids else (lambda r: RA0 + (r - RA0) % 360); ND, nm_, K = m["fra"].shape
if kids: G_ = legacy(); sky = np.load(os.path.join(WF, "sky.npz")); mask = sky["FRESH"] | sky["OLD"]
else:
    c_ = "C" if nm[0] == "C" else "A"; x = np.load(os.path.join(W, f"sources_{c_}.npy"), mmap_mode="r"); I_ = np.load(os.path.join(W, f"grid_{c_}.npz")); G_ = grid(np.array(x[:, x[5] > .6])) if far else (np.asarray(x), I_["i"], *(int(I_[k_]) for k_ in ("nx", "ny")), *(float(I_[k_]) for k_ in ("r0", "d0"))); sky = np.load(os.path.join(W, f"sky_{c_}.npz")); mask = sky["M"]
def rnd(q, pt, rng, NR):
    if kids: return randoms(mask, sky, q, pt, rng, NR)
    F = sky["F"]; c = float(sky["c"]); a, b = np.nonzero(F); dc = np.cos(np.radians(float(sky["D0"]) + (b + .5) * c)); rr = float(sky["R0"]) + a * c; pp = np.tile(pt, NR); out = np.zeros((len(pp), 2)); kk = np.clip(np.searchsorted(q, rr, side="right") - 1, 0, NP - 1)
    for p in range(NP): w = np.flatnonzero(pp == p); po = np.flatnonzero(kk == p); t = rng.choice(po, len(w), p=dc[po] / dc[po].sum()); out[w] = np.c_[float(sky["R0"]) + (a[t] + rng.random(len(w))) * c, float(sky["D0"]) + (b[t] + rng.random(len(w))) * c]
    return out
rs = con(m["ra"]); q = patches(rs) if kids else np.quantile(rs, np.linspace(0, 1, NP + 1)); q[0], q[-1] = (0, 360) if kids else (RA0 - 9, RA0 + 369); out = {}; ch = lambda z: DC(z)
def one(ra, de, z, pt, NR, seed): X = rnd(q, pt, np.random.default_rng(seed), NR); zz = np.tile(z, NR); r = run(LIB, G_, X[:, 0], X[:, 1], zz, ch(zz)).reshape(NR, len(ra), 5, -1).sum(0); return r
pt = lambda ra: np.clip(np.searchsorted(q, ra, side="right") - 1, 0, NP - 1); p = run(LIB, G_, rs, m["dec"], m["z"], ch(m["z"])); pr = sum(one(rs, m["dec"], m["z"], pt(rs), 10, 11 + d) for d in range(ND)); S, SR, SP = [], [], []; two = nm[0] in "AC"
for d in range(ND):
    ro = np.r_[0:nm_:2, 1:nm_:2] if two else np.arange(nm_)                  # SUP1's order: a row per pair, first member's singles, then the second's
    a, b, z = (np.concatenate([v[d][::2], v[d][1::2]], 1).ravel() if two else v[d].ravel() for v in (m["fra"], m["fde"], m["fz"])); a = con(a); t = pt(a); o = run(LIB, G_, a, b, z, ch(z)); r = one(a, b, z, t, 2, 11 + d); back = lambda v: (lambda y: np.stack([y[:, :K], y[:, K:]], 1).reshape(nm_, K, *v.shape[1:]))(v.reshape(nm_ // 2, 2 * K, *v.shape[1:])) if two else v.reshape(nm_, K, *v.shape[1:]); S.append(back(o)); SR.append(back(r)); SP.append(back(t)); print(nm, k, "draw", d, f"{time.time() - T0:.0f} s", flush=True)
S, SR, SP = np.concatenate(S, 1), np.concatenate(SR, 1), np.concatenate(SP, 1)            # member, 100 singles, 5 sums, rings
for v in (p, pr, S, SR): v[..., :2, :] *= KG2SUN
np.savez(os.path.join(O_, f"sums{k}{'far' if far else ''}.npz"), p=p, pr=pr, ppatch=pt(rs), pNR=10 * ND, s=S.astype('f8' if kids else 'f4'), sr=SR.astype('f8' if kids else 'f4'), spatch=SP, sNR=2)
