"""SUP2: do the two programs measure the same light bending round single galaxies? My loop (sup2_shear.py) on the blind program's own list of lone singles, unshifted, on the sources of sup2_sky.py A. Reads no pair. python3 -B sup2_compare.py [blind singles .out] -> sup2_compare.out. Not a check of the answer, only of the shapes, their response and the sign of g2."""
import os, sys, time, ctypes; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); BL = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "blind_repeat", "check_singles.out"); sys.argv = ["x", "A_decade", "2"]; sys.path.insert(0, os.path.join(HERE, "..", "FSK1_crowding_on_fresh_sky"))
from fsk1_shear import np, run, DC, KG2SUN, W as WF, ED; W = os.path.join(HERE, "..", "..", "_external_data", "sup2"); T0 = time.time(); OUT = []; RG = [(3, 6), (6, 9), (9, 10), (10, 11), (11, 12)]
def P(s): print(s, flush=True); OUT.append(s)
LIB = ctypes.CDLL(os.path.join(WF, "loop_0.2.so")); x = np.load(os.path.join(W, "sources_A.npy"), mmap_mode="r"); I_ = np.load(os.path.join(W, "grid_A.npz")); G_ = (np.asarray(x), I_["i"], *(int(I_[k]) for k in ("nx", "ny")), *(float(I_[k]) for k in ("r0", "d0"))); S = np.load(os.path.join(W, "sky_A.npz")); F, R0, D0, c = S["F"], float(S["R0"]), float(S["D0"]), float(S["c"])
L = np.load(os.path.join(W, "..", "sup2_blind", "lenses.npz")); ra, de, z = 95 + (L["s_ra"] - 95) % 360, L["s_dec"].astype(float), L["s_z"].astype(float)
def inside(r, d): i, j = ((r - R0) / c).astype(int), ((d - D0) / c).astype(int); k = (i >= 0) & (j >= 0) & (i < F.shape[0]) & (j < F.shape[1]); o = np.zeros(len(r), bool); o[k] = F[i[k], j[k]]; return o
t = np.arange(8) * np.pi / 4; rad = np.degrees(1.0 / (DC(z) / (1 + z))); ok = inside(ra, de) & (sum(inside(ra + f * rad * np.cos(a) / np.cos(np.radians(de)), de + f * rad * np.sin(a)).astype(int) for f in (.5, .9) for a in t) >= 12); ra, de, z = ra[ok], de[ok], z[ok]; n = len(ra)
P(f"rings of my loop: {[(round(1e3 * ED[i]), round(1e3 * ED[j])) for i, j in RG]} kpc; {n:,} of the blind program's singles lie well inside my sky, mean z {z.mean():.3f}")
rng = np.random.default_rng(5); a, b = np.nonzero(F); w = np.cos(np.radians(D0 + (b + .5) * c)); h = np.digitize(R0 + a * c, q := np.quantile(ra, np.linspace(0, 1, 21))[1:-1]); g = np.digitize(ra, q)
RN, RS = {.33: .836, .505: .771, .715: .741, .91: .621}, {.33: .844, .505: .778, .715: .748, .91: .626}; NRD = 10; rr = np.zeros((NRD, n, 2))
for p in range(20): m, k = np.flatnonzero(g == p), np.flatnonzero(h == p); y = rng.choice(k, (NRD, len(m)), p=w[k] / w[k].sum()); rr[:, m, 0] = R0 + (a[y] + rng.random(y.shape)) * c; rr[:, m, 1] = D0 + (b[y] + rng.random(y.shape)) * c
def measure(G):
    s = lambda v: np.stack([v[..., i:j].sum(-1) for i, j in RG], -1); O = s(run(LIB, G, ra, de, z, DC(z))); Rk = [s(run(LIB, G, r[:, 0], r[:, 1], z, DC(z))) for r in rr]
    for v in [O] + Rk: v[:, :2] *= KG2SUN
    pt = lambda v: np.array([[np.bincount(g, v[:, i, j], 20) for j in range(5)] for i in range(3)]).transpose(2, 0, 1); po, pr = pt(O), [pt(v) for v in Rk]; f = lambda o, r: (o[:2] - r[:2]) / r[2]
    def one(r): t, q = po.sum(0), r.sum(0); jk = np.array([f(t - po[p], q - r[p]) for p in range(20)]); return f(t, q), np.sqrt(19 / 20 * ((jk - jk.mean(0)) ** 2).sum(0))
    t = po.sum(0); return one(sum(pr) / NRD), one(sum(pr[:3]) / 3), one(sum(pr[3:6]) / 3), t[:2] / (sum(pr) / NRD).sum(0)[2]
(val, e), v3, v3b, raw = measure(G_); y = np.array(x); north = y[0] < 285
for q in RN: k = np.abs(y[5] - q) < 1e-6; y[4, k] /= np.where(north[k], RN[q], RS[q])
(vb, eb), *_, rawb = measure((y,) + G_[1:])
P(f"three random points per galaxy, two sets: {np.round(v3[0][0], 2)} and {np.round(v3b[0][0], 2)}; no random points taken off {np.round(raw[0], 2)}")
P(f"with the blind program's weight per distance bin: {np.round(vb[0], 2)} +- {np.round(eb[0], 2)}; nothing taken off {np.round(rawb[0], 2)}")
B = np.array([[float(v) for v in l.split("-", 1)[1].split()[1:6]] for l in open(BL) if l.strip()[:3] in ("100", "160", "250", "400", "630") and "-" in l[:6]]); P(f"mine, along:  {np.round(val[0], 2)} +- {np.round(e[0], 2)}\nmine, across: {np.round(val[1], 2)} +- {np.round(e[1], 2)}\nblind, along: {B[:, 0]} +- {B[:, 1]}  ({os.path.basename(BL)})")
u = (B[:, 1] ** -2.); r = (u * val[0] * B[:, 0]).sum() / (u * B[:, 0] ** 2).sum(); er = np.sqrt((u ** 2 * B[:, 0] ** 2 * e[0] ** 2).sum()) / (u * B[:, 0] ** 2).sum(); P(f"mine over blind, one number: {r:.3f} (each program's own error {er:.3f}; most of it is shared, the sky and shapes are the same) ({time.time() - T0:.0f} s)"); open(os.path.join(HERE, "sup2_compare.out"), "w").write("\n".join(OUT) + "\n")
