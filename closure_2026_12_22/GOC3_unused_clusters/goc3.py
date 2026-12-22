#!/usr/bin/env python3
"""GOC3 (FROZEN_CRITERIA.md 50b6576a79): is there more gas just outside light clusters than inside? Clusters that neither GOC1 nor GOC2 used.
    python3 goc3.py strip        -> goc3_strip.out                  check 1, the northern strip
    python3 goc3.py empty  SET   -> work3/empty_SET.npz             ring means at places without regard to clusters (SET = S, D or N)
    python3 goc3.py models SET   -> work3/models_SET.npz            model pictures of every cluster; the map is not read out
    python3 goc3.py plant        -> work3/plant.npz                 check 3, small clusters drawn in two dimensions and planted into the pixels
    python3 goc3.py mocks TRUTH  -> work3/mocks_TRUTH.npz           0.76, 0.68, inside or 0.30
    python3 goc3.py checks       -> goc3_checks.out                 checks 2 to 4, power and odds; no cluster is read
    python3 goc3.py read   SET   -> work3/real_SET.npz              the clusters
    python3 goc3.py moved  SET   -> work3/moved_SET.npz             the same clusters, 1 to 3 degrees beside them
    python3 goc3.py dust   D     -> work3/dust_D.npz                set D on ACT's dust-cleaned map (AMENDMENT_A1.md, item 5)
    python3 goc3.py              -> goc3.out, goc3.json             fits, word, variations, checks 5 to 7 (goc3.py rehearse: the same on the moved places)"""
import goc3_lib; from goc3_lib import *
from scipy.ndimage import map_coordinates, uniform_filter1d, uniform_filter
T0 = time.time(); OUT = []; STAGE = sys.argv[1] if len(sys.argv) > 1 else "fit"; ARG = sys.argv[2] if len(sys.argv) > 2 else None; SEED = dict(S=8, D=9, N=10); NW_ = int(os.environ.get("NWK", "5"))
def P(s=""): print(s, flush=True); OUT.append(s)
goc2.P = P
w3 = lambda n: os.path.join(W3, n + ".npz")
def save(name): open(os.path.join(HERE, name), "w").write("\n".join(OUT) + "\n")
def conc():
    """concentration at the weighted mean mass and redshift of each set, graded and heavy apart (weights as frozen, before the pixel cut, without the scatter that only the map tells)"""
    o = {}
    for q, n in enumerate(NAMES):
        for g in (True, False): i = IU[(SU == q) & (gm(IU) == g)]; w = (C["A"][i] * C["th"][i]) ** 2; M, z = np.average(C["M5"][i], weights=w), np.average(C["z"][i], weights=w); o[n, g] = (c500(M, z), M, z)
    return o
CC = conc()
# ---------------------------------------------------------------- places and pictures
def begin_all(which, profs=None): global W, PRO; W, PRO = which, profs; goc2.start() if which == "S" else begin()
def ok_place(r, d, th): return goc2.fair(r, d, th) if W == "S" else goc3_lib.clear(r, d, th)
def rings(r, d, th, **k): f, b = (goc2.F, goc2.BAD) if W == "S" else (goc3_lib.F, goc3_lib.F.bad); return look(f, r, d, th, bad=b, **k)
def empty(i):
    """KE (South Pole) or KA (ACT) places for cluster i: same size, declination within 3 degrees, any right ascension, no regard to clusters"""
    rs = np.random.default_rng([20261222, 5, int(i)]); th = C["th"][i]; o = []; K = KE if W == "S" else KA
    for _ in range(800):
        if len(o) == K: break
        r, d = (rs.uniform(-52, 52), float(np.clip(C["de"][i] + rs.uniform(-3, 3), -70, -42))) if W == "S" else (rs.uniform(-179, 179), float(np.clip(C["de"][i] + rs.uniform(-3, 3), -61, 22)))
        if not ok_place(r, d, th): continue
        if W == "S": q = rings(r, d, th); q = (q[0], q[2], q[3], q[1][0])
        else: q = quick(r, d, th)
        if q[1].min() >= .9: o.append(np.concatenate([q[0].ravel(), q[3].ravel(), [q[2], r, d]]))
    return np.array(o) if len(o) == K else np.full((K, 4 * NB + 3), np.nan)
def picture(i, r=None, d=None):
    """model pictures: (2 filters, 15, 48 + 2), beam 5 % wider and narrower (2, 15, 8), halves of the rings (2, 15, 48 + 2)"""
    th = C["th"][i]; r, d = (C["ra"][i], C["de"][i]) if r is None else (r, d)
    if not ok_place(r, d, th): return None
    p = PRO[W, bool(gm(i))]; sb = SB2 if W == "S" else SB; f = np.concatenate([smooth(p, sb / th)] + [smooth(p[:, :NS8], b * sb / th) for b in (1.05, .95)], 1); q = rings(r, d, th, prof=f, nbr=nbrs(i), noy=True)
    if q[2].min() < .9: return None
    k = np.r_[0:48, 64:66]; return q[4][..., k], np.stack([q[4][0][..., 48:56], q[4][0][..., 56:64]]), q[5][0][..., k]
SHARES = np.array([.43, .43, .76, .5])
def plantone(a):
    """a small cluster drawn on a grid of 0.1 arcmin, blurred by the beam in Fourier space, averaged over the pixel, put into the map's own pixels at an empty place, filtered, and read in rings; with its model picture at the same place"""
    i, r, d = a; th = C["th"][i]; el = np.r_[np.repeat(SHARES, [2, 1, 2, 2]), 0]; p = allsets(CC["D", True][0])[:, :NS8] @ el; n = 320; u = (np.arange(n) - n // 2) * .1; im = np.interp(np.hypot(u[:, None], u[None, :]) / th, XG, p, right=0.0); k = np.fft.fftfreq(n, .1); s = 1.6 / 2.3548; im = np.fft.ifft2(np.fft.fft2(np.fft.ifftshift(im)) * np.exp(-2 * (np.pi * s) ** 2 * (k[:, None] ** 2 + k[None, :] ** 2))).real; im = np.fft.fftshift(im)
    im = uniform_filter1d(im, 5, axis=0); im = uniform_filter1d(im, max(1, int(round(5 * math.cos(math.radians(d))))), axis=1); F_ = goc3_lib.F; t, c = np.zeros(NB), np.zeros(NB)
    for q, j0, f, dist, dy, p0 in F_.rows(r, d, 8 * th):
        dx = np.sign(f) * np.sqrt(np.maximum(dist ** 2 - dy ** 2, 0)); v = map_coordinates(im, [np.full(len(f), dy / .1 + n // 2), dx / .1 + n // 2], order=1, mode="constant"); E = L2.powers(f); co = v @ E.conj() / F_.n[q]; vf = v - (E @ (GL[:, 0] * co)).real; kk = np.minimum(np.searchsorted(XE, dist / th, side="right") - 1, NB - 1); t += np.bincount(kk, vf, NB); c += np.bincount(kk, minlength=NB)
    x = picture(i, r, d); return None if x is None else (t / c, x[0][0])
def readone(a):
    """what = 0: at the cluster; 1: 1 to 3 degrees beside it"""
    i, what = a; th = C["th"][i]; r, d = C["ra"][i], C["de"][i]
    if what:
        rs = np.random.default_rng([20261222, 6, int(i)]); r0, d0 = r, d
        for _ in range(100):
            t, s = rs.uniform(0, 2 * np.pi), rs.uniform(1, 3); d = d0 + s * math.sin(t); r = r0 + s * math.cos(t) / math.cos(math.radians(d))
            if ok_place(r, d, th): break
        else: return np.full((2, NB), np.nan), np.full((2, NB), np.nan), np.nan
    q = rings(r, d, th); return q[0], q[1][0], q[3]
def run(fun, jobs, which, profs=None):
    with Pool(NW_, begin_all, (which, profs)) as p: return p.map(fun, jobs, chunksize=2)
# ---------------------------------------------------------------- stacks
def spread3(E, i, X, which="own"):
    """covariance expected for each cluster's ring means: noise at its empty places and 40 % scatter of every shell (GOC2, amendment A1)"""
    o = {"own": 0, "300-360": NB, "north-south": 2 * NB, "east-west": 3 * NB}[which]; L = U * E[:, :, o:o + NB] / C["A"][i][:, None, None]; V = np.einsum("isj,isk->ijk", L, L) / L.shape[1]; B = design(X); a = np.array([GUESS[bool(g)] for g in gm(i)]); return V + np.einsum("ijs,iks,is->ijk", B[..., :4], B[..., :4], (.4 * a) ** 2)
MEM = {}
def pictures(n, g, flt=0, half=None, beam=None):
    """clusters of set n with pictures and empty places: index, X, empty places, concentration"""
    if (n, g, flt, half, beam) not in MEM:
        m, e = np.load(w3("models_" + n)), np.load(w3("empty_" + n)); pos = {int(a): k for k, a in enumerate(e["i"])}; i = m["i"]; E = e["r"][[pos[int(a)] for a in i]]; k = (gm(i) == g) & np.isfinite(E[:, 0, 0]); i, E = i[k], E[k]; X = np.array(m["X"][k][:, flt] if half is None else m["H"][k][:, half], float)
        if beam is not None: X[..., :NS8] = m["B"][k][:, beam]
        X[..., -2:] /= C["A"][i][:, None, None]; MEM[n, g, flt, half, beam] = i, X, E, CC[n, g][0]
    return MEM[n, g, flt, half, beam]
def stack(n, g, kind="real", flt=0, half=None, beam=None):
    i, X, E, c5 = pictures(n, g, flt, half, beam); z = np.load(w3(f"{kind}_{n}")); pos = {int(a): q for q, a in enumerate(z["i"])}; q = [pos[int(a)] for a in i]; y, h, rms = z["y"][q], z["h"][q], z["rms"][q]; f = np.isfinite(rms); T = U * np.nan_to_num(y[:, flt] if half is None else h[:, half]) / C["A"][i][:, None]
    return Data(i, T, X, np.where(f, (C["A"][i] * C["th"][i] / np.where(f, rms, 1)) ** 2, 0), C["Mg"][i] / C["M5"][i] / CB, c5, spread3(E, i, X, ("own", "300-360")[flt] if half is None else ("north-south", "east-west")[half])).take(f)
def join(os_, w=None):
    """fits without a common cluster, by inverse variance of s_out; resamplings joined with the same weights"""
    n = min(len(o["b"]) for o in os_); w = np.array([1 / o["b"][:, 1].var() for o in os_]) if w is None else np.array(w, float); w = w / w.sum(); f = lambda k: sum(a * (o[k][:n] if k in ("b", "xb") else o[k]) for a, o in zip(w, os_)); o = dict(q=f("q"), b=f("b"), x=f("x"), xb=f("xb"), N=sum(o["N"] for o in os_), chi2=sum(o["chi2"] for o in os_), dof=sum(o["dof"] for o in os_), w=w); o["S"] = o["q"][1] - o["x"]; o["eS"] = (o["b"][:, 1] - o["xb"]).std(); o["R"] = o["q"][1] / o["x"]; o["Rb"] = o["b"][:, 1] / o["xb"]; return o
eo = lambda o: o["b"][:, 1].std()
def lnodds(o): e = eo(o); return .5 * (((o["q"][1] - o["x"]) / e) ** 2 - ((o["q"][1] - .76) / e) ** 2)
def goc2_half(n=1000, flt=0, half=None, sel=None, five=False, kind="real", **k):
    """GOC2's South Pole sample as it stands: graded and heavy fits (its own seed, 7)"""
    D = real(kind, flt, half); G, V = D.take(gm(D.i)), D.take(~gm(D.i)); G, V = (G, V) if sel is None else (G.take(sel(G)), V.take(sel(V))); G = G.take(without5(G)[0]) if five else G; return fit2(G, n=n, **k), fit2(V, n=n, **k)
# ---------------------------------------------------------------- mocks
TRUTH = {"0.76": (.76, .5), "0.68": (.68, .5), "inside": (None, None), "0.30": (.30, .30)}
def begin_mock():
    global PIC, HALF; HALF = goc2_half(n=300); PIC = {}
    for n in NAMES:
        for g in (True, False): i, X, E, c5 = pictures(n, g); x = C["Mg"][i] / C["M5"][i] / CB; PIC[n, g] = i, X, E, c5, spread3(E, i, X), design(X), x, float(np.average(x, weights=(C["A"][i] * C["th"][i] / np.median(E[:, :, 4 * NB], 1)) ** 2))
def mock(n, g, ins, out, far, rng):
    """one stack of set n: planted shares, 40 % scatter from cluster to cluster, noise of an empty place with a random sign"""
    i, X, E, c5, V, B, x, _ = PIC[n, g]; k = rng.integers(E.shape[1], size=len(i)); s = rng.choice([-1.0, 1.0], len(i)); e = E[np.arange(len(i)), k]; T = (B[..., :4] @ np.array([ins, ins, out, far])) * rng.lognormal(-.08, .4, len(i))[:, None] + B[..., 4] * .0024 + (U * s / C["A"][i])[:, None] * e[:, :NB]; return Data(i, T, X, (C["A"][i] * C["th"][i] / e[:, 4 * NB]) ** 2, x, c5, V)
def mockset(a):
    seed, tr = a; rng = np.random.default_rng([77, seed]); G, H = {}, {}
    for n in NAMES: x = PIC[n, True][7]; o, f = TRUTH[tr]; G[n] = fit2(mock(n, True, x, x if o is None else o, x if f is None else f, rng), n=300, seed=int(rng.integers(1 << 30))); H[n] = fit2(mock(n, False, .57, .56, .35, rng), n=300, seed=int(rng.integers(1 << 30)))
    s = lambda o: (o["q"][0], o["q"][1], o["q"][2], o["S"], o["eS"], eo(o), o["x"], o["chi2"]); ng, nh = join(list(G.values())), join(list(H.values())); gr, hv = join([HALF[0]] + list(G.values())), join([HALF[1]] + list(H.values())); v, e = rr(gr, hv); WD = {"SHORT ONLY INSIDE": 0, "UNDECIDED": 1, "SHORT OUTSIDE TOO": 2}; return [s(G[n]) for n in NAMES], [s(H[n]) for n in NAMES], s(ng), s(gr), (v, e, WD[word(gr, hv)], WD[word(ng, nh)], lnodds(gr), lnodds(ng))
if __name__ == "__main__":
    ids = lambda n: (lambda i: i[np.argsort(-C["th"][i])])(IU[SU == NAMES.index(n)])
    if STAGE == "strip":
        z = setup(); M = Rows(); P("Check 1. The northern strip (rows 8041 to 10319)"); ok = np.abs(np.array(M.row(8040), "f8")) > 1e-7; c = lambda a, b, s=0: float(np.corrcoef(np.roll(np.nan_to_num(np.array(M.row(b), "f8")), s)[ok], np.nan_to_num(np.array(M.row(a), "f8"))[ok])[0, 1])
        P("  correlation of neighbouring rows: " + ", ".join(f"{a}-{a + 1}: {c(a, a + 1):.3f}" for a in (8036, 8038, 8039, 8040, 8041, 8042, 8046)) + "   (the join is 8040-8041)"); P("  across the join, shifted by columns: " + ", ".join(f"{s:+d}: {c(8040, 8041, s):.3f}" for s in (-2, -1, 0, 1, 2)))
        for n, a, b in (("A2029", 227.7338, 5.7447), ("A2063", 230.7721, 8.6092), ("A2204", 248.1956, 5.5758), ("A2390", 328.4034, 17.6955), ("A401", 44.7396, 13.5794)):
            r0, c0 = int(round(7559.5 + 120 * b)), int(round(21600 - 120 * (a - 360 if a >= 180 else a))); h = 20; blank = z["S"][r0 // 16, (c0 % NX) // 16] < 1e-7; q = np.array([M.row(r)[c0 - h - 4:c0 + h + 5] for r in range(r0 - h - 4, r0 + h + 5)], "f8"); q = uniform_filter(q, 5)[4:-4, 4:-4]; k = np.unravel_index(q.argmax(), q.shape); s_ = math.hypot((k[1] - h) * .5 * math.cos(math.radians(b)), (k[0] - h) * .5); P(f"  {n}: " + ("blank here: cannot be tested" if blank else f"peak y {q.max():.1e}, {s_:.1f} arcmin from its published place") + f"; nearest catalogue cluster {np.min(np.hypot((C['ra'] - a) * math.cos(math.radians(b)), C['de'] - b)):.0f} degrees away")
        save("goc3_strip.out")
    elif STAGE == "empty": setup(); i = ids(ARG); r = np.array(run(empty, i, ARG)); np.savez(w3("empty_" + ARG), i=i, r=r); print(f"{ARG}: places for {np.isfinite(r[:, 0, 0]).sum()} of {len(i)}, {time.time() - T0:.0f} s")
    elif STAGE == "models":
        setup(); i = ids(ARG); r = run(picture, i, ARG, {(ARG, g): allsets(CC[ARG, g][0]) for g in (True, False)}); k = [j for j, x in enumerate(r) if x is not None]; np.savez(w3("models_" + ARG), i=i[k], X=np.array([r[j][0] for j in k], "f4"), B=np.array([r[j][1] for j in k], "f4"), H=np.array([r[j][2] for j in k], "f4")); g = gm(i[k]); print(f"{ARG}: {g.sum()} graded, {(~g).sum()} heavy of {len(i)}, {time.time() - T0:.0f} s")
    elif STAGE == "plant":
        i, X, E, c5 = pictures("D", True); k = np.where((C["th"][i] < 2.5))[0]; k = np.random.default_rng(3).permutation(k)[:300]; r = run(plantone, [(int(i[q]), E[q, 0, -2], E[q, 0, -1]) for q in k], "D", {("D", True): allsets(c5)}); f = [q for q, x in enumerate(r) if x is not None]; np.savez(w3("plant"), i=i[k[f]], T=np.array([r[q][0] for q in f]), X=np.array([r[q][1] for q in f])); print(f"{len(f)} planted, {time.time() - T0:.0f} s")
    elif STAGE == "mocks":
        with Pool(NW_, begin_mock) as p: r = p.map(mockset, [(k, ARG) for k in range(int(os.environ.get("NM", "300")))], chunksize=5)
        np.savez(w3("mocks_" + ARG), G=np.array([x[0] for x in r]), H=np.array([x[1] for x in r]), new=np.array([x[2] for x in r]), all=np.array([x[3] for x in r]), w=np.array([x[4] for x in r])); print(f"{ARG}: {len(r)} mocks, {time.time() - T0:.0f} s")
    elif STAGE in ("read", "moved"):
        i = np.load(w3("models_" + ARG))["i"]; r = run(readone, [(int(a), int(STAGE == "moved")) for a in i], ARG); np.savez(w3(("real_" if STAGE == "read" else "moved_") + ARG), i=i, y=np.array([x[0] for x in r]), h=np.array([x[1] for x in r]), rms=np.array([x[2] for x in r])); print(f"{STAGE} {ARG}: {np.isfinite([x[2] for x in r]).sum()} of {len(i)}, {time.time() - T0:.0f} s")
    elif STAGE == "dust":
        import goc2_both; i = np.load(w3("models_" + ARG))["i"]
        with Pool(NW_, goc2_both.begind) as p: r = p.map(goc2_both.onedust, i, chunksize=8)
        np.savez(w3("dust_" + ARG), i=i, y=np.array([x[0] for x in r]), rms=np.array([x[1] for x in r])); print(f"dust {ARG}: {len(i)}, {time.time() - T0:.0f} s")
    else: import goc3_fit; goc3_fit.main(sys.modules[__name__], "moved" if STAGE == "rehearse" else "real", STAGE)
