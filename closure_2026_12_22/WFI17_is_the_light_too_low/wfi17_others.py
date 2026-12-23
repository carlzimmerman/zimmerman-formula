"""WFI17 part 1b (amendment A1): are the surveys' near sources at fault? Shear sums per source bin round DESI galaxies that are no lens of WFI7 (and round the lone lenses, for sources in front), then one fault at a time with the true signal left free.
python3 -W ignore -B wfi17_others.py <kids|new> -> WFI17_STORE/others_<sky>.npz (prints counts only); ... <kids|new> high -> galaxies at z 0.30 to 0.50 (amendment A2), others_<sky>_high.npz; ... checks; ... real -> wfi17_others_<mode>.out"""
from wfi17_bins import *; import ctypes, subprocess, time; import wfi7_shear as WS; from concurrent.futures import ThreadPoolExecutor; HERE = os.path.dirname(os.path.abspath(__file__))
ST17 = os.environ.get("WFI17_STORE", os.path.join(EXT, "wfi17")); MB5 = np.array([10., 10.3, 10.6, 10.9, 11.2, 12.]); HIGH = "high" in sys.argv; ZB = np.arange(.30, .501, .025) if HIGH else np.arange(.05, .301, .025); SUF = "_high" if HIGH else ""; NM_, NZ_, NPT = 8, len(ZB) - 1, 20; NRD = 6; NBT = 300
def lib():
    p = os.path.join(ST17, "loop.so"); subprocess.run(["cc", "-O3", "-shared", "-fPIC", "-o", p, os.path.join(HERE, "wfi17_loop.c"), "-lm"], check=True); return ctypes.CDLL(p)
def run(L, S, geo, ra, de, z, grp, ng, LOW, ed, NT=2):
    p = lambda x: x.ctypes.data_as(ctypes.c_void_p); l, d = ctypes.c_long, ctypes.c_double; o = np.lexsort((ra, (de * 4).astype(int))); a = [np.ascontiguousarray(x[o], "f8") for x in (ra, de, z, DC(z) / (1 + z))]; g = np.ascontiguousarray(grp[o], "i4"); NS = 3 + len(LOW); C_, R0, D0, NX, NY = geo; ct = np.linspace(0, len(ra), 8 * NT + 1).astype(int); ed = np.ascontiguousarray(ed / 1e3); LOW = np.ascontiguousarray(LOW, "f8")
    def f(i): O = np.zeros((ng, NS, len(ed) - 1, 5)); L.loop(l(int(ct[i])), l(int(ct[i + 1])), *map(p, a), p(g), *[p(S[n]) for n in ("ra", "de", "e1", "e2", "w", "zb", "tb", "ST")], l(NX), l(NY), d(R0), d(D0), d(C_), p(ed), l(len(ed) - 1), l(NS), p(LOW), d(1.), p(O)); return O
    T = 0.
    with ThreadPoolExecutor(NT) as ex:
        for O in ex.map(f, range(8 * NT)): T = T + O
    return T
def make(nm):
    t0 = time.time(); c = cat(); ms = (c["fl"] == 0) | (c["fl"] == -1); base = ms & (c["z"] > ZB[0]) & (c["z"] < ZB[-1] - 1e-6) & (c["lm"] > 10.); Z = np.load(os.path.join(STORE, f"lens_{nm}.npz"))
    if nm == "kids":
        S = {n: np.load(os.path.join(BL, f"s_{n}.npy"), mmap_mode="r") for n in ("ra", "de", "e1", "e2", "w", "zb", "tb")}; S["ST"] = np.load(os.path.join(BL, "s_start.npy")); geo = (.1, 120., -8., 1260, 160); LOW = np.array([.1, .42, .58, .71, .90, 1.14]); K = np.load(os.path.join(EXT, "fsk1", "sky.npz")); H = K["FRESH"] | K["OLD"]; i, j = np.floor((c["ra"] - 120) / .1).astype(int), np.floor((c["de"] + 7) / .1).astype(int); on = (i >= 0) & (i < 1250) & (j >= 0) & (j < 140); on[on] = H[i[on], j[on]]; ra = c["ra"]; pts = WS.kids_points(np.random.default_rng(171), 3000000); ed = ED
    else:
        x, nf = N.sources(float(open(os.path.join(STORE, "sign.txt")).read())); M, F, D0, A = N.sky(x); pts = N.points(F, D0, np.random.default_rng(171), 3000000); on = N.on(M, D0, c["ra"], c["de"]); ra = N.con(c["ra"]); C_ = .1; R0 = N.R0; dd0 = x[1].min() - .01; NX = 3601; NY = int((x[1].max() - dd0) / C_) + 2; q = ((x[1] - dd0) / C_).astype(int) * NX + ((x[0] - R0) / C_).astype(int); o = np.argsort(q, kind="stable").astype("i4"); S = dict(ST=np.searchsorted(q[o], np.arange(NX * NY + 1)).astype("i8")); del q
        S["ra"], S["de"] = x[0][o], x[1][o]
        for n, k in (("e1", 2), ("e2", 3), ("w", 4), ("zb", 5)): S[n] = x[k][o].astype("f4")
        del x, o; S["tb"] = (np.searchsorted((N.ZM[1:] + N.ZM[:-1]) / 2, S["zb"]) + 1).astype("i4"); geo = (C_, R0, dd0, NX, NY); LOW = N.ZM; ed = ED
    h = np.flatnonzero(base & on); lone_ = np.isin(h, Z["k"]); kl = klass(c["z"][h], c["lm"][h]); mi = np.where(lone_, 5 + kl, np.searchsorted(MB5, c["lm"][h], "right") - 1); ok = (mi >= 0) & (mi < NM_); h, mi = h[ok], mi[ok]; zi = np.clip(np.searchsorted(ZB, c["z"][h], "right") - 1, 0, NZ_ - 1); q = np.quantile(ra[h], np.linspace(0, 1, NPT + 1)); q[0], q[-1] = -1, 999; pt = np.searchsorted(q, ra[h], "right") - 1; grp = (pt * NM_ + mi) * NZ_ + zi; ng = NPT * NM_ * NZ_; L = lib(); print(nm, "lenses", len(h), "lone", (mi >= 5).sum(), f"{time.time() - t0:.0f} s", flush=True); O = run(L, S, geo, ra[h], c["de"][h], c["z"][h], grp, ng, LOW, ed); print(f"lenses done {time.time() - t0:.0f} s", flush=True)
    n = np.bincount(grp, minlength=ng); zm = np.bincount(grp, c["z"][h], ng) / np.maximum(n, 1); rng = np.random.default_rng(172); kp = np.searchsorted(q, pts[0], "right") - 1; pool = [np.flatnonzero(kp == p) for p in range(NPT)]; R = 0.
    for _ in range(NRD):
        t = np.zeros(len(h), int)
        for p in range(NPT): w = np.flatnonzero(pt == p); t[w] = rng.choice(pool[p], len(w))
        R = R + run(L, S, geo, pts[0][t], pts[1][t], c["z"][h], grp, ng, LOW, ed)
    sh = (NPT, NM_, NZ_, 3 + len(LOW), NR, 5); np.savez(os.path.join(ST17, f"others_{nm}{SUF}.npz"), O=O.reshape(sh), R=R.reshape(sh), n=n.reshape(sh[:3]), zm=zm.reshape(sh[:3])); print(f"random points done {time.time() - t0:.0f} s", flush=True)
class Oth:
    def __init__(s, nm, suf=""):
        F = np.load(os.path.join(ST17, f"others_{nm}{suf}.npz")); s.nm, s.O, s.R, s.n = nm, F["O"], F["R"], F["n"]; n = s.n.sum(0); s.z = (F["zm"] * s.n).sum(0) / np.maximum(n, 1)
        if nm == "kids": d = fits.open(os.path.join(REPO, "..", "_external_data", "kl1_kids_legacy_2026_11_10", "KiDS_Legacy_cosmic_shear_data_release", "data", "KiDS_Legacy_xipm.fits"))["NZ_SOURCE"].data; zz = np.array(d["Z_MID"], float); NZ = [np.array(d[f"BIN{b}"], float) for b in range(1, 7)]; s.m = np.array([-.023, -.016, -.011, .020, .030, .045])
        else: zz, q = N.nz(); NZ = [q[b, 0] for b in range(4)]; s.m = np.zeros(4)
        s.nb = len(NZ); s.zm = [float((zz * a).sum() / a.sum()) for a in NZ]; bt = np.array([betas(zz, a) for a in NZ]); s.b0 = np.array([np.interp(s.z, ZG, bt[b, 25]) for b in range(s.nb)]); s.g = np.array([[np.interp(s.z, ZG, bt[b, i]) for i in range(len(SG))] for b in range(s.nb)]) / np.maximum(s.b0, 1e-9)[:, None]; s.B = PF * DC(s.z)[None] / (1 + s.z[None]) * s.b0
        s.H = np.array([1.000, .964, .969, .986, .976, .978, .987, .994, .998, 1.004, 1.011]) if nm == "new" else np.ones(NR)      # WFI7, addendum A2
    def tab(s, ms=slice(0, 5), pw=None, plant=None):
        """Y, var, 1/B per [mass, z, bin, ring]; pw: weights of patches"""
        pw = np.ones(NPT) if pw is None else pw; O, R = np.tensordot(pw, s.O[:, ms], 1)[:, :, 3:], np.tensordot(pw, s.R[:, ms], 1)[:, :, 3:]; n = np.tensordot(pw, s.n[:, ms], 1); B = np.moveaxis(s.B, 0, -1)[ms][..., None]; w = O[..., 2]; W = np.maximum(w, 1e-30); Y = O[..., 0] / W - R[..., 0] / np.maximum(R[..., 2], 1e-30); v = O[..., 4] / W ** 2
        cn = (w.sum(1) / np.maximum(R[..., 2].sum(1) / NRD, 1e-30))[:, None]; f = cn / s.H if s.nm == "new" else 1.; m = 1 + s.m[None, None, :, None]; return Y * f / m / B, np.where(w > 0, v * (f / m / B) ** 2, 1e30), 1 / B * np.ones(NR), n, cn[:, 0]
def solve(s, Y, v, iB, m, rings, x):
    """chi-square at fault x with the true signal of every group and ring free; ms: which mass groups"""
    r = rings; mid = np.sqrt((ED[1:] ** 2 + ED[:-1] ** 2) / 2); g = np.moveaxis(np.array([[np.interp(x, SG, s.g[b, :, i, j]) for j in range(Y.shape[1])] for b in range(s.nb) for i in range(Y.shape[0])]).reshape(s.nb, Y.shape[0], Y.shape[1]), 0, -1)[..., None] if m == 1 else (1 - x * .5 / np.array(s.zm))[None, None, :, None] if m == 2 else np.ones((1, 1, s.nb, 1)); A = -x * iB * (100 / mid) if m == 3 else 0.; y = (Y - A)[..., r]; w = 1 / v[..., r]; T = (w * g * y).sum(2, keepdims=True) / np.maximum((w * g * g).sum(2, keepdims=True), 1e-30); return float((w * (y - g * T) ** 2)[w > 1e-20].sum())
def best(s, t, m, rings, ms):
    X = {1: np.linspace(-.24, .24, 97), 2: np.linspace(-.6, .9, 151), 3: np.linspace(-.006, .006, 121)}[m]; q = np.array([solve(s, *t[:3], m, rings, x) for x in X]); i = int(np.clip(q.argmin(), 1, len(X) - 2)); a = np.polyfit(X[i - 1:i + 2], q[i - 1:i + 2], 2); return float(-a[1] / (2 * a[0])), float(a[0] ** -.5), float(q.min()), float(q[np.abs(X).argmin()])
if __name__ == "__main__":
    mode = sys.argv[1]; del OUT[:]; IN_, ALL = slice(0, IN), slice(0, NR); fm = lambda x, d=3: " ".join(f"{v:.{d}f}" for v in np.atleast_1d(x)); mid = np.sqrt((ED[1:] ** 2 + ED[:-1] ** 2) / 2)
    if mode in ("kids", "new"): make(mode); sys.exit()
    S = [Oth(n) for n in ("kids", "new") if os.path.exists(os.path.join(ST17, f"others_{n}.npz"))]
    if mode == "checks":
        bad = 0; rng = np.random.default_rng(5)
        for s in S:
            Y, v, iB, n, cn = s.tab(); T0 = 45 * 10 ** (.6 * (np.arange(5) - 3.))[:, None, None, None] * .3 ** .0 * (100 / mid) ** .9
            for m, x in ((0, 0.), (1, -.1), (2, .3), (3, .0045)):
                g = 1. if m in (0, 3) else np.moveaxis(np.array([[np.interp(x, SG, s.g[b, :, i, j]) for j in range(NZ_)] for b in range(s.nb) for i in range(5)]).reshape(s.nb, 5, NZ_), 0, -1)[..., None] if m == 1 else (1 - x * .5 / np.array(s.zm))[None, None, :, None]; Y0 = T0 * g - (x * iB * (100 / mid) if m == 3 else 0.) + rng.normal(0, 1, Y.shape) * np.sqrt(np.minimum(v, 1e12)); o = [best(s, (Y0, v, iB), k, IN_, None) for k in ((m,) if m else (1, 2, 3))]; ok = all(abs(q[0] - x) < 2.5 * q[1] for q in o); bad += not ok; P_(f"{'PASS' if ok else 'FAIL'} {s.nm}: planted {NM[m]} {x}: " + "; ".join(f"{q[0]:+.4f} +- {q[1]:.4f}" for q in o))
        P_("ALL PASS" if not bad else f"{bad} FAIL")
    if mode == "real":
        assert "ALL PASS" in open(os.path.join(HERE, "wfi17_others_checks.out")).read(); J = {}
        for s in S:
            Y, v, iB, n, cn = s.tab(); P_(f"== {s.nm}: {int(n.sum()):,} DESI galaxies that are no lens of WFI7, by log star mass {fm(MB5, 1)}: {n.sum(1).astype(int).tolist()}")
            for i in range(5): P_(f"   sources over random, star mass {MB5[i]} to {MB5[i + 1]}, by bin, seven rings: " + " | ".join(fm(cn[i, b, :IN], 2) for b in range(s.nb)))
            for lab, ms, r in (("60 to 300 kpc, all", slice(0, 5), IN_), ("60 to 1000 kpc, all", slice(0, 5), ALL), ("60 to 300 kpc, above 10.6", slice(2, 5), IN_), ("60 to 300 kpc, below 10.9", slice(0, 3), IN_), ("120 to 300 kpc, all", slice(0, 5), slice(3, IN))):
                t = s.tab(ms); w = 1 / t[1][..., r]; T = (w * t[0][..., r]).sum(2, keepdims=True) / w.sum(2, keepdims=True); P_(f"  [{lab}] signal by source bin over the mean of all: " + " ".join(f"{(w * t[0][..., r] * T)[:, :, b].sum() / (w * T * T)[:, :, b].sum():.3f}+-{(w * T * T)[:, :, b].sum() ** -.5:.3f}" if (t[1][:, :, b][..., r] < 1e29).any() else "-" for b in range(s.nb)))
                gg = {1: np.moveaxis(s.g, 1, 0)}
                for m in (1, 2, 3):
                    class V: pass
                    q_ = V(); q_.nb, q_.zm, q_.g = s.nb, s.zm, s.g[:, :, ms]; x, e, c1, c0 = best(q_, t, m, r, ms); jk = []
                    for p in range(NPT): pw = np.ones(NPT); pw[p] = 0; jk.append(best(q_, s.tab(ms, pw), m, r, ms)[0])
                    ej = math.sqrt((NPT - 1) / NPT * ((np.array(jk) - np.mean(jk)) ** 2).sum()); P_(f"     {NM[m]:52s} {x:+.4f} +- {e:.4f} (noise), {ej:.4f} (20 patches); chi-square {c1:.1f} against {c0:.1f} without"); J[f"{s.nm}|{lab}|{m}"] = (x, max(e, ej))
        s = S[0]
        for lab, ms in (("lone lenses", slice(5, 8)), ("other galaxies above 10.6", slice(2, 5)), ("all other galaxies", slice(0, 5))):
            for sl, nm in ((0, "sources in front (more than 0.06 below the lens)"), (1, "sources within 0.06 of the lens"), (2, "0.06 to 0.2 behind")):
                X = lambda pw: (np.tensordot(pw, s.O[:, ms], 1).sum((0, 1))[sl], np.tensordot(pw, s.R[:, ms], 1).sum((0, 1))[sl]); o, r = X(np.ones(NPT)); y = lambda o, r, c: o[:, c] / o[:, 2] - r[:, c] / r[:, 2]; v = o[:, 4] / o[:, 2] ** 2; h = 100 / mid; am = lambda Y: (Y[:IN] * h[:IN] / v[:IN]).sum() / (h[:IN] ** 2 / v[:IN]).sum(); jk = [[am(y(*X((np.arange(NPT) != p).astype(float)), c)) for p in range(NPT)] for c in (0, 1)]; ej = [math.sqrt((NPT - 1) / NPT * ((np.array(j) - np.mean(j)) ** 2).sum()) for j in jk]; en = (h[:IN] ** 2 / v[:IN]).sum() ** -.5; P_(f"KiDS {lab}, {nm}: tangential shape at 100 kpc (1/R, 60 to 300 kpc) {am(y(o, r, 0)):+.5f} +- {max(en, ej[0]):.5f}, cross {am(y(o, r, 1)):+.5f} +- {max(en, ej[1]):.5f}; sources over random {fm(NRD * o[:IN, 3] / r[:IN, 3], 2)}; by ring (1e-3) {fm(1e3 * y(o, r, 0), 1)} +- {fm(1e3 * np.sqrt(v), 1)}"); J[f"front|{lab}|{sl}"] = (float(am(y(o, r, 0))), float(max(en, ej[0])))
        json.dump(J, open(os.path.join(HERE, "wfi17_others_real.json"), "w"), indent=0)
    open(os.path.join(HERE, f"wfi17_others_{mode}.out"), "w").write("\n".join(OUT) + "\n")
