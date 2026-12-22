"""KTG1 addendum A: h277's true pull by direct sum over its snapshot, with checks KB0 to KB4. kappa = 1/2, 5.41, L* FITTED; footings never pooled; adopts nothing.
  python3 -B ktg1_truth.py DATA sums   (KB1 only, on a drawn galaxy)     python3 -B ktg1_truth.py DATA h277   (after the snapshot is unpacked)"""
import ctypes, glob, hashlib, json, os, re, subprocess, sys, tempfile, time
import numpy as np
from concurrent.futures import ThreadPoolExecutor
import ktg1_core as C
D, MODE = sys.argv[1:3]; G = 4.30091727e-6; LOG, O = [], {}; RS = np.arange(7, 18.01, .5); PH = np.arange(72) * 5 * C.RAD; HERE = os.path.dirname(os.path.abspath(__file__))
def say(s=""): print(s, flush=True); LOG.append(s)
def ok(n, c): O[n] = bool(c); return "PASS" if c else "FAIL"
def lib():
    p = os.path.join(tempfile.mkdtemp(), "s.so"); subprocess.run(["cc", "-O3", "-ffast-math", "-mcpu=native", "-shared", "-fPIC", "-o", p, os.path.join(HERE, "ktg1_sum.c")], check=True); L = ctypes.CDLL(p); f = np.ctypeslib.ndpointer(np.float32, flags="C"); L.pull.argtypes = [ctypes.c_long, f, f, f, f, f, ctypes.c_long, f, np.ctypeslib.ndpointer(np.float64, flags="C")]; L.pull.restype = None; return L
def pull(x, m, eps, t, threads=4):          # km^2/s^2/kpc at the places t (k x 3)
    L = lib(); q = [np.ascontiguousarray(v, np.float32) for v in (x[0], x[1], x[2], m * G, eps ** 2)]; t = np.ascontiguousarray(t, np.float32); a = np.zeros((len(t), 3)); cut = np.array_split(np.arange(len(t)), threads * 4)
    def go(c): b = np.zeros((len(c), 3)); L.pull(len(q[0]), *q, len(c), np.ascontiguousarray(t[c]), b); a[c] = b
    with ThreadPoolExecutor(threads) as ex: list(ex.map(go, cut))
    return a
def places(R, z): return np.stack([np.repeat(R, 72) * np.cos(np.tile(PH, len(R))), np.repeat(R, 72) * np.sin(np.tile(PH, len(R))), np.full(72 * len(R), z)], 1)
def curves(x, m, eps):
    a = pull(x, m, eps, places(RS, 0.)); inw = -(a[:, 0] * np.cos(np.tile(PH, len(RS))) + a[:, 1] * np.sin(np.tile(PH, len(RS)))).reshape(len(RS), 72); k = np.array([-s * pull(x, m, eps, places(np.array([8.2]), s * C.HK))[:, 2] for s in (1, -1)]).mean(0); return inw, k / C.G2PI / 1e6
def kb1():
    g = np.random.default_rng(4); n = 3_000_000; Md, a, b, Mb, c = 5e10, 3., .3, 6e11, 25.             # Miyamoto-Nagai disc (drawn by rejection) and a Plummer ball
    r = c / np.sqrt(g.random(n) ** (-2 / 3) - 1); u = g.normal(size=(3, n)); xb = u / np.linalg.norm(u, axis=0) * r
    def rho(R, z): s = np.sqrt(z * z + b * b); return (a * R * R + (a + 3 * s) * (a + s) ** 2) / ((R * R + (a + s) ** 2) ** 2.5 * s ** 3)
    R = np.sinh(np.linspace(0, np.arcsinh(300 / .5), 1500)) * .5; Z = np.sinh(np.linspace(0, np.arcsinh(300 / .05), 1200)) * .05; Rm, Zm = .5 * (R[1:] + R[:-1]), .5 * (Z[1:] + Z[:-1]); W = rho(Rm[:, None], Zm[None]) * np.diff(R ** 2)[:, None] * np.diff(Z)[None]; frac = W.sum() * np.pi * 2 * b * b / 4 / np.pi; p = np.cumsum(W.ravel()); i = np.searchsorted(p, g.random(n) * p[-1]); iR, iz = np.divmod(i, len(Zm)); r = np.sqrt(R[iR] ** 2 + g.random(n) * (R[iR + 1] ** 2 - R[iR] ** 2)); z = (Z[iz] + g.random(n) * (Z[iz + 1] - Z[iz])) * g.choice((-1, 1), n); f = g.uniform(0, 2 * np.pi, n)
    x = np.concatenate([xb, np.stack([r * np.cos(f), r * np.sin(f), z])], 1); m = np.concatenate([np.full(n, Mb / n), np.full(n, Md * frac / n)]); inw, k = curves(x, m, np.full(2 * n, .1)); V = np.sqrt(RS * inw.mean(1)); Vt = np.sqrt(G * Mb * RS ** 2 / (RS ** 2 + c * c) ** 1.5 + G * Md * RS ** 2 / (RS ** 2 + (a + b) ** 2) ** 1.5); s = np.hypot(C.HK, b); kt = (G * Mb * C.HK / (8.2 ** 2 + C.HK ** 2 + c * c) ** 1.5 + G * Md * C.HK * (a + s) / (s * (8.2 ** 2 + (a + s) ** 2) ** 1.5)) / C.G2PI / 1e6
    say(f"KB1 a drawn galaxy with exact formulas (disc mass inside the drawing box {frac:.4f}): V off by at most {np.max(np.abs(V / Vt - 1)):.2%}, pull to the plane {k.mean():.2f} against {kt:.2f}: " + ok("KB1", np.max(np.abs(V / Vt - 1)) < .01 and abs(k.mean() / kt - 1) < .01))
if MODE == "sums": t0 = time.time(); kb1(); print(f"{time.time() - t0:.0f} s"); sys.exit()
# ---------------------------------------------------------------- the snapshot (Tipsy, big-endian, box units; a = 1)
F = os.path.join(D, "h277_snapshot"); tar = os.path.join(F, "h277.g14.00512.tar.gz"); h = hashlib.md5()
with open(tar, "rb") as fh:
    for b in iter(lambda: fh.read(1 << 24), b""): h.update(b)
say("KTG1 addendum A: h277's true pull. Information only; no word here.\nKB0 md5 " + h.hexdigest() + ": " + ok("KB0", h.hexdigest() == "6534187917a528b18e8e8f7f352798a9")); kb1()
snap = [p for p in glob.glob(F + "/x/**/*", recursive=True) if os.path.basename(p) in ("h277.g14.00512", "h277.cosmo50cmb.3072g14HMbwK.00512")]; assert len(snap) == 1, snap; snap = snap[0]
par = {}; [par.update({k: float(v) for k, v in re.findall(r"^\s*(dKpcUnit|dMsolUnit)\s*=\s*([\d.eE+]+)", open(p, errors="replace").read(), re.M)}) for p in glob.glob(F + "/x/**/*param*", recursive=True) if os.path.isfile(p)]
KPC, MSUN = par.get("dKpcUnit", 5e4), par.get("dMsolUnit", 1.84793e16); VU = np.sqrt(G * MSUN / KPC); GYR = np.sqrt(KPC ** 3 / (G * MSUN)) * .9777922; hd = np.fromfile(snap, ">f8", 1), np.fromfile(snap, ">i4", 6, offset=8); aexp, (nb, nd, ng, ndk, ns) = float(hd[0][0]), [int(v) for v in hd[1][:5]]
say(f"snapshot: scale factor {aexp:.4f}, {ng} gas, {ndk} dark, {ns} star particles; units {KPC:.0f} kpc, {MSUN:.5g} Msun ({'from the parameter file' if par else 'the standard values of this 50 Mpc box; the halo finder file in the archive gives the same, 1261 km/s and 1.349e16 Msun/h'})"); assert nb == ng + ndk + ns and nd == 3 and os.path.getsize(snap) == 32 + 48 * ng + 36 * ndk + 44 * ns
gs, dk, st = (np.memmap(snap, ">f4", "r", o, (n, c)) for o, n, c in ((32, ng, 12), (32 + 48 * ng, ndk, 9), (32 + 48 * ng + 36 * ndk, ns, 11))); X = np.array(st[:, 1:4], float) * KPC * aexp; Vs = np.array(st[:, 4:7], float) * VU * aexp; Ms = np.array(st[:, 0], float) * MSUN
H = np.histogramdd(X[::20], bins=200); i = np.unravel_index(np.argmax(H[0]), H[0].shape); c = np.array([H[1][k][i[k]] + .5 * (H[1][k][1] - H[1][k][0]) for k in range(3)]); r = 500.
while r > .3:
    k = ((X - c) ** 2).sum(1) < r * r; r *= .9
    if k.sum() < 200: break
    c = np.average(X[k], axis=0, weights=Ms[k])
v0 = np.average(Vs[((X - c) ** 2).sum(1) < 25], axis=0); tf = np.array(st[:, 8], float); age = (np.array(tf[tf > 0]).max() - tf) * GYR; X -= c; Vs -= v0; r = np.sqrt((X ** 2).sum(1)); k = (age < 1) & (tf > 0) & (r < 10); J = (np.cross(X[k], Vs[k]) * Ms[k, None]).sum(0); J /= np.linalg.norm(J); e1 = np.cross([0, 0, 1.], J); e1 /= np.linalg.norm(e1); ROT = np.stack([e1, np.cross(J, e1), J])
px, pm, pe = [], [], []
for a, col in ((gs, 9), (dk, 7), (st, 9)):
    x = np.array(a[:, 1:4], float) * KPC * aexp - c; q = (x ** 2).sum(1) < 600 ** 2; px.append((x[q] @ ROT.T).astype(np.float32)); pm.append(np.array(a[q, 0], float) * MSUN); pe.append(np.array(a[q, col], float) * KPC * aexp / 1.4)          # spline softening reaches 2 eps = 2.8 Plummer lengths
say("within 600 kpc: " + ", ".join(f"{n} {len(m)} ({m.sum():.3g} Msun, median softening {np.median(e_):.3f} kpc)" for n, m, e_ in zip(("gas", "dark", "stars"), pm, pe)))
O["parts"] = {n: float(m.sum()) for n, m in zip(("gas", "dark", "stars"), pm)}; x, m, e = np.concatenate(px).T, np.concatenate(pm), np.concatenate(pe); t0 = time.time(); inw, k0 = curves(x, m, e); V = np.sqrt(RS * inw.mean(1)); K = float(k0.mean()); rr = np.arange(1, 7., .5); a = pull(x, m, e, places(rr, 0.)); top = np.sqrt(np.maximum(rr * -(a[:, 0] * np.cos(np.tile(PH, len(rr))) + a[:, 1] * np.sin(np.tile(PH, len(rr)))).reshape(-1, 72).mean(1), 0)); r_ = np.sqrt((x ** 2).sum(0)); o = np.argsort(r_); cm = np.cumsum(m[o]); den = cm / (4 / 3 * np.pi * r_[o] ** 3); rho_c = 3 * (.073) ** 2 / (8 * np.pi * G); iv = np.where(den > 93 * rho_c)[0].max(); sm = Ms[r < 250].sum()
say(f"true V in the plane, R 7, 8 ... 18: " + " ".join(f"{v:.1f}" for v in V[::2]) + f"; inside, 1 to 6.5 kpc: " + " ".join(f"{v:.0f}" for v in top) + f"\ntrue pull to the plane at 8.2 kpc, 1.1 kpc up: {K:.2f} Msun/pc^2 (by direction {k0.min():.0f} to {k0.max():.0f})  [{time.time() - t0:.0f} s]")
vm = max(top.max(), V.max()); say(f"KB2 stars within 250 kpc {sm:.3g} (paper 4.24e10), top speed {vm:.0f} (235), virial mass {cm[iv]:.3g} (7.95e11, information): " + ok("KB2", abs(sm / 4.24e10 - 1) < .1 and abs(vm / 235 - 1) < .05))
hs = np.random.default_rng(9).random(len(m)) < .5; i2, k2 = curves(x[:, hs], m[hs] * 2, e[hs]); V2 = np.sqrt(RS * i2.mean(1)); say(f"KB3 half the particles, mass doubled: V off by at most {np.max(np.abs(V2 - V)):.2f} km/s, pull {k2.mean() / K - 1:+.1%}: " + ok("KB3", np.max(np.abs(V2 - V)) < 1 and abs(k2.mean() / K - 1) < .03))
Xs, Vv = X @ ROT.T, Vs @ ROT.T; q = (r < 30) & (np.abs(Xs[:, 2]) < 6); np.savez(os.path.join(F, "stars.npz"), x=Xs[q].astype(np.float32), v=Vv[q].astype(np.float32), age=age[q].astype(np.float32), m=Ms[q].astype(np.float32), met=np.array(st[:, 7], np.float32)[q])
O.update(R=RS.tolist(), V=V.tolist(), inward=inw.tolist(), K=K, K_by_direction=k0.tolist(), top=top.tolist()); json.dump(O, open("ktg1_truth.json", "w"), indent=1); open("ktg1_truth.out", "w").write("\n".join(LOG) + "\n")
