"""OPC1 shared functions. e = log10 speed less a robust fit of everything that is not place; y = log10(1 + n), n = big SDSS galaxies within 8 Mpc over the mean; slope b = d e / d y."""
import os, json, numpy as np; HERE = os.path.dirname(os.path.abspath(__file__)); X = os.path.join(HERE, "..", "..", "_external_data"); A0 = dict(canonical=9.3603e-11, alt=1.1312e-10); C4 = 40.
def crowd(N, f, D, dens, R=8.): m = dens * 4 / 3 * np.pi * R ** 3 * f; return np.log10(1 + N / np.maximum(m, 1e-9))
def mstar(g, r, ebv, D, z): c = np.clip(g - 3.214 * ebv - (r - 2.165 * ebv), 0, 1); return -.399 + 1.097 * c + .4 * (4.65 - (r - 2.165 * ebv) + 5 * np.log10(D * (1 + z) * 1e5)), c
def sample(R=8., alone=True, inc=45, zmax=.105, zmin=.012):
    d = dict(np.load(X + "/opc1/discs.npz")); dens = float(np.average(d["dens"], weights=np.diff(d["zb"]))); ms, c = mstar(d["g_mag_sb26"], d["r_mag_sb26"], d["ebv"], d["D"], d["z"]); k = (d["f8"] > .7) & np.isfinite(ms) & (ms > 8.5) & (ms < 11.5) & (d["inc"] >= inc) & (d["z"] < zmax) & (d["z"] > zmin) & (d["V"] > 0) & (d["r_sma50"] > 0) & (d["sma_sb26"] > 0) & (d["eV"] > 0)
    if alone: k &= d["group_mult"] == 1
    n = {q: v[k] for q, v in d.items() if q not in ("dens", "zb")}; n.update(ms=ms[k], col=c[k], v=np.log10(n["V"]), size=np.log10(n["sma_sb26"] * n["D"] / (1 + n["z"]) / 206.265), at=n["Ras"] / n["sma_sb26"], hl=np.log10(n["r_sma50"] * n["D"] / (1 + n["z"]) / 206.265)); u = [np.radians(n["ra"]), np.radians(n["dec"])]; n["pos"] = n["D"][:, None] * np.c_[np.cos(u[1]) * np.cos(u[0]), np.cos(u[1]) * np.sin(u[0]), np.sin(u[1])]
    for q in (2, 4, 8, 16): n[f"y{q}"] = crowd(n[f"N{q}"], n["f8"] if q in (4,) else n[f"f{q}"], n["D"], dens, float(q))
    return n
def terms(t, extra=()):
    z = lambda a: (a - a.mean()) / a.std(); j = np.floor((t["ms"] - 8.5) / .25).astype(int); c = []
    for q in np.unique(j): s = (j == q) * 1.; c += [s] + ([s * (t["ms"] - 8.625 - .25 * q) * 8] if s.sum() > 60 else [])
    i, d, a = z(t["inc"]), z(np.log10(t["D"])), z(t["at"]); c += [i, i * i, d, d ** 2, d ** 3, a, a * a]; [c.extend([z(t[q]), z(t[q]) ** 2]) for q in extra]; return np.stack(c, 1), j
def weigh(t, extra=(), cut=3.):
    """robust fit without the crowding; gives the misses, their weights and the terms"""
    N, j = terms(t, extra); y = t["v"]; ev = t["eV"] / t["V"] / 2.302585; w0 = 1 / (ev ** 2 + .07 ** 2); w = w0.copy()
    for _ in range(30): p = np.linalg.lstsq(N * w[:, None] ** .5, y * w ** .5, rcond=None)[0]; r = y - N @ p; s = 1.4826 * np.median(np.abs(r * w0 ** .5)); w = w0 * np.minimum(1, 1.5 * s / np.maximum(np.abs(r) * w0 ** .5, 1e-9))
    r = np.clip(r, -cut * s / w0 ** .5, cut * s / w0 ** .5); return r, w0, N, s
def slope(r, w, N, y):
    """slope on y with every other term free to move again"""
    q = w ** .5; Q, _ = np.linalg.qr(N * q[:, None]); a = y * q; a = a - Q @ (Q.T @ a); return float(a @ (r * q) / (a @ a)), a / (a @ a) * q
def cubes(pos, h, rng, n=1000, shifts=8, L=C4):
    """error of the slope: whole cubes of 40 Mpc drawn again; h = each disc's share of the slope"""
    o = []
    for _ in range(shifts): c = np.floor(pos / L + rng.random(3)).astype(int); _, i = np.unique(c, axis=0, return_inverse=True); g = np.bincount(i.ravel(), h); o.append(np.sqrt((g ** 2).sum()))
    return float(np.median(o))
