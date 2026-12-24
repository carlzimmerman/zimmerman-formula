#!/usr/bin/env python3
"""WBM4, made-up pairs that keep their eccentricity (rules: FROZEN_CRITERIA.md).
WBM2's loop (every cut of the real lists, noise, hidden stars) with WBM3's orbit sizes; prior of e as e^1.25, any other law is put on afterwards by weights.
  python3 -B wbm4_engine.py lib NAME SAMPLE K0 K1 NPROC     -> _external_data/wbm4/lib_NAME_SAMPLE.npz
Orbits: 'N' Newton from WBM2's pool; 'I*' integrated in the pull gamma(y)^2 / r^2 (IN: gamma = 1; Icanonical, Ialt: the registered shape and target).
Information only; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import os, time
import multiprocessing as mp
import numpy as np
import wbm4_data as DD
X, W, H, M, nz, wbp, TL = DD.X, DD.W, DD.H, DD.M, DD.X.nz, DD.wbp, DD.X.TL
OUT, SHARED, KD = DD.OUT, DD.SHARED, 4.74047
A0 = 1.25; NORB = 1_000_000; LAW = np.array([1.4994769814242475, 1.779723464719866, 2.130370546541629]); BREAK = np.log([5.0, 15.0]); TOPA = 60.0
WCUT, WVT = X.WIDE_CUT, X.WIDE_VT; GL = {}
_draw_sys = X._sys                                                       # the engine's motion of the pair with its line-of-sight speed (WBM2 took that speed out)
SFOOT = {"canonical": (W.FLOOR["canonical"], H.FOOT["canonical"]), "alt": (W.FLOOR["alt"], H.FOOT["alt"])}
# variants: hidden share, slow, noise factor, fast cut, plain (chance pairs and plain subtraction are put on the real pairs or by weights)
VAR = {"N": {}, "h0": dict(f=0.0), "h373": dict(f=.373), "slow": dict(slow=True), "n12": dict(noise=1.2), "n15": dict(noise=1.5), "nofast": dict(fast=False), "noplx": dict(plx=False),
       "Bcanonical": dict(short="canonical"), "Balt": dict(short="alt"), "IN": dict(orbits="N"), "Icanonical": dict(orbits="canonical"), "Ialt": dict(orbits="alt")}


def lnlaw(la):
    """ln of dN/da by WBM3"""
    return -LAW[0] * np.minimum(la, BREAK[0]) - LAW[1] * np.clip(la - BREAK[0], 0, BREAK[1] - BREAK[0]) - LAW[2] * np.maximum(la - BREAK[1], 0)


# ------------------------------------------------------------------ orbits
def orient(r, vr, vt, rng):
    """random directions: projected separation, motion on the sky (along, across), line-of-sight offset"""
    n = len(r); c = rng.uniform(-1, 1, n); s = np.sqrt(1 - c * c); w = rng.uniform(0, 2 * np.pi, n)     # line of sight z; r in the x-z plane
    vx = vr * s - vt * np.cos(w) * c; vy = vt * np.sin(w); return r * s, vx, vy, r * c                    # tangent plane basis: (-c, 0, s) and y


def kepler_pool(n, seed):
    rng = np.random.default_rng(seed); e = rng.random(n) ** (1 / (1 + A0)); m = rng.uniform(0, 2 * np.pi, n); E = m + e * np.sin(m)
    for _ in range(60):
        E -= (E - e * np.sin(E) - m) / (1 - e * np.cos(E) + 1e-12)
    r = 1 - e * np.cos(E); u, vx, vy, z = orient(r, e * np.sin(E) / r, np.sqrt(1 - e * e) / r, rng); return e, u, vx, vy, z


XE = np.linspace(np.log(.004), np.log(20.0), 111); DX = XE[1] - XE[0]    # sizes in units of sqrt(GM / a0)


def gam(y, foot):
    g, a0 = SFOOT[foot]; return wbp.gamma_of_y(y, g, wbp.y_extN(a0))


def integrated_pool(foot, n, seed):
    """time-weighted places on orbits in the pull gamma(y)^2 / r^2, y = 1 / r^2, G M = 1; e and size from the turning points."""
    rng = np.random.default_rng(seed); rr = np.geomspace(1e-7, 1e3, 40001); g = (gam(rr ** -2, foot) ** 2 if foot != "N" else 1.0) / rr ** 2; lr = np.log(rr)
    ex = (g * rr ** 2 - 1.0) / rr; I = np.r_[0, np.cumsum(.5 * (ex[1:] + ex[:-1]) * np.diff(lr))]; phx = lambda r: np.interp(np.log(r), lr, I)       # potential = -1/r + phx
    out = []; eta = (np.arange(200) + .5) / 200 * np.pi
    for x0 in XE[:-1]:
        a = np.exp(x0 + DX * rng.random(n)); e = rng.random(n) ** (1 / (1 + A0)); e = np.minimum(e, .99995); rp, ra = a * (1 - e), a * (1 + e); dP = 1 / rp - 1 / ra + phx(ra) - phx(rp)
        L2 = 2 * dP / (1 / rp ** 2 - 1 / ra ** 2); En = -1 / ra + phx(ra) + L2 / (2 * ra ** 2); r = a[:, None] * (1 - e[:, None] * np.cos(eta))
        vr = np.sqrt(np.maximum(2 * (En[:, None] + 1 / r - phx(r)) - L2[:, None] / r ** 2, 0)); w = np.sin(eta) * e[:, None] * a[:, None] / np.maximum(vr, 1e-9); w = np.where(np.isfinite(w), w, 0)
        c = np.cumsum(w, 1); k = (c < rng.random(n)[:, None] * c[:, -1:]).sum(1).clip(0, 199); i = np.arange(n); R = r[i, k]; u, vx, vy, z = orient(R, vr[i, k] * np.where(rng.random(n) < .5, 1, -1), np.sqrt(L2) / R, rng)
        o = np.argsort(u / a); out.append(dict(lu=np.log((u / a)[o] + 1e-12), e=e[o], u=(u / a)[o], vx=(vx * np.sqrt(u))[o], vy=(vy * np.sqrt(u))[o], z=(z / a)[o]))       # speeds in units of sqrt(GM / projected separation)
    return out


def pick_kepler(s, M_, lo, rng):
    P = GL["pool"]; la = GL["la"]; out = np.zeros(len(s), int); todo = np.arange(len(s)); f = lnlaw(la) + 1.6 * la; top = np.maximum.accumulate(f[::-1])[::-1]
    i0, i1 = np.searchsorted(P["u"], s / TOPA, "left"), np.searchsorted(P["u"], s / lo, "right"); V = P["W"]
    for _ in range(400):
        t = todo; k = np.clip(np.searchsorted(V, V[i0[t]] + rng.random(len(t)) * (V[i1[t]] - V[i0[t]]), "right") - 1, i0[t], i1[t] - 1); out[t] = k; a = np.log(s[t] / P["u"][k])
        keep = np.exp(np.interp(a, la, f) - np.interp(np.log(np.maximum(s[t] / 2, lo)), la, top)); todo = t[rng.random(len(t)) > keep]
        if not len(todo):
            break
    return {k: P[k][out] for k in ("e", "u", "vx", "vy", "z")}


def pick_integrated(s, M_, lo, rng):
    P = GL["ipool"]; a0 = GL["ia0"]; lrm = .5 * np.log(H.G * M_ * H.MSUN / a0) - np.log(H.KAU); n = len(s); ls = np.log(s); m = XE[:-1] + DX / 2; J0 = np.zeros((len(m), n), int); C = np.zeros((len(m), n))
    for c, p in enumerate(P):
        la = m[c] + lrm; J0[c] = np.searchsorted(p["lu"], ls - la - DX / 2); j1 = np.searchsorted(p["lu"], ls - la + DX / 2); C[c] = (j1 - J0[c]) * np.exp(lnlaw(la) + la) * ((la > np.log(lo)) & (la < np.log(TOPA)))
    S = np.cumsum(C, 0); x = rng.random(n) * S[-1]; c = (S <= x).sum(0).clip(0, len(m) - 1); w = C[c, np.arange(n)]; la = m[c] + lrm; num = w / np.exp(lnlaw(la) + la); f = (x - (S[c, np.arange(n)] - w)) / np.maximum(w, 1e-300)
    j = J0[c, np.arange(n)] + np.minimum((f * num).astype(int), np.maximum(np.rint(num).astype(int) - 1, 0)); out = {k: np.empty(n) for k in ("e", "u", "vx", "vy", "z")}
    for q in np.unique(c):
        i = np.flatnonzero(c == q); jj = np.minimum(j[i], len(P[q]["e"]) - 1)
        for k in out:
            out[k][i] = P[q][k][jj]
    return out


# ------------------------------------------------------------------ samples
def load(s):
    if s == "F":
        Z = np.load(os.path.join(OUT, "fresh.npz")); c = {k: Z[k] for k in W.COLS if k != "v_perp_kms"}; star = {k[5:]: Z[k] for k in Z.files if k.startswith("star|")}
        for n in "12":
            star["bias" + n] = np.zeros(len(c["d_pc"]))
        rv = np.ones(len(c["d_pc"])); lo = .1
    else:
        Z = np.load(os.path.join(SHARED, "pairs.npz")); Y = X.sample(Z, s); c, star = Y["c"], Y["star"]; rv = 1 - np.load(os.path.join(OUT, "own.npz"))[s + "|rv"]; lo = .1 if s[0] == "c" else 1.0
    return dict(c=c, star=star, L1=nz.chol(star, "1"), L2=nz.chol(star, "2"), rv=rv, lo=lo, dw=(0.0, 500.0) if s == "F" else W.DWIN[s[-1]], s=s)


def cuts(o, star, G, rng, L1, L2, fast=True, plx=True):
    s = G["s"]; p1, p2 = o["p1"], o["p2"]; e1, e2 = star["parallax_error1"], star["parallax_error2"]
    with np.errstate(invalid="ignore", divide="ignore"):
        sd = np.hypot(1000 * e1 / p1 ** 2, 1000 * e2 / p2 ** 2); dd = abs(1000 / p1 - 1000 / p2); lo, hi = {"F": (300, 30000), "c": (300, 2000)}.get(s[0], (2000, 30000))
        ok = (o["dist"] >= G["dw"][0]) & (o["dist"] < G["dw"][1]) & (o["sep_au"] > lo) & (o["sep_au"] < hi) & (o["Mt"] > .464) & (o["Mt"] < 4.31) & (p1 / e1 >= (20 if s == "F" else 40)) & (p2 / e2 >= (20 if s == "F" else 40))
        if plx:
            ok &= abs(p1 - p2) < np.where(o["th"] < 4, 6, 3) * np.hypot(e1, e2) if s == "F" else dd < np.minimum(4 * sd, 8)
        if fast:
            ok &= X.wbj1_cut.allowed(o, star)
    if s[0] != "c":
        j = np.flatnonzero(ok)
        if len(j):
            v = np.zeros(len(ok), bool); v[j] = WVT(o, star, L1, L2, j, rng); ok = v
    return ok


def one(G, k, f=W.F0, slow=False, noise=1.0, fast=True, plx=True, short=None, orbits=None, alpha=None):
    c, star = G["c"], G["star"]; L1, L2 = G["L1"] * noise, G["L2"] * noise; n = len(c["sep_kAU"]); rng = np.random.default_rng([20261224, k, n]); kr = np.random.default_rng([20261224, k, 88, n]); Mt = c["M1_msun"] + c["M2_msun"]
    pk = pick_integrated if orbits else pick_kepler; kicks = X.slow_kicks if slow else W.kicks; num = (kr.random(n) < (X.SLOWF["U" if G["dw"][0] == 0 else "R"] if slow else f)).astype(int); kick = kicks(c, num, kr); sub = lambda d, i: {q: v[i] for q, v in d.items()}
    orb = pk(c["sep_kAU"], Mt, G["lo"], rng); z1, z2, zv = (rng.standard_normal((n, 3)) for _ in range(3)); todo = np.arange(n)

    def see(i):
        cs, ss = sub(c, i), sub(star, i); q = sub(orb, i); b = None
        if short:
            g, a0 = SFOOT[short]; r3 = cs["sep_kAU"] * H.KAU / q["u"] * np.hypot(q["u"], q["z"]); b = wbp.gamma_of_y(H.G * Mt[i] * H.MSUN / r3 ** 2 / a0, g, wbp.y_extN(a0))
        P = dict(u=q["u"], vx=q["vx"], vy=q["vy"], phi=np.zeros(len(i)), zl=q["z"]); flag = G["rv"][i]

        def motion(l, b_, d, z):
            e, n_, r = _draw_sys(l, b_, d, z); return e, n_, r * flag
        M.systemic_draw = motion; o = M.mock_core(cs, ss, L1[i], L2[i], np.arange(len(i)), P, z1[i], z2[i], zv[i], boost=b); o["pm2"] = o["pm2"] + kick[i] / (KD * cs["d_pc"] / 1000)[:, None]; o["vt"] = W.vtilde(o, o["dist"], o["Mt"], o["sk"]); return o, ss
    for _ in range(M.SEL_ITERS):
        o, ss = see(todo); ok = cuts(W.as_seen(o, ss), ss, G, rng, G["L1"][todo], G["L2"][todo], fast, plx); todo = todo[~ok]; m = len(todo)
        if not m:
            break
        for q, v in pk(c["sep_kAU"][todo], Mt[todo], G["lo"], rng).items():
            orb[q][todo] = v
        z1[todo], z2[todo], zv[todo] = (rng.standard_normal((m, 3)) for _ in range(3)); kick[todo] = kicks(sub(c, todo), num[todo], kr)
    o, _ = see(np.arange(n)); d = o["pm1"] - o["pm2"]; pa = np.radians(c["pa_deg"]); al = d[:, 0] * np.sin(pa) + d[:, 1] * np.cos(pa); mu = np.hypot(d[:, 0], d[:, 1])
    return dict(e=orb["e"].astype("f4"), psi=np.degrees(np.arccos(np.clip(abs(al) / mu, 0, 1))).astype("f4"), vt=o["vt"].astype("f4"), gN=o["gN"].astype("f4"), dz=(abs(o["p1"] - o["p2"]) / np.hypot(star["parallax_error1"], star["parallax_error2"])).astype("f4"), left=len(todo))


def ready(var, s):
    H.models(); V = VAR[var]; GL["G"] = load(s); GL["la"] = np.linspace(np.log(.05), np.log(TOPA), 700)
    if V.get("orbits"):
        f = V["orbits"]; path = os.path.join(OUT, "ipool_%s.npz" % f)
        if not os.path.exists(path):
            P = integrated_pool(f, 24000, 77); np.savez(path, **{k: np.stack([p[k] for p in P]) for k in P[0]})
        Zp = np.load(path); Zp = {k: Zp[k] for k in Zp.files}; GL["ipool"] = [{k: Zp[k][i] for k in Zp} for i in range(len(XE) - 1)]; GL["ia0"] = SFOOT["canonical" if f == "N" else f][1]
    else:
        e, u, vx, vy, z = kepler_pool(4 * NORB, 5); o = np.argsort(u); GL["pool"] = dict(e=e[o], u=u[o], vx=vx[o] * np.sqrt(u[o]), vy=vy[o] * np.sqrt(u[o]), z=z[o], W=np.r_[0, np.cumsum(u[o] ** .6)])


def job(x):
    var, k = x; return one(GL["G"], k, **VAR[var])


def lib(var, s, k0, k1, nproc):
    t = time.time(); ready(var, s)
    with mp.get_context("fork").Pool(nproc) as P:
        r = P.map(job, [(var, k) for k in range(k0, k1)], chunksize=1)
    np.savez(os.path.join(OUT, "lib_%s_%s.npz" % (var, s)), **{q: np.stack([x[q] for x in r]) for q in ("e", "psi", "vt", "gN", "dz")}); print("%-11s %-2s skies %d  pairs %d  left over at most %d  %.0f s" % (var, s, len(r), len(r[0]["e"]), max(x["left"] for x in r), time.time() - t), flush=True)


if __name__ == "__main__":
    a = sys.argv; lib(a[2], a[3], int(a[4]), int(a[5]), int(a[6]))
