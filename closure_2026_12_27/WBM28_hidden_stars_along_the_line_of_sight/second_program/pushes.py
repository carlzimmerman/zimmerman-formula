"""WBM28, second program, step 1: what hidden stars and wide orbits do along the line of sight. No real speed difference is opened here.
The population (how many, how heavy, how far, which ones Gaia's cuts leave) comes from WBM20's census (wbm20_hide.rate and passes) and the odds from WBM21 A1; the orbits, the speeds along the line of sight, the wide orbits and the tables of chances are this program's own.
argv: lib SEED [PART OF PARTS]  companions of every star of the table -> _external_data/wbm28_second/lib_SEED_PART.npz
      tab CONFIG [PART OF PARTS]  chances of every bin of the scaled difference, pair by pair -> tab_CONFIG_PART.npz
      left                 tight hidden stars that A1's rows with a share left of 0.10, 0.25, 0.40 ask for
CONFIG: main zone heavy student round ruwe error scaled few many
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
from pathlib import Path
import json, time
import numpy as np
H = Path(__file__).resolve().parent; REPO = H.parents[2]; EXT = REPO / "_external_data" / "wbm28_second"; SAMPLE = REPO / "_external_data" / "wbm28" / "sample.npz"
A1 = REPO / "closure_2026_12_25" / "WBM21_hidden_share_by_sign"
KMS = 4.74047                                                    # 1 au a year in km/s
KO, KI, AIN = 64, 16, .02                                        # companions a star: 0.5 to 6000 au, and 0.02 to 0.5 au
TE = np.array([0, .5, 1, 1.5, 2, 2.5, 3, 3.5, 4, 5, 6.5, 8.5, 11, 15, 22, 35, 60, 120.]); CAP = 20.   # edges of |difference| / joint error; beyond 20 km/s all count as one bin
UN = .7 * 1.13 ** np.arange(15)                                  # nodes of (true error) / (stated error)
CONFIGS = ("main", "zone", "heavy", "student", "round", "ruwe", "error", "scaled", "few", "many")


def pop():
    """WBM20's population module, imported as it stands"""
    a = sys.argv; sys.argv = ["x", "none"]; sys.path.insert(0, str(REPO / "closure_2026_12_25" / "WBM20_companion_census"))
    import wbm20_pop as PP
    sys.argv = a; return PP


def table(): z = np.load(SAMPLE); return {k: z[k] for k in z.files}


def kepler(M, e):
    """eccentric anomaly by Newton with a safe start, all arrays of one shape"""
    M = (M + np.pi) % (2 * np.pi) - np.pi; E = M + np.sign(M) * .85 * e
    for _ in range(12): E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return E


def orbits(a, q, m, g, nv=40, span=5.5):
    """relative orbit (companion minus host) at nv moments: along-scan leftover variance after a straight path (size 1), straight motion a year (size 1), distance on the sky at the middle (size 1), middle speed along the line of sight and its scatter (km/s, relative)"""
    n = len(a); P = np.sqrt(a ** 3 / (m * (1 + q))); e = np.where(P < 12 / 365.25, 0, .95 * g.random(n) ** .7)[:, None]; w, O, M0 = g.uniform(0, 2 * np.pi, (3, n)); ci = g.uniform(-1, 1, n); si = np.sqrt(1 - ci ** 2)
    ux = np.stack([np.cos(w) * np.cos(O) - np.sin(w) * np.sin(O) * ci, np.cos(w) * np.sin(O) + np.sin(w) * np.cos(O) * ci, np.sin(w) * si]); uy = np.stack([-np.sin(w) * np.cos(O) - np.cos(w) * np.sin(O) * ci, -np.sin(w) * np.sin(O) + np.cos(w) * np.cos(O) * ci, np.cos(w) * si])
    t = g.uniform(-span / 2, span / 2, (n, nv)); nn = 2 * np.pi / P[:, None]; E = kepler(M0[:, None] + nn * t, e); b = np.sqrt(1 - e ** 2); X, Y = np.cos(E) - e, b * np.sin(E); d = 1 - e * np.cos(E); VX, VY = -np.sin(E) / d, b * np.cos(E) / d
    vz = (ux[2][:, None] * VX + uy[2][:, None] * VY) * nn * a[:, None] * KMS; sx, sy = (ux[i][:, None] * X + uy[i][:, None] * Y for i in (0, 1)); psi = g.uniform(0, np.pi, (n, nv)); s, c = np.sin(psi), np.cos(psi)
    A = np.stack([s, c, t * s, t * c], -1); y = s * sx + c * sy; N = np.einsum("nki,nkj->nij", A, A); z = np.linalg.solve(N, np.einsum("nki,nk->ni", A, y)[..., None])[..., 0]; r = y - np.einsum("nki,ni->nk", A, z)
    E0 = kepler(M0[:, None], e); x0, y0 = np.cos(E0) - e, b * np.sin(E0); rho = np.hypot(ux[0] * x0[:, 0] + uy[0] * y0[:, 0], ux[1] * x0[:, 0] + uy[1] * y0[:, 0]); return (r ** 2).sum(1) / (nv - 4), z[:, 2:], rho, np.median(vz, 1), vz.std(1, ddof=1), P


def make_lib(seed, part, parts):
    HD = pop().HD; RC = HD.RC1; S = table(); n = len(S["d"]); ks = np.arange(n)[part::parts]; g = np.random.default_rng([28, 2, seed, part]); K = KO + KI; out = []
    for c in range(0, len(ks), 400):
        i = ks[c:c + 400]; m = len(i); rep = lambda x: np.repeat(x, K).astype(float); M = np.stack([S["M1"][i], S["M2"][i]], 1).ravel(); d = rep(np.repeat(S["d"][i], 2)); ms = rep(M); Mt = rep(np.repeat(S["M1"][i] + S["M2"][i], 2)); MG = rep(RC.MG_of_mass(M)); G = MG + 5 * np.log10(d / 10)
        u = (np.arange(KO) + g.random((2 * m, KO))) / KO; v = (np.arange(KI) + g.random((2 * m, KI))) / KI; a = np.exp(np.c_[np.log(.5) + u * np.log(6000 / .5), np.log(AIN) + v * np.log(.5 / AIN)]).ravel(); q = g.uniform(.1, 1, len(a))
        var, mu, rho, vz, sz, P = orbits(a, q, ms, g); am = a * 1e3 / d; rho = rho * a / d; far = rho > .4; H1 = MG.copy()
        for _ in range(12):
            l = np.where(far, 0, 10 ** (-.4 * (RC.mg_of_mass_ext(q * HD.mass(H1)) - H1))); l = np.where(np.isfinite(l), l, 0); H1 = MG + 2.5 * np.log10(1 + l)
        m1 = HD.mass(H1); g2 = RC.mg_of_mass_ext(q * m1); f = l / (1 + l) - q / (1 + q); o = dict(lP=np.log10(P * 365.25), q=q, a=a, rho=rho, dG=g2 - H1, G2=g2 + 5 * np.log10(d / 10), m=ms, w2=var * (am * f) ** 2 / HD.SC.sig_eff(G) ** 2, kx=mu[:, 0] * f * a * KMS, ky=mu[:, 1] * f * a * KMS, vz=vz * f, sz=np.abs(sz * f), up=1 + (m1 * (1 + q) / ms - 1) * ms / Mt); out.append({k: x.reshape(m, 2 * K).astype(np.float32) for k, x in o.items()})
    np.savez(EXT / ("lib_%d_%d.npz" % (seed, part)), i=ks, **{k: np.concatenate([o[k] for o in out]) for k in out[0]})


def lib(seed):
    f = sorted(EXT.glob("lib_%d_*.npz" % seed)); Z = [np.load(x) for x in f]; o = np.argsort(np.concatenate([z["i"] for z in Z])); return {k: np.concatenate([z[k] for z in Z])[o] for k in Z[0].files if k != "i"}


def smooth(S, y):
    """the expected number per pair as a smooth function of distance, masses and separation (log link, second order), so that the chance draws of 128 companions do not blur the odds"""
    v = np.stack([np.log(S["d"] / 200), np.log(S["M1"]), np.log(S["M2"]), np.log(S["sep"] / 3)], 1); X = np.c_[np.ones(len(v)), v, *[v[:, i:] * v[:, i:i + 1] for i in range(4)], v[:, :1] ** 3]; b = np.linalg.lstsq(X, np.log(np.maximum(y, y.mean() / 20)), rcond=None)[0]
    for _ in range(30): m = np.exp(np.clip(X @ b, -25, 3)); A = X.T * m; b = b + np.linalg.solve(A @ X + 1e-9 * np.eye(len(b)), X.T @ (y - m))
    return np.exp(np.clip(X @ b, -25, 3))


INNER = np.tile(np.r_[np.zeros(KO, bool), np.ones(KI, bool)], 2)


def weights(S, L, cfg="main", foot="can"):
    """A1's population on this library: expected number each companion stands for (after Gaia's cuts), the odds that a pair has one of the tight (3 to 100 au), of the other, and of the inner ones (inside the census)"""
    PP = pop(); HD = PP.HD; row = {"heavy": "hidden stars heavy", "few": "hidden stars few", "many": "hidden stars many"}.get(cfg, "main"); V = PP.VAR[{"heavy": "heavy", "few": "few", "many": "many"}.get(cfg, "main")]; L = dict(L, s=S["sep"][:, None].astype(np.float32)); p = np.array(V["p"], float)
    if cfg == "zone":
        Z = json.load(open(REPO / "_external_data/wbm27/zones.json"))["zone"]; w = 0
        for (g, t), a0, a1 in zip(Z, (0, 30, 100), (30, 100, 1e9)): pz = p.copy(); pz[5], pz[6] = g, t; w = w + HD.rate(L, pz) * ((L["a"] >= a0) & (L["a"] < a1))
    else: w = HD.rate(L, p)
    w = w * (L["q"] > V.get("qlo", 0)) * (L["q"] < V.get("qhi", 2)); w = np.where(INNER, w * np.log(.5 / AIN) / np.log(6000 / .5) / KI, w / KO); ps, ru = HD.passes(L, p, 1.01); tight = (L["a"] > 3) & (L["a"] < 100); h = w * ps * np.where(tight, V["keep"], 1)
    gone = ((w - h) * ~INNER).sum(1); out = ~INNER; oth = ~tight & out; num = lambda h: np.stack([(h * x).sum(1) for x in (tight, oth, INNER)]); h0 = num(h); ratio = np.ones((3, len(h)))
    if cfg in ("ruwe", "error"):                                  # what the star's own RUWE, or its own speed error, says of such a companion
        two = lambda a, b: np.repeat(np.stack([a, b], 1), KO + KI, 1); bell = lambda x, s: np.exp(-.5 * np.minimum((x / s) ** 2, 40)) / s + (.02 if cfg == "ruwe" else .1)
        if cfg == "ruwe": o = two(S["ruwe1"], S["ruwe2"]); r = bell(o - np.sqrt(1 + 1.5 * L["w2"]), .035) / bell(o - 1.0, .035); k = h0[:2].sum(0) / np.maximum((h * r * out).sum(1), 1e-12); h = h * r * np.where(INNER, 1, k[:, None])
        else: o = two(S["radial_velocity_error1"], S["radial_velocity_error2"]); e = two(S["e01"], S["e02"]); h = h * bell(np.log(o / np.sqrt(e ** 2 + np.pi / 2 * L["sz"] ** 2 / 40)) - .04, .17) / bell(np.log(o / e) - .04, .17)
        ratio = num(h) / np.maximum(h0, 1e-12)
    P = np.array(json.load(open(A1 / ("wbm21_a1_read_%s.json" % foot)))[row]["p"]); z = P[11:17]; grp = np.where(S["nss"], 2, np.where(~S["old"], 3, np.where(S["d"] < 250, 0, 1))); ld = np.log(S["d"] / 250); r = np.digitize(np.maximum(S["ruwe1"], S["ruwe2"]), (1.02, 1.05))
    faint = HD.RC1.MG_of_mass(np.stack([S["M1"], S["M2"]], 1)).max(1) + 5 * np.log10(S["d"] / 10); lo = P[7 + grp] + z[2] * ld + z[5] * (faint / 2 - 7.5) + np.where(r == 1, z[0] + z[3] * ld, 0) + np.where(r == 2, z[1] + z[4] * ld, 0)
    ft, ff, OI = (smooth(S, x) for x in h0); F = (ft + ff) / np.maximum(1 - smooth(S, gone), .2); ft = ft / (ft + ff); F = np.clip(F * np.exp(P[2] * np.log(S["sep"] / 2)), 0, .95); O = np.exp(np.clip(lo, -4, 4)) * F / (1 - F); return dict(h=h, tight=tight, OT=O * ft * ratio[0], OF=O * (1 - ft) * ratio[1], OI=OI * ratio[2], mass=P[3 + grp] * (1 + P[1] * np.log((S["M1"] + S["M2"]) / 1.4)))


def wide(n, g, shape="thermal"):
    """speeds of bound Newton pairs in units of the circular speed at the separation seen: along the sight and on the sky. Sizes even in ln a, so every orbit counts the same at any separation seen"""
    e = np.sqrt(g.random(n)) if shape == "thermal" else g.random(n); e = np.minimum(e, .999)[:, None]; E = kepler(g.uniform(0, 2 * np.pi, (n, 1)), e)[:, 0]; e = e[:, 0]; b = np.sqrt(1 - e ** 2); d = 1 - e * np.cos(E); r = np.stack([np.cos(E) - e, b * np.sin(E), 0 * e], 1); v = np.stack([-np.sin(E), b * np.cos(E), 0 * e], 1) / d[:, None]
    z = g.standard_normal((n, 3)); z /= np.linalg.norm(z, axis=1)[:, None]; x = np.cross(z, g.standard_normal((n, 3))); x /= np.linalg.norm(x, axis=1)[:, None]; y = np.cross(z, x); f = lambda u, w: (u * w).sum(1); s = np.sqrt(np.hypot(f(r, x), f(r, y))); return f(v, z) * s, np.stack([f(v, x) * s, f(v, y) * s], 1)


def cdf5(x): t = np.arctan(x / np.float32(5 ** .5)); c = np.cos(t); return .5 + (t + np.sin(t) * (c + 2 / 3 * c ** 3)) / np.pi


def tab(cfg, part, parts, nw=3, seed=1):
    from scipy.special import ndtr
    S = table(); L = lib(seed); W = weights(S, L, cfg); n = len(S["d"]); ks = np.arange(n)[part::parts]; g = np.random.default_rng([28, 3, part, CONFIGS.index(cfg)]); shape = "round" if cfg == "round" else "thermal"; vz, vt = wide(300000, g, shape); C = cdf5 if cfg == "student" else ndtr
    qz = np.quantile(np.abs(vz), (np.arange(48) + .5) / 48); vts = np.sort(np.hypot(*vt.T)); sg = np.hypot(S["radial_velocity_error1"], S["radial_velocity_error2"]); vc = S["vc"] * (np.sqrt(W["mass"]) if cfg == "scaled" else 1); lim = S["fin"] * KMS * S["d"] / 1e3; nb, nu = len(TE), len(UN); T = np.zeros((4, len(ks), nu, nb), np.float32)

    def bins(x, w, s, E):
        """x, w (pairs, draws): summed chance of each bin of |x + noise|; the last bin is everything over the cap"""
        su = (s[:, None] * UN).astype(np.float32)[:, None, :, None]; x = np.abs(x).astype(np.float32)[:, :, None, None]; e = E.astype(np.float32)[:, None, None, :]; c = np.einsum("nr,nrue->nue", w.astype(np.float32), C((e - x) / su) - C((-e - x) / su)); return np.concatenate([np.diff(c, axis=2), w.sum(1)[:, None, None] - c[:, :, -1:]], 2)
    for c in range(0, len(ks), 120):
        i = ks[c:c + 120]; m = len(i); s = sg[i]; E = np.minimum(TE * s[:, None], CAP); p0 = np.searchsorted(vts, lim[i] / vc[i]) / len(vts); T[0, c:c + m] = bins(vc[i][:, None] * qz, np.repeat(p0[:, None] / 48, 48, 1), s, E); R = L["vz"].shape[1]
        k = g.integers(0, len(vz), (m, R, nw)); v = vc[i][:, None] * np.sqrt(L["up"][i]); sn = g.choice((-1, 1), (m, R, nw)); x = v[..., None] * vz[k] + sn * L["vz"][i][..., None]; tx, ty = (v[..., None] * vt[k][..., j] + sn * L[a][i][..., None] for j, a in enumerate(("kx", "ky"))); ok = np.hypot(tx, ty) < lim[i][:, None, None]
        for j, sel in enumerate((W["tight"][i], ~W["tight"][i] & ~INNER, np.broadcast_to(INNER, (m, R)))): w = W["h"][i] * sel; w = w / np.maximum(w.sum(1), 1e-12)[:, None] / nw; T[1 + j, c:c + m] = sum(bins(x[..., l], w * ok[..., l], s, E) for l in range(nw))
    np.savez(EXT / ("tab_%s_%d.npz" % (cfg, part)), i=ks, T=T)


def load_tab(cfg):
    Z = [np.load(x) for x in sorted(EXT.glob("tab_%s_*.npz" % cfg))]; o = np.argsort(np.concatenate([z["i"] for z in Z])); return dict(T=np.concatenate([z["T"] for z in Z], 1)[:, o].astype(float), **{k: v for k, v in weights(table(), lib(1), cfg).items() if k in ("OT", "OF", "OI")})


if __name__ == "__main__":
    a = sys.argv[1:]; t0 = time.time(); part, parts = (int(a[2]), int(a[4])) if len(a) > 4 else (0, 1)
    if a[0] == "lib": make_lib(int(a[1]), part, parts)
    if a[0] == "tab": tab(a[1], part, parts)
    if a[0] == "left":
        S = table(); L = lib(1); s = np.hypot(S["radial_velocity_error1"], S["radial_velocity_error2"]); m = ~S["nss"] & (s < 1); o = {}
        for c in ("few", "main", "many", "zone", "heavy"): W = weights(S, L, c); T = 1 + W["OT"] + W["OF"]; o[c] = float((W["OT"] / T)[m].mean()); print("%-6s share of pairs with a tight one (3 to 100 au) %.4f, with another %.4f, with one inside 0.5 au %.4f" % (c, o[c], (W["OF"] / T)[m].mean(), W["OI"][m].mean()))
        json.dump(o, open(EXT / "tight.json", "w"))
    print(*a, "%.0f s" % (time.time() - t0), flush=True)
