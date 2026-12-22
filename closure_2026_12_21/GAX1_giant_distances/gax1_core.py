"""GAX1 core: simulated giants with a known circular speed, thinning rate and distance error, and the cell averages of NCM1 with weights. No real speed is read here.
theta = azimuth in the direction of rotation (degrees). Units kpc, km/s, mas. kappa = 1/2, 5.41, L* FITTED; footings never pooled."""
import json, math, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); R0, ZS = 8.122, .0208; CT, ST = math.sqrt(1 - (ZS / R0) ** 2), ZS / R0; VS = np.array([12.9, 245.6, 7.78]); H0 = 81.7; IIN = .333; RIN, ROUT = (8, 9, 10), (12, 13, 14, 15, 16, 17); D = {}
RPE = np.arange(8, 17.01, .25); SHELL = np.array([.3, 1, 1.5, 2, 3, 4, 99.]); FBC = json.load(open(os.path.join(HERE, "formb.json"))) if os.path.exists(os.path.join(HERE, "formb.json")) else None
def fb(f, R, k=2): return np.interp(R, FBC["R"], FBC[f][k])
def place(l, b, d):                              # galactic degrees, kpc -> position and the line of sight in the Galactocentric frame (Sun at x = -R0)
    l, b = np.radians(l), np.radians(b); n = np.stack([np.cos(b) * np.cos(l), np.cos(b) * np.sin(l), np.sin(b)]); n = np.stack([CT * n[0] + ST * n[2], n[1], -ST * n[0] + CT * n[2]]); return n * d + np.array([-R0 * CT, 0, ZS])[:, None], n
def sky(R, th, z):
    t = np.radians(th); x, y = -R * np.cos(t), R * np.sin(t); p = np.stack([x + R0 * CT, y, z - ZS]); g = np.stack([CT * p[0] - ST * p[2], p[1], ST * p[0] + CT * p[2]]); d = np.sqrt((g ** 2).sum(0)); return np.degrees(np.arctan2(g[1], g[0])) % 360, np.degrees(np.arcsin(g[2] / d)), d
def cyl(p, v): R = np.hypot(p[0], p[1]); return R, np.degrees(np.arctan2(p[1], -p[0])), p[2], (p[0] * v[0] + p[1] * v[1]) / R, -(p[0] * v[1] - p[1] * v[0]) / R, v[2]
def moved(n, vr, vt, s, d): return n * d + np.array([-R0 * CT, 0, ZS])[:, None], n * vr + vt * s + VS[:, None]
GX, GW = np.polynomial.hermite.hermgauss(9); GW = GW / GW.sum()
def noise(n, vr, vt, d, w, e):                   # variance of (vR, vphi, vz) from the quoted parallax error, as mc_cov does with 50 draws
    m1 = np.zeros((3, len(w))); m2 = m1.copy()
    for x, g in zip(GX, GW): dk = 1 / np.maximum(w + math.sqrt(2) * e * x, .01); q = np.stack(cyl(*moved(n, vr, vt, dk / d, dk))[3:]); m1 += g * q; m2 += g * q * q
    return .98 * (m2 - m1 ** 2)
# ------------------------------------------------ the tables: completeness (GDL1), dust, luminosities, quoted errors
def load(giants, gdl1):
    Z = np.load(giants); D.update({k: Z[k].astype(float) for k in ("l", "b", "bp", "rp", "logg", "z_logg", "z_w", "z_werr", "z_feh", "z_E", "parallax", "parallax_error", "tentative_parallax_bias", "ruwe")}); C = np.load(gdl1); D["wD"], D["sD"] = D["parallax"] - D["tentative_parallax_bias"], D["parallax_error"]
    r = {a: np.where(C[a + "_all"] >= 30, C[a + "_hit"] / np.maximum(C[a + "_all"], 1), np.nan) for a in ("m", "q", "rv")}; q1 = C["q_hit"].sum(1) / np.maximum(C["q_all"].sum(1), 1); m1 = C["m_hit"].sum(2) / np.maximum(C["m_all"].sum(2), 1)
    D.update(cq=np.where(np.isfinite(r["q"]), r["q"], q1[:, None, :]), cm=np.where(np.isfinite(r["m"]), r["m"], m1[:, :, None]), cr=np.nan_to_num(r["rv"]), BE=C["BE"], LE=C["LE"], CE=C["CE"])
def comp(rp, col, b, l):
    i, j, k, n = np.clip(np.searchsorted(RPE, rp, "right") - 1, 0, 35), np.clip(np.searchsorted(D["BE"], np.abs(b), "right") - 1, 0, 3), np.clip(np.searchsorted(D["LE"], l, "right") - 1, 0, 9), np.clip(np.searchsorted(D["CE"], col, "right") - 1, 0, 8); return D["cm"][i, j, k] * D["cq"][i, n, j] * D["cr"][i, j]
def tracer(logg="logg"): return (D[logg] >= 0) & (D[logg] <= 2.2) & (D["z_feh"] >= -.6) & np.isfinite(D["wD"]) & (D["sD"] > 0)
def tables(dl=(1.5, 3.), logg="logg"):
    import pandas as pd
    t = tracer(logg); w, s = D["wD"], D["sD"]; ok = t & (w > 5 * s); d = np.where(ok, 1 / np.maximum(w, .01), 1.); pix = (np.floor(D["l"]).astype(int) - 55) * 30 + np.floor(D["b"]).astype(int) + 15; m = ok & (d > .3); key = pix[m] * 6 + np.searchsorted(SHELL, d[m], "right") - 1; g = pd.Series(D["z_E"][m]).groupby(key); c = g.size(); i = c.index[c >= 10]; E5, E8 = np.full(45000, np.nan), np.full(45000, np.nan); E5[i], E8[i] = g.quantile(.5)[i], g.quantile(.84)[i]
    M = D["rp"] + 5 * np.log10(np.maximum(w, 1e-3) / 100) - 1.6 * D["z_E"]; k = t & (w > 20 * s) & (w < 1 / dl[0]) & (w > 1 / dl[1]) & (M > -4.5) & (M < 1.5); o = np.where(k)[0]; o = o[np.argsort(M[o])]; W = 1 / np.maximum(comp(D["rp"][o], D["bp"][o] - D["rp"][o], D["b"][o], D["l"][o]), .05)
    j = np.where(t)[0]; q = np.clip(((D["rp"][j] - 8) * 4).astype(int), 0, 35) * 25 + np.clip(((D["l"][j] - 55) // 10).astype(int), 0, 24); a = np.argsort(q, kind="stable"); return dict(E5=E5, E8=E8, M=M[o], col=(D["bp"] - D["rp"] - 1.126 * D["z_E"])[o], CW=np.cumsum(W), sD=s[j][a], sZ=D["z_werr"][j][a], zw=D["z_w"][j][a], at=np.searchsorted(q[a], np.arange(901)), n_lf=len(o))
CAL = json.load(open(os.path.join(HERE, "gax1_calib.json"))) if os.path.exists(os.path.join(HERE, "gax1_calib.json")) else dict(offsets=[[0., 0.]], A=.023); OFFM, OFFV, ADD = np.array([x[0] for x in CAL["offsets"]]), np.array([x[1] for x in CAL["offsets"]]), CAL["A"]   # spectral against DR4 parallax: offset by brightness, real scatter
# ------------------------------------------------ the simulated disc
def ih(R, i_out, i_in=IIN, rb=12., w=.4): return i_in + (i_out - i_in) / (1 + np.exp(-(R - rb) / w))
def lnnu(R, i_out, i_in=IIN, rb=12., w=.4): return -(i_in * R + (i_out - i_in) * w * np.logaddexp(0, (R - rb) / w))
SR = lambda R: np.interp(R, [8, 10, 13, 16], [36, 33.5, 28.3, 28]); SP = lambda R: np.interp(R, [8, 10, 13], [24, 21.5, 21.3]); SZ = lambda R: np.interp(R, [8, 10, 13, 16, 20], [17, 17.5, 18.5, 21, 23])
def vmean(R, i, vc): return np.sqrt(np.maximum(vc ** 2 + SR(R) ** 2 * (1 - R * i - R / H0) + SR(R) ** 2 - SZ(R) ** 2 - SP(R) ** 2, 1))
def disc(T, i_out, excess, seed, n=4_000_000, i_in=IIN, f="canonical", hs=4., rplim=15.2):
    """Error-free stars: position, velocity, brightness, extinction, quoted errors; weight = density x luminosity function x completeness."""
    g = np.random.default_rng(seed); r = np.linspace(7., 28, 4000); p = np.cumsum(r * np.exp(-r / hs)); R = np.interp(g.random(n) * p[-1], p, r); th = g.uniform(-78, 78, n); hz = .35 + .035 * np.maximum(R - 8, 0); z = g.exponential(hz) * g.choice((-1, 1), n); l, b, d = sky(R, th, z); k = (np.abs(b) < 15) & (l > 55) & (l < 305) & (d > .5); R, th, z, l, b, d = (x[k] for x in (R, th, z, l, b, d))
    key = ((np.floor(l).astype(int) - 55) * 30 + np.floor(b).astype(int) + 15) * 6 + np.searchsorted(SHELL, d, "right") - 1; k = np.isfinite(T["E8"][key]); R, th, z, l, b, d, key = (x[k] for x in (R, th, z, l, b, d, key)); m = len(R); E = np.maximum(T["E5"][key] + g.standard_normal(m) * (T["E8"][key] - T["E5"][key]), 0)
    mx = rplim - 5 * np.log10(100 * d) - 1.6 * E; j = np.searchsorted(T["M"], mx); cw = np.concatenate([[0], T["CW"]]); W = cw[j]; s = np.clip(np.searchsorted(T["CW"], g.random(m) * W, "right"), 0, len(T["M"]) - 1); Mr = T["M"][s]; rp = Mr + 5 * np.log10(100 * d) + 1.6 * E; col = T["col"][s] + 1.126 * E; k = (W > 0) & (rp > 8); W = W * comp(rp, col, b, l) * np.exp(lnnu(R, i_out, i_in) + R / hs)
    q = np.clip(((rp - 8) * 4).astype(int), 0, 35) * 25 + np.clip(((l - 55) // 10).astype(int), 0, 24); a, e = T["at"][q], T["at"][q + 1]; k &= (e - a >= 5) & (W > 0); R, th, z, l, b, d, W, rp, a, e, Mr = (x[k] for x in (R, th, z, l, b, d, W, rp, a, e, Mr)); m = len(R); i = (a + g.random(m) * (e - a)).astype(int); vc = fb(f, R) + excess * (R >= 12)
    vR, vp, vz = SR(R) * g.standard_normal(m), vmean(R, ih(R, i_out, i_in), vc) + SP(R) * g.standard_normal(m), SZ(R) * g.standard_normal(m); p, nn = place(l, b, d); c, s_ = p[0] / R, p[1] / R; v = np.stack([vR * c + vp * s_, vR * s_ - vp * c, vz]) - VS[:, None]; vr = (v * nn).sum(0); return dict(n=nn, vr=vr, vt=v - nn * vr, d=d, W=W, sD=T["sD"][i], sZ=T["sZ"][i], M=Mr, g1=g.standard_normal(m), g2=g.standard_normal(m), R=R, th=th, z=z, rp=rp, l=l, b=b)
def observe(S, kind, scale=1., zp=0., add=None, snr=5.):
    """Place the stars with noisy parallaxes. dr4: quoted errors (times scale), constant offset zp. spec: brightness-dependent offset plus `add` mas of real scatter, with the quoted spectral error. true: no error."""
    if kind == "dr4": w, e = 1 / S["d"] + scale * S["sD"] * S["g1"] + zp, S["sD"]
    elif kind == "spec": w, e = (1 + np.interp(S["M"], OFFM, OFFV)) / S["d"] + (ADD if add is None else add) * S["g2"], S["sZ"]
    else: w, e = 1 / S["d"], 1e-9 * S["sD"]
    k = w >= snr * e; w, e, n, vr, vt, d = w[k], e[k], S["n"][:, k], S["vr"][k], S["vt"][:, k], S["d"][k]; do = 1 / w; vt = vt * (do / d); R, th, z, vR, vp, vz = cyl(*moved(n, vr, vt, 1., do)); q = (R > 7) & (R < 19) & (np.abs(th) < 60) & ((np.abs(z) < 1) | (np.abs(z) / R < math.tan(math.radians(6)))) & (np.abs(vz) < 100)
    K = noise(n[:, q], vr[q], vt[:, q], do[q], w[q], e[q]); return dict(R=R[q], th=th[q], z=z[q], vR=vR[q], vp=vp[q], vz=vz[q], CRR=K[0], Cpp=K[1], Czz=K[2], W=S["W"][k][q], d=do[q], dt=d[q], Rt=S["R"][k][q])
COL = ("R", "t", "u", "V", "vu", "vV", "cov", "sR", "N", "slope", "sphi", "d")
def cells(o, i_out, i_in=IIN, rings=RIN + ROUT, dth=10, nmin=2):
    """NCM1's cells with weights, on a full grid (ring x azimuth), nan where fewer than nmin stars. theta in radians; slope = d V_c / d(1/h); sphi = forward scatter after noise removal."""
    r = np.floor(o["R"]).astype(int); a = np.floor((o["th"] + 60) / dth).astype(int); na = 120 // dth; k = (a >= 0) & (a < na) & (r < 20); key = (r * na + a)[k]; W = o["W"][k]; n = 20 * na; s0 = np.bincount(key, W, n); N = np.bincount(key, None, n); A = lambda x: np.bincount(key, W * x[k], n) / np.maximum(s0, 1e-300)
    R, t, u, vp, p2, r2, z2, rr, uv, pp, d = (A(x) for x in (o["R"], np.radians(o["th"]), o["vR"], o["vp"], o["vp"] ** 2 - o["Cpp"], o["vR"] ** 2 - o["CRR"], o["vz"] ** 2 - o["Czz"], o["vR"] ** 2, o["vR"] * o["vp"], o["vp"] ** 2, o["d"])); ne = np.maximum(s0 ** 2 / np.maximum(np.bincount(key, W * W, n), 1e-300), 1.001); s2 = r2 - u * u; h = np.where(np.arange(n) // na < 12, i_in, i_out); V = np.sqrt(np.maximum(p2 - s2 * (1 - R * h - R / H0) - (s2 - z2), 0))
    G = np.stack([R, t, u, V, (rr - u * u) / (ne - 1), (pp - vp * vp) / (ne - 1), (uv - u * vp) / (ne - 1), np.sqrt(np.maximum(s2, 0)), N, s2 * R / (2 * np.maximum(V, 1)), np.sqrt(np.maximum(p2 - vp * vp, 0)), d]); G[:, N < nmin] = np.nan; i = (np.array(rings)[:, None] * na + np.arange(na)).ravel(); return {c: G[j][i].reshape(len(rings), na) for j, c in enumerate(COL)}
RG = np.array(RIN + ROUT); OUTR = RG >= 12; MID = np.abs(np.arange(12) * 10 - 55.)            # ring list; distance of each azimuth bin's centre from the anticentre line, degrees
