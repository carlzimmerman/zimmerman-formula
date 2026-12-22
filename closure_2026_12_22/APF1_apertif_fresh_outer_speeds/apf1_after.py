#!/usr/bin/env python3
"""APF1 after the fact (written after the frozen run's first grades were read; decides nothing): python3 -B apf1_after.py dist | rivals | gas | spread
dist: the catalogue's distances use H0 = 75, both footings are built on 67.4.  rivals: published halo recipes in place of the record's count.
gas: does the ring profile hold all the gas?  spread: what the extra scatter goes with, and what it does to the errors.
Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
import sys, os, json, math; sys.dont_write_bytecode = True
import apf1 as P, numpy as np
from scipy.stats import spearmanr
S = P.Out(); R = {}; quiet = lambda *a: 0; H = 0.70; NM = 40; plain = P.forecast; RECIPE = None
LG = np.linspace(8.5, 15.5, 1401)
def moster(l): m = 10 ** (l - 11.590); return l + np.log10(2 * 0.0351 / (m ** -1.376 + m ** 0.608))
def behroozi(l):
    x = l - 11.514; f = lambda x: -np.log10(10 ** (-1.412 * x) + 1) + 3.508 * np.log10(1 + np.exp(x)) ** 0.316 / (1 + np.exp(np.minimum(10.0 ** (-x), 700.0))); return -1.777 + 11.514 + f(x) - f(np.zeros(1))[0]
SH = dict(moster=moster(LG), behroozi=behroozi(LG)); CC = dict(duffy=lambda M: 5.71 * (M / (2e12 / H)) ** -0.084, dutton=lambda M: 10 ** (0.905 - 0.101 * np.log10(M * H / 1e12)))
def forecast(T, kind, a0, s=0.0, g=0.0, D=0.0, dm=0.0, dc=0.0):
    """as apf1.forecast, but a halo's mass comes from the STAR mass by a published relation when RECIPE is set"""
    if kind == "law" or RECIPE is None: return plain(T, kind, a0, s, g, D, dm, dc)
    ms, mg, rr = 10 ** (s + 2 * D), 10 ** (g + 2 * D), 10 ** D; b = np.maximum(T["st"] * ms / rr + T["gs"] * mg / rr, 1.0); r = T["r"] * rr; M = 10 ** (np.interp(np.log10(T["Ms"] * ms), SH[RECIPE[0]], LG) + dm); c = CC[RECIPE[1]](M) * 10 ** dc; Rv = (3 * M / (800 * math.pi * P.RHOC)) ** (1 / 3); return 0.5 * np.log10(b + P.G * P.X5 / (1 + P.X5) * M * P.mn(np.minimum(r, Rv) * c / Rv) / P.mn(c) / r)
P.forecast = forecast
def duel(T, ft, rng, sst, tag):
    """law against the halo now set, with made-up samples that carry the real sample's own scatter"""
    a = P.A0[ft]; ly = np.log10(T["V"]); g = lambda t: {k: P.read(t, np.log10(t["V"]) - forecast(t, k, a), k, a, sst=sst) for k in ("law", "halo")}; r = g(T); own = {k: r[k]["own"] for k in r}; Z = {k: [g(P.sample(rng, T, k, ft, sst, own=own[k])) for _ in range(NM)] for k in r}; gap = lambda z: z["halo"]["m2lnL"] - z["law"]["m2lnL"]; o = dict(n=len(ly), gap=gap(r), if_law=np.percentile([gap(z) for z in Z["law"]], [2.5, 97.5]).tolist(), if_halo=np.percentile([gap(z) for z in Z["halo"]], [2.5, 97.5]).tolist())
    for k in r: o[k] = dict(A=r[k]["A"], B=r[k]["B"], own=own[k], rms=r[k]["rms"], z={q: float((r[k][q] - np.mean([z[k][q] for z in Z[k]])) / np.std([z[k][q] for z in Z[k]])) for q in "AB"})
    S(f"  [{ft:9s}] {tag:34s} {o['n']:4d}: law A {o['law']['A']:+.3f} ({o['law']['z']['A']:+.1f}) B {o['law']['B']:+.3f} ({o['law']['z']['B']:+.1f}) own {o['law']['own']:.3f} | halo A {o['halo']['A']:+.3f} ({o['halo']['z']['A']:+.1f}) B {o['halo']['B']:+.3f} ({o['halo']['z']['B']:+.1f}) own {o['halo']['own']:.3f} | law ahead {o['gap']:+.1f} (law true {o['if_law'][0]:+.0f} to {o['if_law'][1]:+.0f}, halo true {o['if_halo'][0]:+.0f} to {o['if_halo'][1]:+.0f})"); return o
def far(f): T = P.fresh(dist=f, say=quiet); T["Mg"] = T["Mg"] * f * f; return T
def main(w):
    global RECIPE; rng = np.random.default_rng(1222)
    if w == "dist":
        S("Distances moved from H0 = 75 to other values (numbers in brackets: errors, with the real own scatter in the made-up samples)")
        for H0 in (75, 73, 70, 67.4):
            T = far(75 / H0)
            for ft in P.A0: R[f"{H0}|{ft}"] = duel(T, ft, rng, P.SST, f"H0 {H0}")
    if w == "rivals":
        S("Halo recipes: record's count, or halo mass from STAR mass by Moster et al. 2013 / Behroozi et al. 2013, concentration of Duffy et al. 2008 / Dutton & Maccio 2014")
        for name, T, sst in (("Apertif", P.fresh(say=quiet), P.SST), ("SPARC (known)", P.sparc(), 0.10)):
            for rec in (None, ("moster", "duffy"), ("moster", "dutton"), ("behroozi", "duffy"), ("behroozi", "dutton")): RECIPE = rec; R[f"{name}|{rec}"] = duel(T, "canonical", rng, sst, f"{name}: {'record count' if rec is None else '+'.join(rec)}")
    if w == "gas":
        T = P.fresh(say=quiet); g = {q["AWES"]: q for q in P.tsv(os.path.join(P.FR, "galaxies.tsv"))}; D = {}
        for q in P.tsv(os.path.join(P.FR, "density.tsv")): D.setdefault(q["AWES"], []).append((P.num(q["rad-arcsec"]), P.num(q["SigmaHI"])))
        rows = []
        for n in T["n"]:
            q = g[n]; d = P.num(q["Dcf4-1"]); k = d * 1e3 / 206264.8; h = np.array(sorted(D[n])); r, s = h[:, 0] * k, np.maximum(h[:, 1], 0); e = r[-1] + 0.5 * (r[-1] - r[-2]); a = np.linspace(0, e, 2001); a = 0.5 * (a[1:] + a[:-1]); m = float((2 * math.pi * a * np.interp(a, r, s) * e / 2000).sum()) * 1e6; hr = (r[-1] - r[-2]) / max(math.log(max(s[-2], 1e-3) / max(s[-1], 1e-4)), 0.05); hr = min(hr, e); out = 2 * math.pi * s[-1] * math.exp(-(e - r[-1]) / hr) * hr * (e + hr) * 1e6; fl = 2.356e5 * d * d * P.num(q["Flux"]) / 4737.0; rows.append((m / (P.num(q["MHI"]) * 1e9), (m + out) / (P.num(q["MHI"]) * 1e9), fl / (P.num(q["MHI"]) * 1e9), s[-1], P.num(q["Nres"]), P.num(q["DHI"]) / 2 / r[-1] if P.num(q["DHI"]) > 0 else np.nan))
        Q = np.array(rows); p = lambda j: np.nanpercentile(Q[:, j], [16, 50, 84]).round(2).tolist(); S(f"Gas: rings hold {p(0)} of the listed mass (16, 50, 84 per cent); with the last slope carried outwards {p(1)}; flux and distance give back {p(2)} of the listed mass; last ring's density {p(3)} Msun/pc2; half the listed gas diameter over the last ring {p(5)}"); R["gas"] = dict(rings=p(0), carried=p(1), flux=p(2))
        for lab, f in (("as measured", np.ones(len(Q))), ("profile raised to the listed mass", 1 / Q[:, 0]), ("raised after carrying it outwards", 1 / Q[:, 1]), ("raised by 1.2", 1.2 * np.ones(len(Q)))):
            t = {k: v.copy() for k, v in T.items()}; t["gs"] = t["gs"] * np.clip(f, 0.5, 3)
            for ft in P.A0: R[f"{lab}|{ft}"] = duel(t, ft, rng, P.SST, lab)
    if w == "spread":
        T = P.fresh(say=quiet); g = {q["AWES"]: q for q in P.tsv(os.path.join(P.FR, "galaxies.tsv"))}; y = np.log10(T["V"]) - plain(T, "law", P.A0["canonical"]); e, _ = P.errors(T, "law", P.A0["canonical"], sst=P.SST); mad = lambda v: float(1.4826 * np.median(abs(v - np.median(v)))); io = np.degrees(np.arccos(np.sqrt(np.clip((T["ba"] ** 2 - 0.04) / 0.96, 0, 1)))); L = lambda k: np.array([P.num(g[n][k]) for n in T["n"]]); V = dict(gas_share=T["Mg"] / (T["Mg"] + T["Ms"]), size=T["Rd"], size_at_mass=np.log10(T["Rd"]) - np.polyval(np.polyfit(np.log10(T["Ms"]), np.log10(T["Rd"]), 1), np.log10(T["Ms"])), pull=np.log10(np.maximum(T["st"] + T["gs"], 1) / T["r"]), distance=L("Dcf4-1"), sn=L("meanS/N"), beams=L("Nres"), rings=T["rings"].astype(float), tilt=T["inc"], tilt_gas_minus_light=T["inc"] - io, tilt_light=io)
        S(f"Spread beside the law (canonical), {len(y)} galaxies: rms {np.std(y):.3f}, middle (MAD) {mad(y):.3f}, median {np.median(y):+.3f}; median error {np.median(e):.3f}; share beyond 3 errors {np.mean(abs(y - np.median(y)) > 3 * e):.3f}"); R["spread"] = dict(rms=float(np.std(y)), mad=mad(y), err=float(np.median(e)))
        for k, v in V.items(): ok = np.isfinite(v); r = spearmanr(v[ok], y[ok]); R[k] = [float(r[0]), float(r[1])]; S(f"    against {k:22s} rank correlation {r[0]:+.2f}, chance {r[1]:.4f}")
        j = np.argsort(-abs(y - np.median(y)) / e)[:12]; S("  the twelve farthest: " + "; ".join(f"{T['n'][i]} y {y[i]:+.2f} V {T['V'][i]:.0f} tilt {T['inc'][i]:.0f}/{io[i]:.0f} rings {T['rings'][i]}" for i in j))
        for lab, k in (("tilts within 10 deg", abs(io - T["inc"]) < 10), ("tilts within 10 deg, 50 to 75", (abs(io - T["inc"]) < 10) & (T["inc"] > 50) & (T["inc"] < 75)), ("without the twelve farthest", ~np.isin(np.arange(len(y)), j)), ("six beams or more", V["beams"] >= 6)):
            t = {q: v[k] for q, v in T.items()}; S(f"    {lab}: rms {np.std(y[k]):.3f}, MAD {mad(y[k]):.3f}")
            for ft in P.A0: R[f"{lab}|{ft}"] = duel(t, ft, rng, P.SST, lab)
        t = {q: v.copy() for q, v in T.items()}; t["V"] = t["V"] * np.sin(np.radians(t["inc"])) / np.sin(np.radians(np.clip(io, 30, 90))); k = (io > 40) & (io < 80); t = {q: v[k] for q, v in t.items()}
        for ft in P.A0: R[f"starlight tilt|{ft}"] = duel(t, ft, rng, P.SST, "tilt from starlight")
    P.save(R, S, "apf1_after_" + w)
if __name__ == "__main__": main(sys.argv[1])
