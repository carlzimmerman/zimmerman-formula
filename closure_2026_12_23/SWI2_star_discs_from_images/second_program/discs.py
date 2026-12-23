#!/usr/bin/env python3
"""SWI2, blind second program: star discs from the ring profiles, and their checks. No real speed is used. Choices: PLAN.md.
python3 -B discs.py build (writes galaxies.npz, discs.npz) | check
Information only. Adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED."""
import sys, os, csv, math
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.join(HERE, "..", "..", ".."); L10 = np.log10; OUT = []
def say(s=""): print(s, flush=True); OUT.append(s)
def save(name): open(os.path.join(HERE, name + ".out"), "w").write("\n".join(OUT) + "\nInformation only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt never pooled.\n")
def gsh():
    sys.path.insert(0, os.path.join(REPO, "closure_2026_12_22", "GSH1_gas_share_of_equal_discs")); import gsh1_edge as E
    E.S.__class__.__call__ = lambda self, s="": None; return E

VAR = ("main", "steep", "sky", "t1", "zlight", "light")   # star discs made for every galaxy with an image
SLOPE = dict(main=0.755, steep=1.155, sky=0.755, t1=1.5, light=0.0); SL36 = dict(main=0.2, steep=0.4, sky=0.2, t1=0.4, zlight=0.2, light=0.0)

def profile(P, i, up=0.0, band=1):
    """light of r (or z) and colour g - r along the long axis in arcsec, run on beyond the last good ring; up: sky raised by so many of its errors"""
    f, e, s, n = P["f"][i] - up * P["s"][i][:, None], P["e"][i], P["s"][i], P["n"][i]; a = P["am"][i] * P["pix"][i]; a26 = P["a26"][i] * P["pix"][i]; er = np.hypot(e, s[:, None]); seen = np.isfinite(f).all(0)
    bad = seen & ~((f[0] > 3 * er[0]) & (f[1] > 3 * er[1])) & (a > 0.25 * a26) | (a > 1.3 * a26); last = np.where(bad)[0][0] if bad.any() else len(a); k = np.where(seen & (np.arange(len(a)) < last) & (np.nan_to_num(f[:2]) > 0).all(0))[0]; aa, g, r = a[k], f[0, k], f[1, k]; out = aa[-1]
    c = -2.5 * L10(g / r); ec = 1.0857 * np.hypot(er[0, k] / g, er[1, k] / r); w = 1 / (ec ** 2 + 0.01 ** 2); W = np.convolve(w, np.ones(3), "same"); c = np.convolve(w * c, np.ones(3), "same") / W; ok = ec < 0.10
    if ok.any(): j = np.where(ok)[0][-1]; c[j + 1:] = c[j]
    c = np.clip(c, -0.3, 1.6); lt = r if band == 1 else np.maximum(f[2, k], 1e-9)
    q = aa >= 0.5 * out; b = np.polyfit(aa[q], np.log(np.maximum(r[q], 1e-12)), 1)[0] if q.sum() > 2 else -3 / out; h = min(max(-1 / b if b < 0 else out / 2, out / 15), out / 2)
    x = np.linspace(out, out + 6 * h, 60)[1:]; return dict(a=np.concatenate([aa, x]), l=np.concatenate([lt, lt[-1] * np.exp(-(x - out) / h)]), c=np.concatenate([c, np.full(len(x), c[-1])]), out=out, h=h, a26=a26, seen=len(aa))
def dens(q, slope): return q["l"] * 10 ** (slope * q["c"])
def zsound(P, i):
    """z light of the northern survey is eaten away by its own sky step: is r - z at 0.6 to 0.9 a26 like that at 0.2 to 0.4?"""
    a = P["am"][i] / P["a26"][i]; f = P["f"][i]; m = lambda lo, hi: [np.nanmean(f[j][(a > lo) & (a < hi)]) for j in (1, 2)]; (r1, z1), (r2, z2) = m(.2, .4), m(.6, .9); return z1 > 0 and z2 > 0 and abs(2.5 * math.log10((z2 / r2) / (z1 / r1))) < 0.3
def half_mass(a, s):
    x = np.linspace(0, a[-1], 4001); m = np.cumsum(np.interp(x, a, s) * x); return np.interp(0.5 * m[-1], m, x)
def v2(E, R, a, s, eps=0.02):
    """V^2 of the thin disc, scaled so that its mass is 1"""
    v, m = E.P.disc_v2(np.atleast_1d(R), a, s, eps); return v / m

def build():
    E = gsh(); D = {}; mk0 = E.mk
    def mk(n, D_, *a): g = mk0(n, D_, *a); D[n] = D_; return g
    E.mk = mk; T = E.atlas(); M = E.P.meta(); G = E.prep(E.sparc()); [D.__setitem__(g["n"], M[g["n"]]["D"]) for g in G]; nS = len(G); G += E.prep(E.apertif(T) + E.wallaby(T)); P = dict(np.load(os.path.join(HERE, "phot.npz"))); ix = {str(n): i for i, n in enumerate(P["name"])}
    ra, de = np.array([t["ra"] for t in T]), np.array([t["dec"] for t in T]); C = list(csv.DictReader(open(os.path.join(HERE, "..", "swi2_targets.csv"))))
    n, m = len(G), max(len(g["r"]) for g in G); S = {k: np.zeros((n, m)) for k in ("r", "V", "eV", "st", "gs", "sb")}; S["ok"] = np.zeros((n, m), bool); S["i"] = np.zeros((n, m), bool); st = np.full((len(VAR), n, m), 0.0); im36 = np.zeros((n, m)); size = np.full(n, np.nan); s36 = np.full(n, np.nan); dm = np.full(n, np.nan); grid = np.zeros((len(VAR), n, 60)); rg = np.zeros((n, 60)); img = np.zeros(n, bool); zok = np.zeros(n, bool); info = np.full((n, 5), np.nan); imst = {v: np.zeros((n, m)) for v in VAR}; Reff = np.full(n, np.nan); smain = np.full((n, 2), np.nan)
    reff = {}
    for l in open(os.path.join(E.P.DATA, "SPARC_Lelli2016c.mrt")):
        q = l.split()
        if len(q) >= 18:
            try: reff.setdefault(q[0], float(q[9]))
            except ValueError: pass
    for a, g in enumerate(G):
        k = len(g["r"]); S["ok"][a, :k] = True; S["i"][a, :k] = g["i"]
        for q in ("r", "V", "eV", "st", "gs"): S[q][a, :k] = g[q]
        kpc = D[g["n"]] * 1e3 / 206264.8; i = ix.get(g["n"]); sp = a < nS; r = g["r"]
        for v in range(len(VAR)): st[v, a, :k] = g["st"]
        rg[a] = np.geomspace(r[0] / 1.6, r[-1] * 1.6, 60)
        if sp:
            Reff[a] = reff[g["n"]]; d = np.loadtxt(os.path.join(E.P.DATA, "sparc_data", g["n"] + "_rotmod.dat"), ndmin=2); d = d[(d[:, 0] > 0) & (d[:, 1] > 0)]; sb = 0.5 * d[:, 6] + 0.7 * d[:, 7]; assert len(sb) == k
            S["sb"][a, :k] = sb
        if i is None or P["miss"][i] > 0.02: continue
        img[a] = True; zok[a] = zsound(P, i); base = profile(P, i); sk = profile(P, i, 1.0); zz = profile(P, i, 0.0, 2); info[a] = (base["out"] / base["a26"], base["h"] / base["a26"], base["out"] * kpc / r[-1], P["ba"][i], float(C[i]["pixscale"]))
        j = int(np.argmin(np.hypot((ra - float(C[i]["ra"])) * math.cos(math.radians(float(C[i]["dec"]))), de - float(C[i]["dec"])))); t = T[j]
        x = np.linspace(0, base["a26"], 2001); f = np.interp(x, base["a"], base["l"]) * x; fl = f.sum() * (x[1] - x[0]) * 2 * math.pi * P["ba"][i] / 0.262 ** 2; dm[a] = -2.5 * L10(fl / t["fr"]) if t["fr"] > 0 else np.nan
        for v, name in enumerate(VAR):
            q = sk if name == "sky" else zz if name == "zlight" else base; s = dens(q, 0.004 if name == "zlight" else SLOPE[name]); u = g["Ms"] * v2(E, r, q["a"] * kpc, s); imst[name][a, :k] = u
            if name in ("main", "sky"): smain[a, 0 if name == "main" else 1] = half_mass(q["a"], s) * kpc / 1.678
            if not sp: st[v, a, :k] = u; grid[v, a] = g["Ms"] * v2(E, rg[a], q["a"] * kpc, s)
            elif name != "light":   # SPARC: infrared disc times the change made by the colour
                c = 10 ** (SL36[name] * np.interp(r / kpc, q["a"], q["c"])); rr = np.concatenate([r, r[-1] + np.arange(1, 5) * max(r[-1] - r[-2], 0.1 * r[-1])]) if len(r) > 1 else r; tail = sb[-1] * np.exp(-(rr[k:] - r[-1]) / g["Rd"]); s0 = np.concatenate([sb, tail]); s1 = s0 * np.concatenate([c, np.full(len(rr) - k, c[-1])]); s0, s1 = np.maximum(s0, 1e-6), np.maximum(s1, 1e-6); va, vb = v2(E, r, rr, s0), v2(E, r, rr, s1); st[v, a, :k] = g["st"] * np.clip(np.where((va > 0) & (vb > 0), vb / np.where(va > 0, va, 1), 1.0), 0.5, 2.0)
        size[a] = smain[a, 0]
    for q in ("r", "V"): S[q] = np.where(S["ok"], S[q], 1.0)
    for q in ("Ms", "Mg", "Rd", "x", "mb"): S[q] = np.array([float(g[q]) for g in G])
    np.savez(os.path.join(HERE, "galaxies.npz"), n=np.array([str(g["n"]) for g in G]), src=np.array([g["src"] for g in G]), last=S["ok"].sum(1) - 1, D=np.array([D[g["n"]] for g in G]), Reff=Reff, **S)
    np.savez(os.path.join(HERE, "discs.npz"), var=np.array(VAR), st=st, grid=grid, rg=rg, img=img, zok=zok, size=size, sizesky=smain[:, 1], dm=dm, info=info, **{"im_" + v: imst[v] for v in VAR})
    print("written;", nS, "SPARC,", n - nS, "fresh; with an image", img[:nS].sum(), img[nS:].sum(), "sound z light", zok[:nS].sum(), zok[nS:].sum())

def lean(y, x, mb):
    """robust slope of y on gas share at like mass, and its redraw error"""
    import meas as Z; X = Z.design(x, mb); b = Z.huber(X, y[None])[0, 0]; ix = np.random.default_rng(4).integers(0, len(y), (300, len(y))); return b, Z.huber(X[ix], y[ix])[:, 0].std()
def pull(st, S, a):
    """log of the stars' own pull at the edge less that inside (weighing rings, by their weight)"""
    w = S["i"] / ((S["eV"] / S["V"] / math.log(10)) ** 2 + 0.0009); l = L10(np.maximum(st, 1.0)); return l[a, S["last"]] - (w * l).sum(1) / w.sum(1)
def check():
    E = gsh(); S = dict(np.load(os.path.join(HERE, "galaxies.npz"))); K = dict(np.load(os.path.join(HERE, "discs.npz"))); sp = S["src"] == "SPARC"; img = K["img"]; a = np.arange(len(sp)); q_ = lambda v, d=3: "/".join(f"{z:+.{d}f}" for z in np.percentile(v[np.isfinite(v)], (16, 50, 84))); half = lambda v: 0.5 * np.diff(np.percentile(v[np.isfinite(v)], (16, 84)))[0]
    R = np.linspace(0.3, 12, 40); g = np.linspace(0, 20, 300); v, m = E.P.disc_v2(R, g, np.exp(-g), 0.02); z = abs(0.5 * L10(v / m / E.P.exp_v2(R, 1.0, 1.0))); say(f"thin disc from rings against the formula for an exponential one, largest difference in dex of speed: {z.max():.4f} from 0.3 scales out, {z[R >= 1].max():.4f} from 1 scale out")
    k = sp & img; s = L10(K["size"] / S["Rd"])[k]; say(f"SIZES, {k.sum()} SPARC galaxies with an image, dex, 16/50/84: half-mass axis / 1.678 against the infrared disc length {q_(s)}, scatter {half(s):.3f}; half-mass axis against infrared half-light radius {q_(L10(K['size'] * 1.678 / S['Reff'])[k])}, scatter {half(L10(K['size'] * 1.678 / S['Reff'])[k]):.3f}"); b, e = lean(s, S["x"][k], S["mb"][k]); say(f"  lean of that size ratio with gas share {b:+.3f} +- {e:.3f}")
    inc = K["info"][:, 3]; t = k & (inc > 0.3); s = L10(K["size"] / S["Rd"])[t]; say(f"  axis ratio above 0.3 only, {t.sum()}: {q_(s)}, scatter {half(s):.3f}")
    t = ~sp & img; s = L10(K["size"] / S["Rd"])[t]; b, e = lean(s, S["x"][t], S["mb"][t]); say(f"  fresh, {t.sum()}: measured size against the one SWI1 used {q_(s)}, scatter {half(s):.3f}; lean with gas share {b:+.3f} +- {e:.3f}")
    d = K["dm"]; [say(f"TOTAL r LIGHT inside a26, mine less the atlas, mag, {lab}: {q_(d[z])}, scatter {half(d[z]):.3f}; off by more than 0.2: {int((abs(d[z]) > 0.2).sum())}; no atlas value {int(np.isnan(d[z]).sum())}") for lab, z in (("fresh", ~sp & img), ("SPARC", k))]
    y = pull(K["im_main"], S, a) - pull(S["st"], S, a); [say(f"PULL of the stars, edge against inside, {lab}: {q_(y[z])}, scatter {half(y[z]):.3f}; lean with gas share {'%+.3f +- %.3f' % lean(y[z], S['x'][z], S['mb'][z])}") for lab, z in (("image less infrared, SPARC", k), ("image less infrared, SPARC, axis ratio above 0.3", k & (inc > 0.3)), ("image less SWI1's disc, fresh", ~sp & img))]
    for nm in ("steep", "sky", "light", "zlight"):
        for lab, z in (("SPARC", k), ("fresh", ~sp & img)): z = z & (K["zok"] if nm == "zlight" else True); y = pull(K["st"][list(K["var"]).index(nm)], S, a) - pull(K["st"][0], S, a); say(f"  star disc '{nm}' less main, {lab} ({z.sum()}): {q_(y[z])}, lean {'%+.3f +- %.3f' % lean(y[z], S['x'][z], S['mb'][z])}")
    i = K["info"]; say(f"last good ring over a26: {q_(i[img, 0], 2)}; outer scale over a26 {q_(i[img, 1], 2)}; last good ring over the last ring of the curve, fresh {q_(i[~sp & img, 2], 2)}, SPARC {q_(i[k, 2], 2)}"); say(f"z light: sound in {K['zok'][~sp].sum()} of {img[~sp].sum()} fresh and {K['zok'][sp].sum()} of {k.sum()} SPARC galaxies; in the rest the survey's own sky step ate the outer light"); save("discs_check")
if __name__ == "__main__": {"build": build, "check": check}[sys.argv[1]]()
