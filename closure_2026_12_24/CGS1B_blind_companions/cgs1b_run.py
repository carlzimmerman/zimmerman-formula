#!/usr/bin/env python3
"""CGS1B steps 4 and 5: b, its three errors, the words, the counted and shown rows.
python3 -B cgs1b_run.py main canonical|alt       python3 -B cgs1b_run.py rows canonical|alt k n
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, json; sys.dont_write_bytecode = True
import numpy as np, cgs1b_lib as L, cgs1b_forecast as F
from cgs1b_checks import shuffle_x
PAGE = dict(law=(.016, .014), lensing=(-.045, .014), moster=(-.059, .014), behroozi=(-.052, .014)); HAL = ("lensing", "moster", "behroozi"); ALL = ("law",) + HAL
read = lambda t: .91 * t + .012
readmine = lambda t: .78 * t
E0 = json.load(open(os.path.join(L.HERE, "cgs1b_forecast.json")))
END = "\nInformation only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.\n"
def word(b, e, fc, er):
    z = {k: (b - fc[k]) / np.hypot(e, er[k]) for k in fc}; g = lambda k: "FITS" if abs(z[k]) <= 2 else "STRAINED" if abs(z[k]) <= 3 else "BREAKS"
    law, hal = abs(z["law"]) <= 2, [k for k in HAL if abs(z[k]) <= 2]
    if not law and z["law"] < 0 and hal: w = "THE PULL GOES WITH THE STARS" + (", strict" if abs(z["law"]) > 3 else "")
    elif law and not hal: w = "THE EDGES WERE MISREAD" + (", strict" if all(abs(z[k]) > 3 for k in HAL) else "")
    elif law and hal: w = "CANNOT TELL"
    else: w = "NEITHER"
    return w, {k: (round(float(z[k]), 2), g(k)) for k in z}
_D = {}
def dens(**kw):
    k = json.dumps(kw, sort_keys=True)
    if k not in _D: _D[k] = F.density(L.hosts(lo=7.5, hi=12.5, **kw)[0])
    return _D[k]
def errors(h, f, mk, rng, n, cubes=True, comp_only=False):
    """mk(h) makes the fit for hosts with these x; spreads of b under redraws of hosts, of 40 Mpc cubes, and under shuffles"""
    N = len(h["mb"]); nb = f.ib; i = f.i; o = {}
    o["hosts"] = [f.run(rng.poisson(1, N)[i].astype(float))[nb] for _ in range(n)]
    if cubes:
        q = np.floor(h["U"] * h["D"][:, None] / 40.).astype(int); q = np.unique(q, axis=0, return_inverse=True)[1].ravel()
        o["cubes"] = [f.run(rng.poisson(1, q.max() + 1)[q][i].astype(float))[nb] for _ in range(n)]
    o["shuffle"] = []
    for _ in range(n):
        if comp_only: u = np.unique(i); x = h["x"].copy(); x[u] = shuffle_x(dict(mb=h["mb"][u], x=h["x"][u]), rng)
        else: x = shuffle_x(h, rng)
        o["shuffle"].append(mk(dict(h, x=x)).like(f).run()[nb])
    return {k: float(np.std(v)) for k, v in o.items()}, o
def one(foot, rng, n=60, skw={}, fkw={}, sel=None, cubes=False):
    h, c = L.hosts(**skw); s = None if sel is None else sel(h, c); mk = lambda hh: L.setup(hh, c, foot, sel=s, win=skw.get("win", 1000.), **fkw); f = mk(h); p = f.run(tol=1e-5); nb = f.ib
    cc = c if s is None else dict(h=c["h"][s], R=c["R"][s]); own = L.inner(h, cc["h"], cc["R"], np.log10(L.law_s(h["mb"][cc["h"]], cc["R"], foot))); curv = float(np.sqrt(f.hess(p)[nb, nb])); sp, raw = errors(h, f, mk, rng, n, cubes)
    fc = F.table(h, cc, foot, dens(**{k: v for k, v in skw.items() if k in ("snr", "tel", "optical", "lone", "margin")}), models=F.MODELS); fl = 1 / (1 + np.exp(-p[len(p) - f.nc:]))
    return dict(b=float(p[nb]), own=own, cmp=float(p[nb] + own), curv=curv, spread=sp, err=max(list(sp.values()) + [curv]), true=fc, n=len(cc["h"]), hosts=len(np.unique(cc["h"])), floor=float(fl[f.c].mean())), f, h, c, raw, p
FERR = lambda foot: {k: E0[foot]["err"][k] for k in ALL}
def judge(r, foot, how=read): return word(r["cmp"], r["err"], {k: how(r["true"][k]) for k in ALL}, FERR(foot))
S = lambda **k: dict(skw=k)
K = lambda **k: dict(fkw=k)
ROWS = [("companions beyond 1.5 arcmin", S(sep=1.5)), ("companions beyond 4 arcmin", S(sep=4.)), ("lone within 300 kpc", S(lone=300.)), ("lone within 700 kpc", S(lone=700.)), ("lone margin 0.3 dex", S(margin=.3)), ("lone margin 0.7 dex", S(margin=.7)),
        ("signal to noise 5", S(snr=5.)), ("signal to noise 10", S(snr=10.)), ("window 700 km/s", S(win=700.)), ("window 1500 km/s", S(win=1500.)), ("out to 200 kpc", S(rout=200.)), ("out to 400 kpc", S(rout=400.)), ("FASHI alone", S(tel=0)), ("hosts with optical redshift", S(optical=True)),
        ("15 km/s of error", K(err=15.)), ("40 km/s of error", K(err=40.)), ("one weight per host", K(perhost=True)), ("one floor share per ring", K(ringonly=True)), ("level and slope with mass", K(linear=True)), ("slope with distance added", K(dist=True))]
desi = lambda c: (c["bits"] & 10) > 0
sdss = lambda c: (c["bits"] & 16) > 0
def gr(h): return h["a_g"] - h["a_r"] - 1.049 * h["a_ebv"]
def half(q, up): return lambda h, c: (q(h)[c["h"]] >= np.median(q(h)[c["h"]])) == up
SHOWN = [("30 to 150 kpc", lambda h, c: c["R"] < 150), ("150 to 300 kpc", lambda h, c: c["R"] >= 150), ("near half", half(lambda h: h["D"], False)), ("far half", half(lambda h: h["D"], True)), ("ordinary mass below 10^10.5", lambda h, c: h["mb"][c["h"]] < 10.5), ("ordinary mass above 10^10.5", lambda h, c: h["mb"][c["h"]] >= 10.5),
         ("blue discs, g - r below 0.6", lambda h, c: gr(h)[c["h"]] < .6), ("companions in DESI", lambda h, c: desi(c)), ("companions in SDSS", lambda h, c: sdss(c))]
def main(foot, say):
    r, f, h, c, raw, p = one(foot, np.random.default_rng(2024), n=200, cubes=True); w, z = judge(r, foot)
    say(f"CGS1B [{foot}]: {r['n']} companions of {r['hosts']} hosts; b = {r['b']:+.4f}, slope of log s0 {r['own']:+.4f}, to compare {r['cmp']:+.4f}"); say("  errors:", {k: round(v, 4) for k, v in r["spread"].items()}, f"curvature {r['curv']:.4f}; taken {r['err']:.4f}"); say("  levels a by mass step", p[:f.nb].round(3)); say("  my forecasts read", {k: round(read(v), 4) for k, v in r["true"].items()})
    say(f"  WORD (my forecasts, page's line): {w}", z); wm, zm = judge(r, foot, readmine); say(f"  beside it, my own reading line: {wm}", zm); wp, zp = word(r["cmp"], r["err"], {k: v[0] for k, v in PAGE.items()}, {k: v[1] for k, v in PAGE.items()}); say(f"  beside it, the page's forecasts: {wp}", zp)
    say("  calm-charge form, eta 2, page's readings -0.027 / -0.031 (for information):", [round(float((r["cmp"] - v) / np.hypot(r["err"], .014)), 2) for v in (-.027, -.031)]); e2, _ = errors(h, f, lambda hh: L.setup(hh, c, foot), np.random.default_rng(9), 100, cubes=False, comp_only=True); say(f"  shuffles only among hosts that have companions: {e2['shuffle']:.4f}")
    r.update(word=w, z=z, word_mine=wm, z_mine=zm, word_page=wp, z_page=zp); json.dump(r, open(os.path.join(L.HERE, f"cgs1b_main_{foot}.json"), "w"), indent=1)
def rows(foot, k, n, say):
    J = {}; todo = [(a, b, "counted") for a, b in ROWS] + [(a, dict(sel=b), "shown") for a, b in SHOWN]
    for j, (lab, kw, kind) in enumerate(todo):
        if j % n != k: continue
        r = one(foot, np.random.default_rng(300 + j), **kw)[0]; w, z = judge(r, foot); wm = judge(r, foot, readmine)[0]; J[lab] = dict(r, word=w, z=z, word_mine=wm, kind=kind)
        say(f"[{foot}] {kind:7s} {lab:29s} n {r['n']:6d} b {r['cmp']:+.4f} +- {r['err']:.4f} | law {read(r['true']['law']):+.3f} z {z['law'][0]:+.1f}; lens {z['lensing'][0]:+.1f} mos {z['moster'][0]:+.1f} beh {z['behroozi'][0]:+.1f} | {w} | my line: {wm}")
    json.dump(J, open(os.path.join(L.HERE, f"cgs1b_rows_{foot}_{k}of{n}.json"), "w"), indent=1)
if __name__ == "__main__":
    mode, foot = sys.argv[1:3]; out = []; say = lambda *a: (print(*a, flush=True), out.append(" ".join(map(str, a))))
    if mode == "main": main(foot, say); name = f"cgs1b_main_{foot}.out"
    else: k, n = map(int, sys.argv[3:5]); rows(foot, k, n, say); name = f"cgs1b_rows_{foot}_{k}of{n}.out"
    open(os.path.join(L.HERE, name), "w").write("\n".join(out) + END)
