#!/usr/bin/env python3
"""CIA1 amendment A1, check A1-8 (AMENDMENT_A1.md, commit c0d1e01665): is the post hoc [CI](2-1) candidate confirmed by a second
line? CO(7-6), rest 806.651806 GHz, observed 269.108 GHz at z = 1.9975, in the neighbouring window of the same release
(spw29 cube; download approved by the owner in chat on 2026-11-28). Written and committed BEFORE the spw29 cube finished
downloading; no pixel of it had been read.

The rule, as frozen in A1-8: centre C1 (the continuum peak), radius 0.20", |v| <= 100 km/s about CO(7-6); per-pixel continuum =
median of this cube's channels more than 600 km/s from both lines (here: v > +600 km/s; [CI](2-1) lies at -1000 km/s, outside
this cube); noise from the off-source lattice. S/N >= 3: "CONFIRMED BY A SECOND LINE". Otherwise "NOT CONFIRMED BY CO(7-6)",
which does not say the candidate is false, because the line ratio is not fixed in advance.
"The same off-source lattice" is read, before the data, as BOTH lattices of this lane (the criteria's 38 px lattice, 196
positions, and A1-1's 19 px lattice, 980 positions): CONFIRMED needs S/N >= 3 on both.
Everything else printed here is information with no label: the literature-matched cell, the halves, a spectrum scan, 50 km/s
bins, the same 190-cell search with its own null, and the CO(7-6) to [CI](2-1) flux ratio.
    python3 -B cia1_co76.py SPW29_CUBE.fits CONT.fits
POST HOC, INFORMATIONAL. The governing result (CFG809: [CI](2-1) NOT DETECTED, NO SIDE 8 of 8) stands whatever this prints.
kappa = 1/2 FITTED; one disc excludes no model; no verdict word for any model; not theory closed."""
import os, sys, json, math
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(REPO, "campaign_fresh_gravity", "CFG942_alma_scoring_readiness"))
_ARGV = sys.argv[:]; sys.argv = [_ARGV[0]]; os.environ.pop("CFG942_KERNEL", None)
import cfg942_common as C
import cfg942_gs4 as G4
sys.argv = _ARGV
import cia1 as L1

NU_REST = 806.651806; NU0 = NU_REST / (1 + G4.Z_LINE)                      # CO(7-6), GHz
N_BYTES = 7018934400; HALF = 8.4
LATT = {"criteria lattice (38 px, 2.5-6.5\")": (38, 2.5, 6.5, 9), "A1-1 lattice (19 px, 2.0-7.0\")": (19, 2.0, 7.0, 19)}
SCAN = list(range(-400, 1201, 200)); BINS = list(range(-300, 300, 50))
LINES, CHECKS = [], []
def P(s=""): print(s, flush=True); LINES.append(str(s))
def check(name, ok, extra=""):
    CHECKS.append((name, bool(ok), extra)); P(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f": {extra}" if extra else "")); return bool(ok)


def main():
    cube, cont = [a for a in sys.argv[1:] if not a.startswith("--")]
    P("CIA1 A1-8: CO(7-6) in the spw29 cube at the position, velocity and aperture of the post hoc [CI](2-1) candidate. Amendment c0d1e01665.")
    P("The governing result (CFG809: [CI](2-1) NOT DETECTED, log M_gas < 11.20, NO SIDE 8 of 8) stands whatever this prints.")
    P("kappa = 1/2 FITTED; one disc excludes no model; no verdict word for any model; not theory closed.")
    sha = C.sha256_file(cube)
    ok = check("K1 spw29 cube size == archive listing; continuum sha256 == pinned", os.path.getsize(cube) == N_BYTES and C.sha256_file(cont) == L1.SHA_CONT, f"cube sha256 {sha}")
    q = C.Quiet(); C.verify_frozen(q); ok &= check("K1 harness's frozen-file and seal checks", not q.failed(), f"{len(q.checks) - len(q.failed())} of {len(q.checks)}")
    if not ok: save(dict(stopped=True)); sys.exit(2)
    snap0 = C.snapshot(); res = dict(cube_sha256=sha)

    hl, h = C._hdu(cube); hdr = h.header; info = C.header_info(hdr, hl); v = C._vaxis(info, NU0, 0.0)
    x0, x1, y0, y1, xcf, ycf = C._cut(hdr, info, G4.RA, G4.DEC, HALF); xc, yc = xcf - x0, ycf - y0; shp = (y1 - y0, x1 - x0)
    pix, beam = info["pix"], info["beam"]; bp = C.beam_pix(beam, pix); dv = float(abs(np.median(np.diff(v))))
    P(f"\n  OBJECT '{info['object']}'; DATATYPE {hdr.get('DATATYPE')}; pixel {pix:.4f}\"; beam {beam[0]:.3f} x {beam[1]:.3f}\"; dv {dv:.2f} km/s; "
      f"frequency {info['nu'].min():.4f} to {info['nu'].max():.4f} GHz; CO(7-6) at {NU0:.4f} GHz; velocity coverage {v.min():.0f} to {v.max():.0f} km/s")
    cov = check("C3 the cube covers |v| <= 300 km/s about CO(7-6) and has line-free channels beyond +600 km/s", v.min() <= -300 and v.max() >= 900)
    if not cov: save(res); sys.exit(1)
    kc = np.where(v > 600.0)[0]; contmed = C._cont_median(h, kc, y0, y1, x0, x1, block_bytes=64 * 2 ** 20).astype(np.float64)
    wins = {f"cell {W}@{v0:+d}": np.abs(v - v0) <= W for W, v0 in L1.CELLS}
    wins.update({f"scan {vc:+d}": np.abs(v - vc) <= 100 for vc in SCAN})
    wins.update({f"bin {b:+d}": (v >= b) & (v < b + 50) for b in BINS})
    wins.update({"half lo": (v >= -100) & (v < 0), "half hi": (v >= 0) & (v <= 100), "lit": np.abs(v) <= 124.0})
    names = list(wins); mem = np.array([wins[n] for n in names]); raw = np.zeros((len(names),) + shp); nch = mem.sum(axis=1)
    for k in np.where(mem.any(axis=0))[0]:
        ch = C._chan(h, k, y0, y1, x0, x1).astype(np.float64)
        for i in np.where(mem[:, k])[0]: raw[i] += ch
    hl.close(); raw *= dv; idx = {n: i for i, n in enumerate(names)}
    pm = raw - contmed[None] * (nch * dv)[:, None, None]                    # the rule's continuum subtraction, every window
    P(f"  box {shp[1]} x {shp[0]} px; continuum channels {len(kc)} (v > +600); windows {len(names)}; all pixels finite: {bool(np.isfinite(raw).all())}")

    im = C.load_image(cont, G4.RA, G4.DEC, HALF); img = im["img"]
    rC = C.radius_map(img.shape, im["xc"], im["yc"]) * im["pix"]
    t = np.where(rC <= G4.RE / G4.KPA, img, -np.inf); yp, xp = [int(a) for a in np.unravel_index(np.argmax(t), img.shape)]
    x1p, y1p = xc + (xp - im["xc"]), yc + (yp - im["yc"]); centres = [(xc, yc), (x1p, y1p)]
    masks = [[C.radius_map(shp, cx, cy) * pix <= r for r in L1.RADII] for cx, cy in centres]
    P(f"  C1 at ({(x1p - xc) * pix:+.3f}\", {(y1p - yc) * pix:+.3f}\") from C0 in this cube's box")

    def fluxes(maps, ci, ri, pos):
        ys, xs = np.nonzero(masks[ci][ri]); out = np.full((len(maps), len(pos)), np.nan)
        for pi, (dx, dy) in enumerate(pos):
            yy, xx = ys + dy, xs + dx
            if yy.min() < 0 or xx.min() < 0 or yy.max() >= shp[0] or xx.max() >= shp[1]: continue
            out[:, pi] = maps[:, yy, xx].sum(axis=1) / bp
        return out
    def sn(row):
        g = np.isfinite(row[1:]); s = float(np.std(row[1:][g], ddof=1)); return float(row[0]), s, float(row[0] / s)
    def lattice(step, rmin, rmax, n): return [(0, 0)] + [(i * step, j * step) for i in range(-n, n + 1) for j in range(-n, n + 1) if rmin <= math.hypot(i, j) * step * pix <= rmax]

    # ---- the rule --------------------------------------------------------------------------------------------------------------------
    P("\n=== A1-8 THE RULE: C1, radius 0.20\", |v| <= 100 km/s about CO(7-6), median continuum from v > +600 ===")
    ri2, ri3 = L1.RADII.index(0.20), L1.RADII.index(0.30); ic = idx["cell 100@+0"]; rule = {}
    for nm, (step, rmin, rmax, n) in LATT.items():
        pos = lattice(step, rmin, rmax, n); S, s, x = sn(fluxes(pm[[ic]], 1, ri2, pos)[0]); rule[nm] = dict(S=S, sigma=s, SN=x, n_off=len(pos) - 1)
        P(f"  {nm}: S dv {S:+.4f} Jy km/s, sigma {s:.4f} ({len(pos) - 1} positions), S/N {x:+.2f}")
    conf = all(d["SN"] >= 3 for d in rule.values())
    label = "CONFIRMED BY A SECOND LINE" if conf else "NOT CONFIRMED BY CO(7-6) (this does not say the [CI] candidate is false: the line ratio is not fixed in advance)"
    P(f"\n*** {label} ***  (post hoc; the governing result remains [CI](2-1) NOT DETECTED, NO SIDE)")
    res["rule"] = rule; res["label"] = label

    # ---- information -----------------------------------------------------------------------------------------------------------------
    pos = lattice(*LATT["A1-1 lattice (19 px, 2.0-7.0\")"])
    P("\n=== information (no label), A1-1 lattice ===")
    S, s, x = sn(fluxes(raw[[ic]], 1, ri2, pos)[0]); P(f"  the rule's cell with no continuum subtraction at all (the cube is a pipeline line product): S dv {S:+.4f}, sigma {s:.4f}, S/N {x:+.2f}")
    res["raw_cell"] = dict(S=S, sigma=s, SN=x)
    il = idx["lit"]; S, s, x = sn(fluxes(pm[[il]], 1, ri3, pos)[0]); P(f"  literature-matched cell (C1, 0.30\", |v| <= 124, {int(nch[il])} channels): S dv {S:+.4f}, sigma {s:.4f}, S/N {x:+.2f}"); res["lit"] = dict(S=S, sigma=s, SN=x)
    hv = [idx["half lo"], idx["half hi"]]; F = fluxes(pm[hv], 1, ri2, pos); res["halves"] = []
    for j, nm in enumerate(("[-100, 0)", "[0, +100]")):
        S, s, x = sn(F[j]); res["halves"].append(dict(half=nm, S=S, sigma=s, SN=x)); P(f"  half {nm}: S dv {S:+.4f}, sigma {s:.4f}, S/N {x:+.2f}")
    sc = [idx[f"scan {vc:+d}"] for vc in SCAN]; F = fluxes(pm[sc], 1, ri2, pos); res["scan"] = []
    P("  spectrum scan (C1, 0.20\", |v - vc| <= 100; windows beyond +600 lie inside the continuum sample and read low by construction):")
    for j, vc in enumerate(SCAN):
        S, s, x = sn(F[j]); res["scan"].append(dict(vc=vc, S=S, sigma=s, SN=x)); P(f"    vc {vc:+5d}: S dv {S:+.4f}, sigma {s:.4f}, S/N {x:+.2f}")
    bn = [idx[f"bin {b:+d}"] for b in BINS]; F = fluxes(pm[bn], 1, ri2, pos); res["bins"] = []
    P("  50 km/s bins (C1, 0.20\"): " + "; ".join(f"[{b:+d},{b + 50:+d}) {sn(F[j])[2]:+.1f}" for j, b in enumerate(BINS)))
    for j, b in enumerate(BINS): S, s, x = sn(F[j]); res["bins"].append(dict(lo=b, S=S, sigma=s, SN=x))
    cells = [idx[f"cell {W}@{v0:+d}"] for W, v0 in L1.CELLS]; SNa = np.full((2, len(L1.RADII), len(cells), len(pos)), np.nan)
    for ci in range(2):
        for ri in range(len(L1.RADII)):
            F = fluxes(pm[cells], ci, ri, pos); g = np.isfinite(F).all(axis=0); SNa[ci, ri] = F / np.std(F[:, 1:][:, g[1:]], axis=1, ddof=1)[:, None]
    g = np.isfinite(SNa).all(axis=(0, 1, 2)); T = np.max(SNa, axis=(0, 1, 2)); T0, Toff = float(T[0]), T[1:][g[1:]]
    bi = np.unravel_index(np.argmax(SNa[..., 0]), SNa[..., 0].shape); pg = (1 + int(np.sum(Toff >= T0))) / (1 + len(Toff))
    P(f"  the same 190-cell search on CO(7-6): largest S/N {T0:+.2f} at C{bi[0]}, radius {L1.RADII[bi[1]]:.2f}\", W {L1.CELLS[bi[2]][0]}, v0 {L1.CELLS[bi[2]][1]:+d}; "
      f"off-source ({len(Toff)}): median {np.median(Toff):.2f}, largest {Toff.max():.2f}; p_global {pg:.5f}")
    res["search"] = dict(T=T0, centre=int(bi[0]), radius=L1.RADII[bi[1]], W=L1.CELLS[bi[2]][0], v0=L1.CELLS[bi[2]][1], n_off=len(Toff), off_max=float(Toff.max()), p_global=pg)
    P("  aperture growth at C1, |v| <= 100: " + "; ".join(f"{r:.2f}\" {sn(fluxes(pm[[ic]], 1, ri, pos)[0])[0]:+.4f} (S/N {sn(fluxes(pm[[ic]], 1, ri, pos)[0])[2]:+.1f})" for ri, r in enumerate(L1.RADII)))
    try:
        a1 = json.load(open(os.path.join(HERE, "cia1_a1_results.json")))["A1_2"]["P"]; Sco = rule["A1-1 lattice (19 px, 2.0-7.0\")"]
        P(f"  flux ratio CO(7-6) / [CI](2-1) in the rule's cell: {Sco['S']:+.4f} / {a1['S']:+.4f} = {Sco['S'] / a1['S']:+.2f} (Jy km/s; [CI] from cia1_a1, mode P)")
        res["ratio_CO76_CI21"] = Sco["S"] / a1["S"]
    except Exception as e:
        P(f"  flux ratio not formed ({type(e).__name__})")
    check("K5 no frozen file changed during the run", snap0 == C.snapshot())
    res["checks"] = CHECKS; save(res); sys.exit(0)


def save(res):
    def js(o):
        if isinstance(o, (np.floating,)): return float(o)
        if isinstance(o, (np.integer,)): return int(o)
        if isinstance(o, (np.bool_,)): return bool(o)
        if isinstance(o, np.ndarray): return o.tolist()
        return str(o)
    json.dump(res, open(os.path.join(HERE, "cia1_co76_results.json"), "w"), indent=1, default=js)
    open(os.path.join(HERE, "cia1_co76.out"), "w").write("\n".join(LINES) + "\n")


if __name__ == "__main__":
    main()
