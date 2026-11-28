#!/usr/bin/env python3
"""CIA1 amendment A1 (AMENDMENT_A1.md, commit c0d1e01665): checks on the post hoc candidate of run 2, fixed before this script
was written. POST HOC, INFORMATIONAL. The governing result (CFG809: NOT DETECTED, log M_gas < 11.20, NO SIDE 8 of 8) stands.
    python3 -B cia1_a1.py CUBE.fits CONT.fits
kappa = 1/2 FITTED; one disc excludes no model; no verdict word for any model; not theory closed."""
import os, sys, json, math
from collections import Counter
sys.dont_write_bytecode = True
import numpy as np
from scipy.integrate import quad
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(REPO, "campaign_fresh_gravity", "CFG942_alma_scoring_readiness"))
_ARGV = sys.argv[:]; sys.argv = [_ARGV[0]]; os.environ.pop("CFG942_KERNEL", None)
import cfg942_common as C
import cfg942_gs4 as G4
sys.argv = _ARGV
import cia1 as L1                                                           # constants only (RADII, CELLS, hashes, DUST_FWHM, RG_DUST)

STEP, RMIN, RMAX, HALF = 19, 2.0, 7.0, 8.4
CAND = dict(r=0.20, W=100, v0=0)
SCAN = list(range(-1400, 201, 200)); WLIT = 124.0; FRAC_LINE = math.erf(100.0 / (math.sqrt(2) * 248.0 / 2.3548200450309493))
LINES, CHECKS = [], []
def P(s=""): print(s, flush=True); LINES.append(str(s))
def check(name, ok, extra=""):
    CHECKS.append((name, bool(ok), extra)); P(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f": {extra}" if extra else "")); return bool(ok)
def lgm(S, X=1.9e-5, T=25.0): return math.log10(C.mgas_ci21(S, G4.Z_LINE, G4.NU_OBS, X=X, T=T)) if S > 0 else float("nan")


def main():
    cube, cont = [a for a in sys.argv[1:] if not a.startswith("--")]
    P("CIA1 amendment A1: checks on the post hoc candidate (mode P, C1, radius 0.20\", |v| <= 100 km/s). Amendment c0d1e01665.")
    P("The governing result (CFG809: NOT DETECTED, log M_gas < 11.20, NO SIDE 8 of 8) stands whatever this prints.")
    P("kappa = 1/2 FITTED; one disc excludes no model; no verdict word for any model; not theory closed.")
    ok = check("K1 cube and continuum sha256 == pinned", C.sha256_file(cube) == L1.SHA_CUBE and C.sha256_file(cont) == L1.SHA_CONT)
    q = C.Quiet(); C.verify_frozen(q); ok &= check("K1 harness's frozen-file and seal checks", not q.failed(), f"{len(q.checks) - len(q.failed())} of {len(q.checks)}")
    if not ok: save(dict(stopped=True)); sys.exit(2)
    snap0 = C.snapshot(); res = {}

    # ---- one pass over the cube: every window this amendment needs -----------------------------------------------------------------
    hl, h = C._hdu(cube); hdr = h.header; info = C.header_info(hdr, hl); v = C._vaxis(info, G4.NU_OBS, 0.0)
    x0, x1, y0, y1, xcf, ycf = C._cut(hdr, info, G4.RA, G4.DEC, HALF); xc, yc = xcf - x0, ycf - y0; shp = (y1 - y0, x1 - x0)
    pix, beam = info["pix"], info["beam"]; bp = C.beam_pix(beam, pix); dv = float(abs(np.median(np.diff(v))))
    kc = C._cont_channels(v, G4.VCONT, np.inf); contmed = C._cont_median(h, kc, y0, y1, x0, x1, block_bytes=64 * 2 ** 20).astype(np.float64)
    wins = {f"cell {W}@{v0:+d}": np.abs(v - v0) <= W for W, v0 in L1.CELLS}
    wins.update({f"scan {vc:+d}": np.abs(v - vc) <= 100 for vc in SCAN})
    wins.update({"half lo": (v >= -100) & (v < 0), "half hi": (v >= 0) & (v <= 100), "lit": np.abs(v) <= WLIT})
    names = list(wins); mem = np.array([wins[n] for n in names]); raw = np.zeros((len(names),) + shp); nch = mem.sum(axis=1)
    for k in np.where(mem.any(axis=0))[0]:
        ch = C._chan(h, k, y0, y1, x0, x1).astype(np.float64)
        for i in np.where(mem[:, k])[0]: raw[i] += ch
    hl.close(); raw *= dv
    idx = {n: i for i, n in enumerate(names)}
    def pmap(n): return raw[idx[n]] - contmed * nch[idx[n]] * dv
    P(f"\n  box {shp[1]} x {shp[0]} px; dv {dv:.2f} km/s; windows read {len(names)}; all pixels finite: {bool(np.isfinite(raw).all())}")

    im = C.load_image(cont, G4.RA, G4.DEC, HALF); img = im["img"]; bpc = C.beam_pix(im["beam"], im["pix"])
    rC = C.radius_map(img.shape, im["xc"], im["yc"]) * im["pix"]
    t = np.where(rC <= G4.RE / G4.KPA, img, -np.inf); yp, xp = [int(a) for a in np.unravel_index(np.argmax(t), img.shape)]
    x1p, y1p = xc + (xp - im["xc"]), yc + (yp - im["yc"])
    centres = [(xc, yc), (x1p, y1p)]
    masks = [[C.radius_map(shp, cx, cy) * pix <= r for r in L1.RADII] for cx, cy in centres]
    offs = [(i * STEP, j * STEP) for i in range(-19, 20) for j in range(-19, 20) if RMIN <= math.hypot(i, j) * STEP * pix <= RMAX]
    pos = [(0, 0)] + offs
    P(f"  C1 at ({(x1p - xc) * pix:+.3f}\", {(y1p - yc) * pix:+.3f}\") from C0; denser lattice: {len(offs)} off-source positions, step {STEP} px, {RMIN}\" to {RMAX}\"")

    def fluxes(maps, ci, ri, sub_cont=None):
        """aperture fluxes of a stack of maps at the target and every off position; sub_cont = per-map channel counts for mode E"""
        ys, xs = np.nonzero(masks[ci][ri]); out = np.full((len(maps), len(pos)), np.nan)
        for pi, (dx, dy) in enumerate(pos):
            yy, xx = ys + dy, xs + dx
            if yy.min() < 0 or xx.min() < 0 or yy.max() >= shp[0] or xx.max() >= shp[1]: continue
            out[:, pi] = maps[:, yy, xx].sum(axis=1) / bp
            if sub_cont is not None: out[:, pi] -= img[yy, xx].sum() / bpc * sub_cont * dv
        return out
    def sn(row):
        g = np.isfinite(row[1:]); s = float(np.std(row[1:][g], ddof=1)); return float(row[0]), s, float(row[0] / s), row[1:][g] / s

    # ---- A1-1 denser null over the same 190 cells (mode P) ---------------------------------------------------------------------------
    P("\n=== A1-1 denser null (mode P, 2 centres x 5 radii x 19 cells) ===")
    cells = [f"cell {W}@{v0:+d}" for W, v0 in L1.CELLS]; pstack = np.array([pmap(n) for n in cells])
    SN = np.full((2, len(L1.RADII), len(cells), len(pos)), np.nan)
    for ci in range(2):
        for ri in range(len(L1.RADII)):
            F = fluxes(pstack, ci, ri); good = np.isfinite(F).all(axis=0); sig = np.std(F[:, 1:][:, good[1:]], axis=1, ddof=1)
            SN[ci, ri] = F / sig[:, None]
    good = np.isfinite(SN).all(axis=(0, 1, 2)); T = np.max(SN, axis=(0, 1, 2)); T0, Toff = float(T[0]), T[1:][good[1:]]
    bi = np.unravel_index(np.argmax(SN[..., 0]), SN[..., 0].shape); pg = (1 + int(np.sum(Toff >= T0))) / (1 + len(Toff))
    P(f"  target maximum S/N {T0:+.2f} at C{bi[0]}, radius {L1.RADII[bi[1]]:.2f}\", W {L1.CELLS[bi[2]][0]}, v0 {L1.CELLS[bi[2]][1]:+d}")
    P(f"  the same maximum at {len(Toff)} off-source positions: median {np.median(Toff):.2f}, 99th percentile {np.percentile(Toff, 99):.2f}, largest {Toff.max():.2f}; at or above the target: {int(np.sum(Toff >= T0))}")
    a11 = check("A1-1 p_global <= 0.01 with the denser null", pg <= 0.01, f"p_global = {pg:.5f}")
    same_cell = (bi[0] == 1 and abs(L1.RADII[bi[1]] - CAND["r"]) < 1e-9 and L1.CELLS[bi[2]] == (CAND["W"], CAND["v0"]))
    P(f"  the maximum is {'the same cell as run 2' if same_cell else 'NOT the cell run 2 named'}")
    res["A1_1"] = dict(T=T0, cell=dict(centre=int(bi[0]), radius=L1.RADII[bi[1]], W=L1.CELLS[bi[2]][0], v0=L1.CELLS[bi[2]][1]), n_off=len(Toff), off_median=float(np.median(Toff)),
                       off_p99=float(np.percentile(Toff, 99)), off_max=float(Toff.max()), p_global=pg, same_cell=bool(same_cell))

    # ---- A1-2 / A1-3 / A1-4 / A1-6 at the candidate aperture ---------------------------------------------------------------------------
    ri2, ri3 = L1.RADII.index(0.20), L1.RADII.index(0.30); ic = idx["cell 100@+0"]
    Sp, sp, snp, _ = sn(fluxes(np.array([pmap("cell 100@+0")]), 1, ri2)[0])
    Se, se, sne, _ = sn(fluxes(raw[[ic]], 1, ri2, nch[[ic]])[0])
    P("\n=== A1-2 the candidate cell under both continuum subtractions ===")
    P(f"  mode P: S dv {Sp:+.4f}, sigma {sp:.4f}, S/N {snp:+.2f}    mode E: S dv {Se:+.4f}, sigma {se:.4f}, S/N {sne:+.2f}    (continuum removed by E in this cell: {Sp - Se + 0:+.4f} more than P)")
    res["A1_2"] = dict(P=dict(S=Sp, sigma=sp, SN=snp), E=dict(S=Se, sigma=se, SN=sne))

    P("\n=== A1-3 spectrum scan (mode E, C1, 0.20\", nine windows of |v - vc| <= 100 km/s) ===")
    sc = [idx[f"scan {vc:+d}"] for vc in SCAN]; F = fluxes(raw[sc], 1, ri2, nch[sc]); scan = []
    for j, vc in enumerate(SCAN):
        S, s, x, _ = sn(F[j]); scan.append(dict(vc=vc, S=S, sigma=s, SN=x)); P(f"    vc {vc:+5d}: S dv {S:+.4f}, sigma {s:.4f}, S/N {x:+.2f}")
    z0 = next(d for d in scan if d["vc"] == 0); others = [d for d in scan if d["vc"] != 0]
    a13 = check("A1-3 the vc = 0 window is the largest and no other window has |S/N| >= 4", z0["SN"] == max(d["SN"] for d in scan) and all(abs(d["SN"]) < 4 for d in others),
                f"vc 0: {z0['SN']:+.2f}; largest other |S/N| {max(abs(d['SN']) for d in others):.2f}")
    res["A1_3"] = scan

    P("\n=== A1-4 halves (mode E, C1, 0.20\") ===")
    hv = [idx["half lo"], idx["half hi"]]; F = fluxes(raw[hv], 1, ri2, nch[hv]); halves = []
    for j, nm in enumerate(("[-100, 0)", "[0, +100]")):
        S, s, x, _ = sn(F[j]); halves.append(dict(half=nm, S=S, sigma=s, SN=x, nch=int(nch[hv[j]]))); P(f"    {nm}: {int(nch[hv[j]])} channels, S dv {S:+.4f}, sigma {s:.4f}, S/N {x:+.2f}")
    a14 = check("A1-4 both halves positive and each S/N >= 2", all(d["SN"] >= 2 for d in halves))
    res["A1_4"] = halves

    P("\n=== A1-5 position (mode P map of |v| <= 100) ===")
    m = pmap("cell 100@+0"); rr = C.radius_map(shp, x1p, y1p) * pix; sel = (rr <= 0.30) & (m > 0); yy, xx = np.nonzero(sel); w = m[sel]
    cx, cy = float((w * xx).sum() / w.sum()), float((w * yy).sum() / w.sum()); dpos = math.hypot(cx - x1p, cy - y1p) * pix
    pk = np.unravel_index(np.argmax(np.where(rr <= 0.30, m, -np.inf)), shp); dpk = math.hypot(pk[1] - x1p, pk[0] - y1p) * pix
    a15 = check("A1-5 centroid of the positive pixels within 0.30\" of C1 lies within 0.10\" of C1", dpos <= 0.10, f"centroid offset {dpos:.3f}\"; brightest pixel {dpk:.3f}\" from C1")
    res["A1_5"] = dict(centroid_offset=dpos, peak_offset=dpk)

    P("\n=== A1-6 literature-matched cell (C1, 0.30\", |v| <= 124 km/s; one reading; no label) ===")
    il = idx["lit"]; Slp, slp, xlp, _ = sn(fluxes(np.array([pmap("lit")]), 1, ri3)[0]); Sle, sle, xle, _ = sn(fluxes(raw[[il]], 1, ri3, nch[[il]])[0])
    P(f"  {int(nch[il])} channels. mode P: S dv {Slp:+.4f}, sigma {slp:.4f}, S/N {xlp:+.2f}    mode E: S dv {Sle:+.4f}, sigma {sle:.4f}, S/N {xle:+.2f}")
    res["A1_6"] = dict(P=dict(S=Slp, sigma=slp, SN=xlp), E=dict(S=Sle, sigma=sle, SN=xle))

    survives = bool(a11 and a13 and a14 and a15)
    failed = [n for n, o in (("A1-1", a11), ("A1-3", a13), ("A1-4", a14), ("A1-5", a15)) if not o]
    label = "CANDIDATE SURVIVES A1" if survives else "CANDIDATE WEAKENED (" + ", ".join(failed) + ")"
    P(f"\n*** {label} *** (still a post hoc candidate; not a detection under CFG809; the governing result is NO SIDE)")
    res["label"] = label

    # ---- A1-7 assumptions --------------------------------------------------------------------------------------------------------------
    P("\n=== A1-7 assumptions in the numbers ===")
    P("  (a) S dv, sigma, S/N and p_global are sums of Jy/beam over pixels and channels: no cosmological background, distance or model enters them.")
    z = G4.Z_LINE
    def dist(E, H0): dc = 299792.458 / H0 * quad(lambda t: 1 / E(t), 0, z)[0]; return dc / (1 + z), dc * (1 + z)
    cpl = lambda t: math.sqrt(0.315 * (1 + t) ** 3 + 0.685 * (1 + t) ** (3 * (1 - 0.838 - 0.62)) * math.exp(-3 * (-0.62) * (1 - 1 / (1 + t))))
    bgs = [("plan: flat LCDM H0 70, Om 0.3", lambda t: math.sqrt(0.3 * (1 + t) ** 3 + 0.7), 70.0), ("flat LCDM H0 67.4, Om 0.315", lambda t: math.sqrt(0.315 * (1 + t) ** 3 + 0.685), 67.4),
           ("CPL w0 -0.838, wa -0.62, Om 0.315, H0 67.4 (CFG571's F-DESI background)", cpl, 67.4)]
    DA0, DL0 = dist(bgs[0][1], bgs[0][2]); cos = []
    P(f"  (b) harness D_L {C.DL_Mpc(z):.1f} Mpc; this script's plan value {DL0:.1f} Mpc. Masses scale as D_L^2, kpc as D_A, so g_bar is unchanged and g_obs scales as 1/D_A:")
    for nm, E, H0 in bgs:
        DA, DL = dist(E, H0); cos.append(dict(background=nm, DA=DA, DL=DL, dlogM=2 * math.log10(DL / DL0), Re_kpc=G4.RE * DA / DA0, dlog_gobs=-math.log10(DA / DA0)))
        P(f"      {nm}: D_A {DA:.1f} Mpc, D_L {DL:.1f} Mpc; log M shifts {2 * math.log10(DL / DL0):+.3f} dex; R_e {G4.RE * DA / DA0:.2f} kpc; log g_obs shifts {-math.log10(DA / DA0):+.3f} dex")
    P(f"      for scale: the plan's systematics are 0.2 dex (stellar mass) and 0.2 dex (gas route); the sealed models differ by 0.02 to 0.3 dex in the required baryons")
    P(f"  (c) tracer assumptions at fixed flux: T_ex 40 K instead of 25 K shifts log M_gas by {lgm(1.0, T=40.0) - lgm(1.0):+.3f} dex; X_CI 3.0e-5 instead of 1.9e-5 by {lgm(1.0, X=3.0e-5) - lgm(1.0):+.3f} dex")
    P("  (d) listed, not computed: stellar mass from SED fits (10.89 and 10.76 published; 0.2 dex systematic in the plan); V_c = 206 km/s at R_e from RC100's forward models of")
    P("      H-alpha kinematics (pressure-support correction, parametrised halo, inclination). The governing plan takes both as published. Neither enters S/N or p_global.")
    res["A1_7"] = cos

    # ---- Reading C ---------------------------------------------------------------------------------------------------------------------
    if survives:
        P("\n=== READING C (POST HOC, 'AS IF DETECTED'; the governing score remains NO SIDE; no model is described as supported or disfavoured) ===")
        shapes = {"Rg=Rd": G4.RD, "Rg=1.5Rd": 1.5 * G4.RD, "Rg=dust": L1.RG_DUST}
        Rq = G4.routes_from(dict(CI21=dict(logMgas={"1.9e-5": 0.0, "3.0e-5": 0.0}, sig_flux_dex=0.0, detected=False))); rc = []
        for tag, S, s in (("candidate cell as measured (mode P)", Sp, sp), ("candidate cell as measured (mode E)", Se, se),
                          (f"mode P, corrected for a 248 km/s FWHM line (fraction {FRAC_LINE:.3f} inside the window)", Sp / FRAC_LINE, sp / FRAC_LINE)):
            lm_ = lgm(S); route = dict(logMgas=lm_, sig_flux_dex=0.4343 * s / S, detected=True); cnt = Counter(); rob = Counter()
            for lm in C.GS4["lmstars"]:
                for shn, Rg in shapes.items():
                    for f in C.FOOTS:
                        rw = [G4.delta_v(route, f"{f}|{mm}", lm, Rg) for mm in C.MODELS]; sd = G4.side(rw); cnt[sd] += 1
                        oth = {o: [G4.delta_v(Rq[o], f"{f}|{mm}", lm, Rg) for mm in C.MODELS] for o in ("CO43 r41 0.37", "D alphaCO 4.36")}
                        for k, x in enumerate(rw):
                            rob["ROBUST" if all(G4.tense(oth[o][k]["wording"]) == G4.tense(x["wording"]) for o in oth) else "NOT ROBUST"] += 1
                        rc.append(dict(flux=tag, Mstar=lm, shape=shn, foot=f, side=sd, rows=[dict(model=x["model"], Delta=x["Delta"], sigma=x["sigma"], wording=x["wording"]) for x in rw]))
                        if shn != "Rg=1.5Rd": P(f"    {tag[:34]:34s} | M* {lm} | {shn:8s} | {f}: " + ", ".join(f"{x['model']} {x['Delta']:+.2f}+-{x['sigma']:.2f} {'T' if G4.tense(x['wording']) else 'C'}" for x in rw) + f" => {sd}")
            P(f"  {tag}: S dv {S:.4f} +- {s:.4f} Jy km/s -> log M_gas {lm_:.2f} (X_CI 1.9e-5, T_ex 25 K) / {lgm(S, X=3.0e-5):.2f} (3.0e-5) / {lgm(S, T=40.0):.2f} (T_ex 40 K); "
              f"sides over 2 M* x 3 shapes x 2 footings: {dict(cnt)}; per-model robustness against CO43 and dust: {dict(rob)}")
        P("  (C = consistent with, T = in tension with, by the governing wording and FLOOR rules. FRAMEWORK SIDE here means only: a framework row is not in tension while the a0-proportional-to-H(z) row is.")
        P("   It does not separate the framework from Newtonian baryons, constant-a0 MOND or a halo, and one disc excludes no model.)")
        res["reading_C"] = rc
    check("K5 no frozen file changed during the run", snap0 == C.snapshot())
    res["checks"] = CHECKS; save(res); sys.exit(0)


def save(res):
    def js(o):
        if isinstance(o, (np.floating,)): return float(o)
        if isinstance(o, (np.integer,)): return int(o)
        if isinstance(o, (np.bool_,)): return bool(o)
        if isinstance(o, np.ndarray): return o.tolist()
        return str(o)
    json.dump(res, open(os.path.join(HERE, "cia1_a1_results.json"), "w"), indent=1, default=js)
    open(os.path.join(HERE, "cia1_a1.out"), "w").write("\n".join(LINES) + "\n")


if __name__ == "__main__":
    main()
