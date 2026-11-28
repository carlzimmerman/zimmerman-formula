#!/usr/bin/env python3
"""CIA1 (FROZEN_CRITERIA.md, commit c99f30e86b): POST HOC, INFORMATIONAL aperture and window search for [CI](2-1) in the
GS4_24110 release cube. The governing result (CFG809: NOT DETECTED, log M_gas < 11.20, NO SIDE 8 of 8) stands whatever this prints.
Reads the cube and the continuum image through the governing harness's I/O (cfg942_common.py, imported, not edited) and scores
limits with its own functions (cfg942_gs4.py, imported, nu_mono kernel). Writes only in this folder.
    python3 -B cia1.py CUBE.fits CONT.fits [--mutate]
Exit: 0 true run, controls pass; 1 a control failed (true run) or the twin bites (--mutate); 2 wrong bytes or a frozen file changed.
kappa = 1/2 FITTED; one disc excludes no model; no verdict word for any model; not theory closed."""
import os, sys, json, math
from collections import Counter
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(REPO, "campaign_fresh_gravity", "CFG942_alma_scoring_readiness"))
_ARGV = sys.argv[:]; sys.argv = [_ARGV[0]]          # the harness reads sys.argv at import; give it none
os.environ.pop("CFG942_KERNEL", None)               # nu_mono, the verdict kernel
import cfg942_common as C
import cfg942_gs4 as G4
sys.argv = _ARGV

SHA_CUBE = "c7653ba38ca5f3298e882ac5e400c4953bdd560c3d28873ca8797998e013776a"
SHA_CONT = "ab662d529a935cebd1534bfbf6723ec802508927774ba76e34ee7bfcaf5e4a88"
GOVERNING = os.path.join(REPO, "campaign_fresh_gravity", "CFG942_alma_scoring_readiness", "cfg942_gs4_RELEASE_results.json")
RADII = (0.15, 0.20, 0.30, 0.50, 0.88)                                    # arcsec (criteria s3)
CELLS = [(W, v0) for W in (100, 150, 200, 300) for v0 in (-200, -100, 0, 100, 200) if v0 + W <= 450]
PRIM = dict(ci=1, r=0.30, cell=(300, 0))                                  # criteria s5: mode P, centre C1, 0.30", W 300, v0 0
STEP, RMIN, RMAX, HALF = 38, 2.5, 6.5, 8.4                                 # lattice step (px), off-source annulus and box half-size (arcsec)
DUST_FWHM = (0.245724296175651, 0.1399512505704297)                       # governing run, beam-convolved, arcsec
RG_DUST = 0.776271111998925 / 1.678                                       # kpc (criteria s6.4)
X1, X2 = 1.9e-5, 3.0e-5
SEALS = [("CFG571 nu_mono", "campaign_fresh_gravity/CFG571_prereg_proprietary_alma/cfg571_prereg_results.json"),
         ("AG4e n=1", "argon_push/AG4e_n1_alma_seal/SEALED_N1.json"), ("AG4d n=2", "argon_push/AG4d_n2_alma_seal/SEALED_N2.json"),
         ("S3 v3 AQUAL", "rebuild_2026_10_22/S3_v3_mw_seals/SEALED_V3_ALMA_AQUAL.json"),
         ("CFG775 BH branch", "campaign_fresh_gravity/CFG775_bh_horizon_dark_energy/SEALED_BH_BRANCH.json"),
         ("CFG778 event horizon", "campaign_fresh_gravity/CFG778_sealed_event_horizon_branch/SEALED_EVENT_HORIZON.json")]

MUT = "--mutate" in sys.argv
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
LINES, CHECKS = [], []
def P(s=""): print(s, flush=True); LINES.append(str(s))
def check(name, ok, extra=""):
    CHECKS.append((name, bool(ok), extra)); P(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f": {extra}" if extra else "")); return bool(ok)
def lgm(S, X=X1): return math.log10(C.mgas_ci21(S, G4.Z_LINE, G4.NU_OBS, X=X)) if S > 0 else float("nan")


def sealed_numbers():
    def find(o):
        if isinstance(o, dict):
            if "GS4_24110" in o: return o["GS4_24110"]
            for v in o.values():
                r = find(v)
                if r is not None: return r
        return None
    out = []
    for name, rel in SEALS:
        g = find(json.load(open(os.path.join(REPO, rel))))
        for lm, ent in g.items():
            if not isinstance(ent, dict): continue
            for key, e in ent.items():
                if not isinstance(e, dict) or str(e.get("floor")) == "True": continue
                out += [(name, float(e[k])) for k in e if k.startswith("logMgas") and e[k] is not None]
    return out


def enclosed_fraction(r):
    """fraction of an elliptical Gaussian (the continuum's beam-convolved FWHM) inside a circle of radius r, by direct integration"""
    sx, sy = DUST_FWHM[0] / 2.3548200450309493, DUST_FWHM[1] / 2.3548200450309493
    g = np.arange(-1.5, 1.5 + 1e-9, 0.002); X, Y = np.meshgrid(g, g)
    w = np.exp(-0.5 * ((X / sx) ** 2 + (Y / sy) ** 2))
    return float(w[np.hypot(X, Y) <= r].sum() / w.sum())


def main():
    if len(ARGS) != 2: print(__doc__); sys.exit(2)
    cube, cont = ARGS
    slug = "cia1" + ("_MUTATE" if MUT else "")
    P(f"CIA1 ({slug}): POST HOC, INFORMATIONAL aperture and window search for [CI](2-1) in GS4_24110. Criteria c99f30e86b.")
    P("The governing result (CFG809: NOT DETECTED, log M_gas < 11.20, NO SIDE 8 of 8) stands whatever this prints.")
    P("kappa = 1/2 FITTED; one disc excludes no model; no verdict word for any model; not theory closed.")
    if MUT: P("*** MUTATE TWIN: a synthetic source is added at C1 before measuring. NOT A MEASUREMENT OF THE SKY. ***")
    res = dict(slug=slug, mutate=MUT)

    # ---- K1 -------------------------------------------------------------------------------------------------------------------
    P("\n=== K1 bytes and frozen files ===")
    ok1 = check("K1 cube sha256 == pinned", C.sha256_file(cube) == SHA_CUBE, C.sha256_file(cube)[:16])
    ok1 &= check("K1 continuum sha256 == pinned", C.sha256_file(cont) == SHA_CONT, C.sha256_file(cont)[:16])
    q = C.Quiet(); C.verify_frozen(q)
    ok1 &= check("K1 harness's own frozen-file and seal checks", not q.failed(), f"{len(q.checks) - len(q.failed())} of {len(q.checks)} pass")
    if not ok1:
        P("wrong bytes or a frozen file changed: STOP (nothing measured)"); save(slug, res); sys.exit(2)
    snap0 = C.snapshot()

    # ---- K2a: the governing limit from the harness's own map ----------------------------------------------------------------------
    P("\n=== K2 known answer ===")
    gov = json.load(open(GOVERNING))["results"]["measured"]
    m0d = C.stream_mom0(cube, G4.RA, G4.DEC, G4.NU_OBS, G4.BOX, G4.VWIN, G4.VCONT, 0.0)
    pix, beam = m0d["pix"], m0d["beam"]; bp = C.beam_pix(beam, pix)
    rh = C.radius_map(m0d["m0"].shape, m0d["xc"], m0d["yc"]) * pix
    ring = C.translated_apertures(m0d["m0"], rh <= G4.RE / G4.KPA, bp, C.ring_offsets(G4.RING / pix, 8))
    ul_gov = 3 * float(np.std(ring, ddof=1))
    check("K2a harness map and ring reproduce the governing limit to 1e-4", abs(ul_gov / gov["CI21"]["S"] - 1) < 1e-4, f"{ul_gov:.5f} against {gov['CI21']['S']:.5f} Jy km/s")

    # ---- this lane's reader: one pass, every cell -----------------------------------------------------------------------------------
    hl, h = C._hdu(cube); hdr = h.header; info = C.header_info(hdr, hl)
    v = C._vaxis(info, G4.NU_OBS, 0.0); x0, x1, y0, y1, xcf, ycf = C._cut(hdr, info, G4.RA, G4.DEC, HALF)
    xc, yc = xcf - x0, ycf - y0; shp = (y1 - y0, x1 - x0)
    kc = C._cont_channels(v, G4.VCONT, np.inf); dv = float(abs(np.median(np.diff(v))))
    contmed = C._cont_median(h, kc, y0, y1, x0, x1, block_bytes=64 * 2 ** 20).astype(np.float64)
    raw = np.zeros((len(CELLS),) + shp); nch = np.zeros(len(CELLS), int)
    member = [np.abs(v - v0) <= W for (W, v0) in CELLS]
    for k in np.where(np.any(member, axis=0))[0]:
        ch = C._chan(h, k, y0, y1, x0, x1).astype(np.float64)
        for c in range(len(CELLS)):
            if member[c][k]: raw[c] += ch; nch[c] += 1
    hl.close()
    raw *= dv
    pm = raw - contmed[None] * (nch * dv)[:, None, None]                    # mode P maps
    finite = bool(np.isfinite(pm).all())
    P(f"  box {shp[1]} x {shp[0]} px (half {HALF}\"); pixel {pix:.4f}\"; beam {beam[0]:.3f} x {beam[1]:.3f}\"; dv {dv:.2f} km/s; continuum channels {len(kc)} (all v < -600: {bool((v[kc] < -600).all())}); "
      f"cells {len(CELLS)}; channels per cell {dict(zip([f'{W}@{v0:+d}' for W, v0 in CELLS], nch.tolist()))}; all pixels finite: {finite}")
    cP = CELLS.index((300, 0))
    sub = m0d["m0"][y0 - m0d["y0"]: y1 - m0d["y0"], x0 - m0d["x0"]: x1 - m0d["x0"]]
    dmax = float(np.nanmax(np.abs(sub - pm[cP]))) / gov["sig_mom0"]
    check("K2b this lane's reader reproduces the harness's moment map (largest difference < 1e-3 of the map noise)", sub.shape == pm[cP].shape and dmax < 1e-3 and nch[cP] == m0d["nwin"],
          f"largest difference {dmax:.2e} sigma; {nch[cP]} channels against {m0d['nwin']}")

    # ---- continuum image: centre C1 and mode E -------------------------------------------------------------------------------------
    im = C.load_image(cont, G4.RA, G4.DEC, HALF); img = im["img"]
    # run 2 (see RESULT.md, Departures): C1 is found in the continuum image's own frame, as the criteria say, and carried to the cube
    # box by its offset from C0. Run 1 fell back to C0 because it demanded the two boxes agree to 0.01 px; they differ by 0.04 px.
    shift = (im["xc"] - xc, im["yc"] - yc)                                  # px, continuum box minus cube box
    grid_ok = img.shape == shp and abs(im["pix"] - pix) < 1e-6 and max(abs(shift[0]), abs(shift[1])) <= 0.1
    bpc = C.beam_pix(im["beam"], im["pix"]); beam_ratio = bpc / bp
    modeE = bool(grid_ok and abs(beam_ratio - 1) <= 0.10)
    rC = C.radius_map(img.shape, im["xc"], im["yc"]) * im["pix"]
    t = np.where(rC <= G4.RE / G4.KPA, img, -np.inf); yp, xp = [int(a) for a in np.unravel_index(np.argmax(t), img.shape)]
    x1p, y1p = xc + (xp - im["xc"]), yc + (yp - im["yc"])                    # C1 in the cube box (fractional pixel)
    crms = C.robust_std(img[rC > 2.5])
    off_c1 = (float((x1p - xc) * pix), float((y1p - yc) * pix))
    P(f"\n=== centres ===\n  C0 catalogue position (box pixel {xc:.2f}, {yc:.2f}). C1 continuum peak: cube-box pixel ({x1p:.2f}, {y1p:.2f}), offset ({off_c1[0]:+.3f}\", {off_c1[1]:+.3f}\") = {math.hypot(*off_c1):.3f}\" from C0; "
      f"peak {img[yp, xp] * 1e6:.1f} uJy/beam, {img[yp, xp] / crms:.1f} x the image rms ({crms * 1e6:.1f} uJy/beam)")
    P(f"  mode E {'formed' if modeE else 'SKIPPED'}: same shape and pixel size {img.shape == shp and abs(im['pix'] - pix) < 1e-6}; the two boxes are offset by ({shift[0]:+.3f}, {shift[1]:+.3f}) px "
      f"({math.hypot(*shift) * pix * 1000:.1f} mas; taken as one grid if <= 0.1 px); continuum beam {im['beam'][0]:.3f} x {im['beam'][1]:.3f}\", beam-area ratio to the cube {beam_ratio:.3f}")
    centres = [(xc, yc), (float(x1p), float(y1p))]
    masks = [[C.radius_map(shp, cx, cy) * pix <= r for r in RADII] for cx, cy in centres]

    # ---- MUTATE: add the CO(4-3) route's gas as a compact line source at C1 ----------------------------------------------------------
    sx, sy = DUST_FWHM[0] / 2.3548200450309493 / pix, DUST_FWHM[1] / 2.3548200450309493 / pix
    Y, X = np.mgrid[0:shp[0], 0:shp[1]]
    def model(cx, cy):
        g = np.exp(-0.5 * (((X - cx) / sx) ** 2 + ((Y - cy) / sy) ** 2)); return g * bp / g.sum()      # unit flux: sum / bp = 1
    S_co = 10 ** G4.J572["CO43"]["logM"]["r41 0.37"] / C.mgas_ci21(1.0, G4.Z_LINE, G4.NU_OBS, X=X1)
    if MUT:
        sv = 300.0 / 2.3548200450309493; g1 = model(x1p, y1p)
        for c, (W, v0) in enumerate(CELLS):
            fr = 0.5 * (math.erf((v0 + W) / (math.sqrt(2) * sv)) - math.erf((v0 - W) / (math.sqrt(2) * sv)))
            pm[c] += S_co * fr * g1; raw[c] += S_co * fr * g1
        P(f"  MUTATE: added {S_co:.4f} Jy km/s (log M_gas {G4.J572['CO43']['logM']['r41 0.37']:.2f} at X_CI 1.9e-5) at C1, continuum shape, 300 km/s FWHM line at v0 = 0")
    res["S_CO43_route_Jykms"] = S_co

    # ---- fluxes at the target and at every off-source position ---------------------------------------------------------------------
    offs = [(i * STEP, j * STEP) for i in range(-9, 10) for j in range(-9, 10) if RMIN <= math.hypot(i, j) * STEP * pix <= RMAX]
    pos = [(0, 0)] + offs
    nC, nR, nK, nP = 2, len(RADII), len(CELLS), len(pos)
    SP = np.full((nC, nR, nK, nP), np.nan); SE = np.full((nC, nR, nK, nP), np.nan)
    for ci in range(nC):
        for ri in range(nR):
            ys, xs = np.nonzero(masks[ci][ri])
            for pi, (dx, dy) in enumerate(pos):
                yy, xx = ys + dy, xs + dx
                if yy.min() < 0 or xx.min() < 0 or yy.max() >= shp[0] or xx.max() >= shp[1]: continue
                SP[ci, ri, :, pi] = pm[:, yy, xx].sum(axis=1) / bp
                if modeE:
                    SE[ci, ri, :, pi] = raw[:, yy, xx].sum(axis=1) / bp - img[yy, xx].sum() / bpc * nch * dv
    good = np.isfinite(SP).all(axis=(0, 1, 2)); n_off = int(good[1:].sum())
    sigP = np.nanstd(SP[..., 1:][..., good[1:]], axis=-1, ddof=1); snP = SP / sigP[..., None]
    if modeE: sigE = np.nanstd(SE[..., 1:][..., good[1:]], axis=-1, ddof=1)
    P(f"\n=== noise and null ===\n  off-source positions: {n_off} usable of {len(offs)} on a {STEP} px lattice between {RMIN}\" and {RMAX}\" from C0 (pooled sigma, no primary-beam correction: conservative)")
    ri3 = RADII.index(PRIM["r"]); snp_off = snP[PRIM["ci"], ri3, cP, 1:][good[1:]]
    frac3 = float(np.mean(np.abs(snp_off) > 3))
    check("K4 at most 3 per cent of off-source positions have |S/N| > 3 in the primary cell", frac3 <= 0.03, f"{frac3 * 100:.1f} per cent of {n_off}")

    # ---- K3 injection ---------------------------------------------------------------------------------------------------------------
    fenc = {r: enclosed_fraction(r) for r in RADII}
    ys, xs = np.nonzero(masks[1][ri3]); rec = []
    for dx, dy in C.ring_offsets(4.5 / pix, 8):
        dx, dy = int(round(dx)), int(round(dy)); g = 0.40 * model(x1p + dx, y1p + dy)
        rec.append(float(g[ys + dy, xs + dx].sum() / bp))
    ratio = float(np.mean(rec)) / (0.40 * fenc[PRIM["r"]])
    check("K3 injected 0.40 Jy km/s (continuum shape, 8 positions at 4.5\"): recovered in 0.30\" within 10 per cent of flux x enclosed fraction", abs(ratio - 1) <= 0.10,
          f"recovered / expected {ratio:.3f}; enclosed fraction {fenc[PRIM['r']]:.3f}")

    # ---- primary cell ---------------------------------------------------------------------------------------------------------------
    P("\n=== PRIMARY CELL (one reading, no trials): mode P, centre C1, radius 0.30\", W 300, v0 0 ===")
    S0, s0 = float(SP[1, ri3, cP, 0]), float(sigP[1, ri3, cP]); sn0 = S0 / s0
    ulc, ulp = max(S0, 0) + 3 * s0, 3 * s0
    lab0 = "DETECTED IN THE PRIMARY POST HOC CELL (not a detection under CFG809)" if sn0 >= 5 else "NOT DETECTED in the primary post hoc cell"
    P(f"  S dv {S0:+.4f} Jy km/s; sigma {s0:.4f} ({n_off} off-source positions); S/N {sn0:+.2f} -> {lab0}")
    P(f"  limit (conservative, max(S,0) + 3 sigma): S dv < {ulc:.4f} Jy km/s -> log M_gas < {lgm(ulc):.2f} (X_CI 1.9e-5) / {lgm(ulc, X2):.2f} (3.0e-5), for [CI](2-1) INSIDE the aperture")
    P(f"  governing convention (3 sigma alone): S dv < {ulp:.4f} -> log M_gas < {lgm(ulp):.2f} / {lgm(ulp, X2):.2f}")
    P(f"  gas distributed like the dust (enclosed fraction {fenc[PRIM['r']]:.3f}): log M_gas < {lgm(ulc / fenc[PRIM['r']]):.2f}")
    res["primary"] = dict(S=S0, sigma=s0, SN=sn0, label=lab0, UL_cons=ulc, UL_3sig=ulp, logM=lgm(ulc), logM_X3=lgm(ulc, X2), logM_dustlike=lgm(ulc / fenc[PRIM["r"]]))

    # ---- search ---------------------------------------------------------------------------------------------------------------------
    P("\n=== SEARCH (mode P; 2 centres x 5 radii x 19 cells = 190 cells) ===")
    T = np.nanmax(snP, axis=(0, 1, 2)); Tn = np.nanmin(snP, axis=(0, 1, 2))
    T0, Toff = float(T[0]), T[1:][good[1:]]; N0, Noff = float(Tn[0]), Tn[1:][good[1:]]
    pg = (1 + int(np.sum(Toff >= T0))) / (1 + n_off); pn = (1 + int(np.sum(Noff <= N0))) / (1 + n_off)
    bi = np.unravel_index(np.nanargmax(snP[..., 0]), snP[..., 0].shape); ni = np.unravel_index(np.nanargmin(snP[..., 0]), snP[..., 0].shape)
    lab = ("STRONG CANDIDATE" if T0 >= 5 else "CANDIDATE") if pg <= 0.01 else "NO CANDIDATE"
    diag = pn > 0.01
    P(f"  largest S/N at the target: {T0:+.2f} in centre C{bi[0]}, radius {RADII[bi[1]]:.2f}\", W {CELLS[bi[2]][0]}, v0 {CELLS[bi[2]][1]:+d} (S dv {SP[bi + (0,)]:+.4f}, sigma {sigP[bi]:.4f})")
    P(f"  the same maximum at {n_off} off-source positions: median {np.median(Toff):.2f}, 90th percentile {np.percentile(Toff, 90):.2f}, largest {Toff.max():.2f}; positions at or above the target: {int(np.sum(Toff >= T0))}")
    P(f"  p_global = {pg:.4f} -> {lab} (post hoc; a candidate is a lead, never a detection under CFG809)")
    P(f"  most negative S/N at the target: {N0:+.2f} (C{ni[0]}, {RADII[ni[1]]:.2f}\", W {CELLS[ni[2]][0]}, v0 {CELLS[ni[2]][1]:+d}); off-source median {np.median(Noff):.2f}, most negative {Noff.min():.2f}; p = {pn:.4f}")
    check("the most negative excursion is not significant (p > 0.01): no baseline structure at the target", diag, f"p = {pn:.4f}")
    res["search"] = dict(T=T0, best=dict(centre=int(bi[0]), radius=RADII[bi[1]], W=CELLS[bi[2]][0], v0=CELLS[bi[2]][1], S=float(SP[bi + (0,)]), sigma=float(sigP[bi])),
                         p_global=pg, label=lab, n_off=n_off, off_median=float(np.median(Toff)), off_p90=float(np.percentile(Toff, 90)), off_max=float(Toff.max()),
                         neg=N0, p_neg=pn)

    # ---- limits table ---------------------------------------------------------------------------------------------------------------
    P("\n=== LIMITS at W 300, v0 0 (conservative max(S,0) + 3 sigma; [CI](2-1) flux INSIDE the aperture) ===")
    P("  mode centre radius   S dv     sigma    S/N    S dv <   logM<(1.9e-5) logM<(3.0e-5)  3sig-only logM<   dust-like logM<")
    rows = []
    for mode, S_, sg_ in (("P", SP, sigP),) + ((("E", SE, sigE),) if modeE else ()):
        for ci in range(nC):
            for ri, r in enumerate(RADII):
                S, s = float(S_[ci, ri, cP, 0]), float(sg_[ci, ri, cP]); ul = max(S, 0) + 3 * s
                rows.append(dict(mode=mode, centre=ci, radius=r, S=S, sigma=s, SN=S / s, UL=ul, logM=lgm(ul), logM_X3=lgm(ul, X2), logM_3sig=lgm(3 * s), logM_dustlike=lgm(ul / fenc[r]) if ci == 1 else None))
                P(f"   {mode}    C{ci}    {r:.2f}  {S:+.4f}  {s:.4f}  {S / s:+.2f}  {ul:.4f}     {lgm(ul):.2f}         {lgm(ul, X2):.2f}          {lgm(3 * s):.2f}" + (f"            {lgm(ul / fenc[r]):.2f}" if ci == 1 else ""))
    if modeE: P("  mode E is for limits only (criteria s3): a residual of the continuum can only make them weaker than the truth")
    res["limits"] = rows
    P("  narrow-line limits, primary aperture (C1, 0.30\"), mode P, v0 0: hold only if the line is narrower than the window")
    nar = {}
    for W in (100, 150, 200):
        c = CELLS.index((W, 0)); S, s = float(SP[1, ri3, c, 0]), float(sigP[1, ri3, c]); ul = max(S, 0) + 3 * s; nar[W] = dict(S=S, sigma=s, UL=ul, logM=lgm(ul))
        P(f"    W {W}: S dv {S:+.4f}, sigma {s:.4f}, S/N {S / s:+.2f}, S dv < {ul:.4f}, log M_gas < {lgm(ul):.2f}")
    res["narrow"] = nar

    # ---- comparisons (criteria s6) ---------------------------------------------------------------------------------------------------
    P("\n=== COMPARISONS (criteria s6; counts and labels only, no verdict word for any model) ===")
    seals = sealed_numbers(); shapes = {"Rg=Rd": G4.RD, "Rg=1.5Rd": 1.5 * G4.RD}
    def sides_for(logm):
        cnt = Counter(); word = Counter()
        for lm in C.GS4["lmstars"]:
            for shn, Rg in shapes.items():
                for f in C.FOOTS:
                    rw = [G4.delta_v(dict(logMgas=logm, sig_flux_dex=0.0, detected=False), f"{f}|{m}", lm, Rg) for m in C.MODELS]
                    cnt[G4.side(rw)] += 1
                    for x in rw: word[x["wording"]] += 1
        return dict(cnt), dict(word)
    comp = []
    for row in [r for r in rows if r["mode"] == "P" and r["centre"] == 1] + [r for r in rows if r["mode"] == "E" and r["centre"] == 1]:
        L = row["logM"]; sd, wd = sides_for(L); above = sum(x > L for _, x in seals)
        comp.append(dict(mode=row["mode"], radius=row["radius"], logM=L, sides=sd, wordings=wd, sealed_above=above))
        P(f"  mode {row['mode']}, C1, {row['radius']:.2f}\": log M_gas < {L:.2f}: sides by the governing rule {sd}; wordings {wd}; sealed requirements above the limit: {above} of {len(seals)}")
    res["comparisons"] = comp
    L0 = res["primary"]["logM"]; pub = [("CO(4-3) r41 0.37", G4.J572["CO43"]["logM"]["r41 0.37"]), ("CO(4-3) r41 0.25", G4.J572["CO43"]["logM"]["r41 0.25"]), ("CO(4-3) r41 0.55", G4.J572["CO43"]["logM"]["r41 0.55"]),
                                        ("dust alpha_CO 4.36", G4.J572["DUST"]["logM"]["alphaCO 4.36 (primary)"]), ("dust Scoville", G4.J572["DUST"]["logM"]["Scoville alphaCO 6.5"]),
                                        ("[CI](1-0) limit X 1.9e-5", G4.J572["CI10"]["logM"]["X_CI 1.9e-5"]), ("[CI](1-0) limit X 3.0e-5", G4.J572["CI10"]["logM"]["X_CI 3.0e-5"])]
    P(f"  public routes (CFG572, re-quoted) against the headline limit {L0:.2f}: " + "; ".join(f"{n} {x:.2f} {'above' if x > L0 else 'below'} the limit" for n, x in pub))
    gap = pub[0][1] - L0
    P(f"  CO(4-3) primary minus the limit: {gap:+.2f} dex -> " + ("the compact CI21 limit does not hold the CO(4-3) gas mass, unless that gas extends beyond the aperture or X_CI is lower" if gap > 0.2 else "the limit is not more than 0.2 dex below the CO(4-3) value: no statement"))
    res["public_routes"] = dict(pub); res["co43_minus_limit"] = gap
    by = Counter(n for n, x in seals if x > L0)
    P(f"  sealed requirements above the headline limit, by seal: {dict(by) if by else 'none'}")

    # ---- reading B: public routes with the gas at the continuum size ------------------------------------------------------------------
    P(f"\n=== READING B (no new pixels; post hoc): public detected routes with the gas at the continuum size, R_g {RG_DUST:.3f} kpc, beside the plan's R_g = R_d {G4.RD:.2f} kpc ===")
    Rt = G4.routes_from(dict(CI21=dict(logMgas={"1.9e-5": L0, "3.0e-5": res["primary"]["logM_X3"]}, sig_flux_dex=0.0, detected=False)))
    rb = []
    for rn in ("D alphaCO 4.36", "CO43 r41 0.37"):
        for lm in C.GS4["lmstars"]:
            for f in C.FOOTS:
                line = []
                for shn, Rg in (("R_d", G4.RD), ("dust", RG_DUST)):
                    rw = [G4.delta_v(Rt[rn], f"{f}|{m}", lm, Rg) for m in C.MODELS]; sd = G4.side(rw)
                    rb.append(dict(route=rn, Mstar=lm, foot=f, shape=shn, side=sd, rows=[dict(model=x["model"], Delta=x["Delta"], sigma=x["sigma"], wording=x["wording"]) for x in rw]))
                    line.append(f"{shn}: " + ", ".join(f"{x['model']} {x['Delta']:+.2f}+-{x['sigma']:.2f} {'T' if G4.tense(x['wording']) else 'C'}" for x in rw) + f" => {sd}")
                P(f"  {rn} | M* {lm} | {f} | " + "  ||  ".join(line))
    P("  (C = consistent with, T = in tension with, by the governing wording and FLOOR rules; a single disc, no exclusion)")
    res["reading_B"] = rb

    check("K5 no frozen file changed during the run", snap0 == C.snapshot())
    bad = [n for n, ok, _ in CHECKS if not ok]
    if MUT:
        bites = sn0 >= 5 and lab in ("CANDIDATE", "STRONG CANDIDATE")
        P(f"\nMUTATE: primary cell S/N {sn0:+.2f}, search {lab} (p_global {pg:.4f}) -> the twin {'BITES (exit 1): this reading would have seen the CO(4-3) route gas as a compact source' if bites else 'DOES NOT BITE: this reading could not have seen that much compact gas'}")
        res["bites"] = bool(bites); code = 1 if bites else 0
    else:
        P("\ncontrols: " + ("all pass" if not bad else "FAILED: " + "; ".join(bad) + " -> the lane is NOT DIAGNOSTIC")); code = 1 if bad else 0
    res["checks"] = CHECKS; res["exit"] = code
    save(slug, res); sys.exit(code)


def save(slug, res):
    def js(o):
        if isinstance(o, (np.floating,)): return float(o)
        if isinstance(o, (np.integer,)): return int(o)
        if isinstance(o, (np.bool_,)): return bool(o)
        if isinstance(o, np.ndarray): return o.tolist()
        return str(o)
    json.dump(res, open(os.path.join(HERE, slug + "_results.json"), "w"), indent=1, default=js)
    open(os.path.join(HERE, slug + ".out"), "w").write("\n".join(LINES) + "\n")


if __name__ == "__main__":
    main()
