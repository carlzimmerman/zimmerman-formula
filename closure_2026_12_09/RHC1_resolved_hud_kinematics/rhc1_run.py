"""RHC1 run: FM fits of the class-C HUD cubes, controls K0 / K1 / K2, MUTATE, LCDM like for like, correlates, words.
Spec: FROZEN_CRITERIA.md.  Usage: python3 -I -B rhc1_run.py [k0|k1|k2|huds|all] [MUTATE]
Reads targets.csv (class-C rows: name,kind,cube,D_Mpc,src) and the record's files; writes rhc1*.json / .out / csv.
Adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled.  No network."""
import os, sys, json, csv, math, io, contextlib, time
import numpy as np
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE)
import fm, mock

MUT = "MUTATE" in sys.argv
V2 = "V2" in sys.argv                     # DEPARTURES D1 (post hoc): nodes every one beam FWHM instead of half a beam
RING = 1.0 if V2 else 0.5
V4 = "V4" in sys.argv                     # DEPARTURES D4: FM v4 (stage A morphological i, stage B local-normalised 3-D)
V3 = "V3" in sys.argv                     # DEPARTURES D4: local normalisation + Sigma from ring-averaged moment 0
A0 = {f: a * (10.0 if MUT else 1.0) for f, a in fm.A0.items()}
OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)

# ------------------------------------------------------------------------------------------------ record inputs
RAW10 = os.path.join(REPO, "closure_2026_12_09", "RAW10_g10c_raw_hi")
R10 = {r["name"]: r for r in csv.DictReader(open(os.path.join(RAW10, "raw10_table.csv")))}
R10M = json.load(open(os.path.join(RAW10, "raw10_meas.json")))

def raw10_baryons(name, D):
    """RAW10's DR10 recipe at distance D: M* = 0.77 L_r, R_d = a_h / 1.678, g - r; plus RAW10's gas mass."""
    m = R10M[name.replace(" ", "_")]; im = m["img"]; E = m["ebv"]
    mg = 22.5 - 2.5 * math.log10(im["fg"]) - 3.214 * E; mr = 22.5 - 2.5 * math.log10(im["fr"]) - 2.165 * E
    Mr = mr - 5 * math.log10(D * 1e5); Lr = 10 ** (-0.4 * (Mr - 4.65))
    ah_kpc = im["ah_px"] * im["pix"] / 206265 * D * 1e3
    Mgas = 1.33 * 2.356e5 * D * D * m["spec"]["S"]
    return dict(Mst=0.77 * Lr, Rd=ah_kpc / 1.678, gr=mg - mr, Mgas_raw10=Mgas, ah_kpc=ah_kpc)

def targets():
    p = os.path.join(HERE, "targets.csv")
    return [r for r in csv.DictReader(open(p)) if not r["name"].startswith("#")] if os.path.exists(p) else []

# ------------------------------------------------------------------------------------------------ one galaxy
def analyse(fit, Mst, Rd):
    R = fit["nodes_kpc"]; VA2, b = fm.asymmetric_drift(R, fit["sig_hi"], fit["sigma"])
    Vc = np.sqrt(np.clip(fit["vrot"] ** 2 + VA2, 1e-6, None))
    Sg = fm.HE * fit["sig_hi"]
    gN = fm.expdisc_gN(R, Mst, Rd) + fm.disc_gN(R, np.r_[0.0, R], np.r_[Sg[0], Sg])
    go = (Vc * 1e3) ** 2 / (R * fm.KPC)
    D = {f: np.log10(go / (gN * fm.nu_B(gN / a0))) for f, a0 in A0.items()}
    DN = np.log10(go / gN)
    sel = (R >= R[-1] / 2) & (R >= fit["beam_kpc"])
    if not sel.any(): sel = R == R[-1]
    i10 = {}
    for f in D:
        x = math.sin(math.radians(fit["inc"])) * 10 ** ((float(np.mean(D[f][sel])) + 0.10) / 2)
        i10[f] = math.degrees(math.asin(min(x, 1.0)))
    return dict(i10=i10, R=R, Vc=Vc, VA2=VA2, b=b, gN=gN, go=go, Dring={f: v.tolist() for f, v in D.items()}, sel=sel.tolist(),
                Delta={f: float(np.mean(v[sel])) for f, v in D.items()}, DeltaN=float(np.mean(DN[sel])))

def quality(fit):
    why = []
    if not fit["ok"]: why.append("fit not converged")
    if fit["nodes_kpc"][-1] < 1.5 * fit["beam_kpc"]: why.append(f"R_last {fit['nodes_kpc'][-1]:.1f} < 1.5 beams {1.5 * fit['beam_kpc']:.1f}")
    if fit["nodes_kpc"].size < (2 if V4 else 3): why.append("too few nodes")
    if fit["sigma"] <= 2.01 or fit["sigma"] >= 39.9: why.append(f"sigma at bound {fit['sigma']:.1f}")
    r = fit["model_flux"] / max(fit["mask_flux"], 1e-12)
    if not 0.6 <= r <= 1.4: why.append(f"model/mask flux {r:.2f}")
    return why

def fit_galaxy(cube, D, Mst, Rd, z0=0.3):
    rms = fm.robust_rms(cube["data"]); mask = fm.make_mask(cube, rms); mo = fm.morphology(cube, mask, rms)
    fit = fm.fit_cube_v4(cube, D, z0_kpc=z0) if V4 else fm.fit_cube(cube, mo["inc"], 10.0, D, z0_kpc=z0, ring_frac=RING, local_norm=V3)
    return fit, analyse(fit, Mst, Rd), quality(fit)

def jsonable(x):
    if isinstance(x, dict): return {k: jsonable(v) for k, v in x.items() if k not in ("header",)}
    if isinstance(x, (list, tuple)): return [jsonable(v) for v in x]
    if isinstance(x, np.ndarray): return x.tolist()
    if isinstance(x, (np.floating, np.integer, np.bool_)): return x.item()
    return x

# ------------------------------------------------------------------------------------------------ K0
CUBE114905 = os.path.join(REPO, "deepseek_push", "AGENTS_2026_12_10", "CUBE_CD", "work", "agc114905_CD12.cube.fits")
def k0():
    c = fm.load_cube(CUBE114905); D = 78.7                      # RAW_CUBE's D_MPC
    b = raw10_baryons("AGC 114905", D)
    fit, an, q = fit_galaxy(c, D, b["Mst"], b["Rd"])
    R = fit["nodes_kpc"]; V99 = float(np.interp(9.9, R, fit["vrot"])) if R[-1] >= 9.9 else float(fit["vrot"][-1])
    KPC = 3.0856775814913673e19; Rr = 9.9 * KPC; gN = (21.4e3) ** 2 / Rr; go = (V99 * 1e3) ** 2 / Rr
    d0 = math.log10(go / (gN * (0.5 + math.sqrt(0.25 + fm.A0["canonical"] / gN))))
    ok = (17.0 <= fit["inc"] <= 33.0) and abs(d0 - (-0.837)) <= 0.20
    P(f"K0 AGC 114905: FM i {fit['inc']:.1f} +- {fit['e_inc']:.1f} (prior {fit['prior_i']:.1f}), V_rot(9.9) {V99:.1f} km/s, "
      f"R_last {R[-1]:.1f} kpc, sigma {fit['sigma']:.1f}; RAW_CUBE row Delta {d0:+.3f} vs -0.837 -> {'PASS' if ok else 'FAIL'}; quality {q or 'ok'}")
    return dict(pass_=ok, inc=fit["inc"], e_inc=fit["e_inc"], V99=V99, delta_rawcube_row=d0, fit=jsonable(fit), an=jsonable(an), quality=q,
                baryons=b, D=D)

# ------------------------------------------------------------------------------------------------ K1
def _k1_one(args):
    j, tpl_path, name, D = args
    import fm as F, mock as Mk                                   # noqa
    F.WORKERS = 1
    global RING
    RING = 1.0 if V2 else 0.5
    tpl = F.load_cube(tpl_path); b = raw10_baryons(name, D); rng = np.random.default_rng(20261209 + j)
    inc = rng.uniform(25, 65); pa = rng.uniform(0, 360); z0 = rng.uniform(0.1, 0.5)
    MHI = b["Mgas_raw10"] / 1.33; Rg = 2 * b["Rd"]
    rms = F.robust_rms(tpl["data"]); vs = float(np.median(tpl["v"]))
    c = Mk.make_mock(rng, tpl, D, b["Mst"], b["Rd"], MHI, Rg, inc, pa, 8.0, z0, vs, rms)
    fit, an, q = fit_galaxy(c, D, b["Mst"], b["Rd"])
    # truth: the planted law with the planted baryons -> Delta 0 by construction (canonical, unmutated a0)
    return dict(j=j, template=name, inc_true=inc, inc_fit=fit["inc"], z0=z0, Delta=an["Delta"]["canonical"], quality=q,
                R_last=float(fit["nodes_kpc"][-1]), sigma=fit["sigma"])

def k1(templates):
    jobs = [(j, templates[j % len(templates)][1], templates[j % len(templates)][0], templates[j % len(templates)][2]) for j in range(30)]
    with Pool(8) as pool: res = pool.map(_k1_one, jobs)
    d = np.array([r["Delta"] for r in res]); m = float(d.mean()); se = float(d.std(ddof=1) / math.sqrt(d.size))
    ok = abs(m) <= 0.05
    for r in res: P(f"  mock {r['j']:2d} {r['template']:12s} i {r['inc_true']:.1f} -> {r['inc_fit']:.1f}  Delta {r['Delta']:+.3f}  R_last {r['R_last']:.1f}  q {r['quality'] or 'ok'}")
    P(f"K1 30 mocks: mean Delta {m:+.3f} +- {se:.3f} (sd {d.std(ddof=1):.3f}) -> {'PASS' if ok else 'FAIL'} (|mean| <= 0.05)")
    return dict(pass_=ok, mean=m, se=se, sd=float(d.std(ddof=1)), mocks=res)


# ------------------------------------------------------------------------------------------------ HUD fits
def huds():
    rows = []
    for t in targets():
        if t["kind"] != "hud": continue
        path = t["cube"] if os.path.isabs(t["cube"]) else os.path.join(HERE, t["cube"])
        D = float(R10[t["name"]]["D"]) if t["name"] in R10 else float(t["D_Mpc"])
        if V4 and "V4" in sys.argv: pass
        if t["name"].replace(" ", "_") in R10M and R10M[t["name"].replace(" ", "_")]["img"].get("ok"):
            b = raw10_baryons(t["name"], D)
        else:
            b = dict(Mst=float(t["Mst"]), Rd=float(t["Rd"]), gr=float("nan"), Mgas_raw10=float("nan"), ah_kpc=1.678 * float(t["Rd"]))
        c = fm.load_cube(path)
        t0 = time.time(); fit, an, q = fit_galaxy(c, D, b["Mst"], b["Rd"])
        Mgas = fm.HE * float(np.sum(fit["sig_hi"] * fm._ring_area_pix(fit["nodes_pix"]))) * (fit["kpc_per_pix"] * 1e3) ** 2
        row = dict(name=t["name"], src=t["src"], D=D, baryons=b, Mgas_fm=Mgas, inc=fit["inc"], e_inc=fit["e_inc"], prior_i=fit["prior_i"],
                   sigma=fit["sigma"], R_last=float(fit["nodes_kpc"][-1]), beam_kpc=fit["beam_kpc"], quality=q,
                   Delta=an["Delta"], DeltaN=an["DeltaN"], rec={f: float(R10[t["name"]][k]) for f, k in (("canonical", "Delta_can"), ("alt", "Delta_alt"))} if t["name"] in R10 else None,
                   fit=jsonable(fit), an=jsonable(an), secs=time.time() - t0)
        rows.append(row)
        P(f"HUD {t['name']:12s} [{t['src']}] D {D:.1f}: i {fit['inc']:.1f} +- {fit['e_inc']:.1f} (prior {fit['prior_i']:.1f}), sigma {fit['sigma']:.1f}, "
          f"R_last {row['R_last']:.1f} kpc ({row['R_last'] / row['beam_kpc']:.1f} beams); Vc " + " ".join(f"{v:.1f}" for v in an["Vc"]) +
          f"; Delta {an['Delta']['canonical']:+.3f} / {an['Delta']['alt']:+.3f}; Newton {an['DeltaN']:+.3f}; rec " +
          (f"{row['rec']['canonical']:+.3f} / {row['rec']['alt']:+.3f}" if row["rec"] else "none") + f"; i_10 {an['i10']['canonical']:.1f} / {an['i10']['alt']:.1f}; quality {q or 'ok'}")
    return rows

def k0_as_hud(k):
    an = k["an"]; b = k["baryons"]; fit = k["fit"]
    Mgas = fm.HE * float(np.sum(np.array(fit["sig_hi"]) * fm._ring_area_pix(np.array(fit["nodes_pix"])))) * (fit["kpc_per_pix"] * 1e3) ** 2
    return dict(name="AGC 114905", src="CUBE_CD 1.2 mJy (on disk)", D=k["D"], baryons=b, Mgas_fm=Mgas, inc=fit["inc"], e_inc=fit["e_inc"],
                prior_i=fit["prior_i"], sigma=fit["sigma"], R_last=float(fit["nodes_kpc"][-1]), beam_kpc=fit["beam_kpc"], quality=k["quality"],
                Delta=an["Delta"], DeltaN=an["DeltaN"], rec=None, fit=fit, an=an)

# ------------------------------------------------------------------------------------------------ K2 (SPARC controls)
def prep_lt(c, D, Rlast_kpc):
    """Criteria K2: convolve to a circular beam FWHM = R_last/4, block-average pixels to ~FWHM/5, channels to >= 3 km/s."""
    from scipy import fft as sfft
    T = Rlast_kpc / (D * 1e3) * 206265.0 / 4.0; bmaj, bmin, bpa = c["beam"]; pix = c["pix"]
    k = math.sqrt(max(T * T - bmaj * bmaj, 1.0)); sig = k / 2.3548 / pix
    d = c["data"]; nv, ny, nx = d.shape
    fy = np.fft.fftfreq(ny)[:, None]; fx = np.fft.rfftfreq(nx)[None, :]
    Kf = np.exp(-2 * (np.pi * sig) ** 2 * (fy ** 2 + fx ** 2))
    nb = (math.sqrt(k * k + bmaj * bmaj), math.sqrt(k * k + bmin * bmin), bpa)
    scale = (nb[0] * nb[1]) / (bmaj * bmin)                      # Jy/beam_old -> Jy/beam_new
    out = np.empty_like(d)
    for j in range(nv): out[j] = sfft.irfft2(sfft.rfft2(d[j]) * Kf, s=(ny, nx)) * scale
    f = max(int(round(T / 5.0 / pix)), 1); m = 1
    while m * c["dv"] < 3.0: m += 1
    ny2, nx2, nv2 = ny // f, nx // f, nv // m
    out = out[:nv2 * m, :ny2 * f, :nx2 * f].reshape(nv2, m, ny2, f, nx2, f).mean(axis=(1, 3, 5))
    v = c["v"][:nv2 * m].reshape(nv2, m).mean(1)
    P(f"  prep: target beam {T:.1f} arcsec (orig {bmaj:.1f} x {bmin:.1f}), new beam {nb[0]:.1f} x {nb[1]:.1f}, pixel x{f} -> {pix * f:.1f} arcsec, channels x{m} -> {m * c['dv']:.2f} km/s, shape {out.shape}")
    return dict(data=out, v=v, dv=float(abs(v[1] - v[0])), pix=pix * f, beam=nb, header=c["header"])

def k2():
    with contextlib.redirect_stdout(io.StringIO()):
        sys.path.insert(0, os.path.join(REPO, "closure_2026_12_09", "LAW2_first_principles_search")); import law2_core as C
    DATA = C.LC["DATA"]; SP = C.LC["SP"]; res = []; allr = []
    for t in targets():
        if t["kind"] != "sparc": continue
        nm = t["name"]; s = SP[nm]; D = s["D"]
        path = t["cube"] if os.path.isabs(t["cube"]) else os.path.join(HERE, t["cube"])
        a0_ = np.loadtxt(os.path.join(DATA, "sparc_data", nm + "_rotmod.dat"), comments="#")
        c = prep_lt(fm.load_cube(path), D, float(a0_[-1, 0]))
        a = np.loadtxt(os.path.join(DATA, "sparc_data", nm + "_rotmod.dat"), comments="#")
        Ms = 0.5 * s["L36"] * 1e9; Rd = max(s["Reff"], 0.05) / 1.678
        fit, an, q = fit_galaxy(c, D, Ms, Rd)
        R = an["R"]; Vc = an["Vc"]; inside = a[:, 0] <= R[-1]
        lr = np.log10(np.interp(a[inside, 0], R, Vc) / a[inside, 1]); allr += list(np.abs(lr))
        med = float(np.median(np.abs(lr))) if lr.size else float("nan")
        res.append(dict(name=nm, D=D, inc=fit["inc"], inc_sparc=s["inc"], sigma=fit["sigma"], n=int(inside.sum()), med_abs=med,
                        med_signed=float(np.median(lr)) if lr.size else float("nan"), quality=q, Delta=an["Delta"], fit=jsonable(fit), an=jsonable(an)))
        P(f"K2 {nm:10s} D {D:.2f}: i {fit['inc']:.1f} (SPARC {s['inc']:.0f}), sigma {fit['sigma']:.1f}, n {inside.sum()}, median |log V_FM/V_SPARC| {med:.3f} "
          f"(signed {res[-1]['med_signed']:+.3f}); quality {q or 'ok'}")
    ok = len(res) >= 3 and float(np.median(allr)) <= 0.05 and all(r["med_abs"] <= 0.10 for r in res)
    P(f"K2: {len(res)} galaxies, median |log ratio| {float(np.median(allr)) if allr else float('nan'):.3f} -> " +
      ("NOT EVALUABLE (< 3 galaxies)" if len(res) < 3 else ("PASS" if ok else "FAIL")))
    return dict(pass_=ok, n=len(res), median_abs=float(np.median(allr)) if allr else None, rows=res)

# ------------------------------------------------------------------------------------------------ LCDM like for like
def lcdm(rows):
    with contextlib.redirect_stdout(io.StringIO()):
        sys.path.insert(0, os.path.join(REPO, "closure_2026_12_09", "LAW2_first_principles_search")); import law2_core as C
    LC = C.LC; objs = []
    for r in rows:
        an = r["an"]; sel = np.array(an["sel"], bool); R = np.array(an["R"])[sel]
        Ms = r["baryons"]["Mst"]; Mg = r["Mgas_fm"]
        objs.append(dict(name=r["name"], R=R, gbar=np.array(an["gN"])[sel], gobs=np.array(an["go"])[sel], lMs=math.log10(Ms),
                         lMHI=math.log10(Mg / 1.33), lMb=math.log10(Ms + Mg), rh=1.678 * r["baryons"]["Rd"], s=0.20))
    out = {}
    for rel in ("R1", "R2", "R3", "R4"):
        for prof in ("NFW", "DC14"):
            g = LC["run_lcdm"](objs, rel, prof, {}, 11)[0]
            out[f"{rel}+{prof}"] = dict(median=g["median"], word=g["word"], p_low=g["p_low"], n=g["n"])
            P(f"LCDM {rel}+{prof}: median {g['median']:+.3f} {g['word']} (n {g['n']})")
    return out

# ------------------------------------------------------------------------------------------------ correlates
def correlates(rows, foot="canonical"):
    from scipy.stats import spearmanr
    rng = np.random.default_rng(20261209)
    d = np.array([r["Delta"][foot] for r in rows])
    Ms = np.array([r["baryons"]["Mst"] for r in rows]); Rd = np.array([r["baryons"]["Rd"] for r in rows]); Mg = np.array([r["Mgas_fm"] for r in rows])
    lSig = np.log10(Ms / (2 * np.pi * Rd ** 2)); lMb = np.log10(Ms + Mg)
    res = lSig - np.polyval(np.polyfit(lMb, lSig, 1), lMb) if len(rows) >= 3 else lSig
    X = {"Sigma_star at fixed M_b": res, "gas fraction": Mg / (Ms + Mg), "g - r": np.array([r["baryons"]["gr"] for r in rows]),
         "sigma (FM)": np.array([r["sigma"] for r in rows])}
    out = {}
    for k, x in X.items():
        ok = np.isfinite(x) & np.isfinite(d)
        if ok.sum() < 4: out[k] = None; P(f"correlate {k}: n {ok.sum()} < 4, not computed"); continue
        rho = spearmanr(x[ok], d[ok]).correlation
        perm = np.array([spearmanr(x[ok], rng.permutation(d[ok])).correlation for _ in range(10000)])
        p = float(np.mean(np.abs(perm) >= abs(rho)))
        out[k] = dict(rho=float(rho), p=p, n=int(ok.sum()))
        P(f"correlate {k} ({foot}): rho {rho:+.2f}, p {p:.3f}, n {ok.sum()}" + (" (descriptive, n < 8)" if ok.sum() < 8 else ""))
    return out

# ------------------------------------------------------------------------------------------------ words
def words(rows, K0, K1, K2):
    good = [r for r in rows if not r["quality"]]
    out = {}
    ctrl = bool(K0["pass_"] and K1["pass_"] and K2["pass_"])
    for f in ("canonical", "alt"):
        d = np.array([r["Delta"][f] for r in good]); M = float(np.median(d)) if d.size else float("nan")
        pr = [r["Delta"][f] - r["rec"][f] for r in good if r["rec"]]
        shift = float(np.median(pr)) if pr else float("nan")
        if len(good) < 5 or not ctrl: w = "NOT EVALUABLE"
        elif M >= -0.10: w = "G10c DEFICIT DISSOLVES"
        elif (len(pr) >= 3 and shift >= 0.15) or (len(pr) < 3 and M >= -0.35): w = "SHRINKS"
        else: w = "STANDS"
        out[f] = dict(n=len(good), median=M, n_paired=len(pr), shift=shift, controls=ctrl, word=w,
                      mean=float(np.mean(d)) if d.size else None)
        P(f"WORD {f}: n_C {len(good)}, median Delta {M:+.3f}, paired shift {shift:+.3f} (n {len(pr)}), controls {'pass' if ctrl else 'FAIL'} -> {w}")
    return out

if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "all"
    res = {}
    if what in ("k0", "all"): res["K0"] = k0()
    if what == "k1": res["K1"] = k1([("AGC 114905", CUBE114905, 78.7)])
    if what == "k1g":                                # criteria K1: templates cycled over the class-C HUD cubes passing quality
        hs = json.load(open(os.path.join(HERE, "rhc1_huds.json")))["HUDS"]; T = {t["name"]: t for t in targets()}
        tl = [(h["name"], os.path.join(HERE, T[h["name"]]["cube"]), h["D"]) for h in hs if not h["quality"] and h["name"].replace(" ", "_") in R10M
              and R10M[h["name"].replace(" ", "_")]["img"].get("ok")]
        P("K1 templates: " + ", ".join(t[0] for t in tl)); res["K1"] = k1(tl)
    if what in ("huds", "all"): res["HUDS"] = huds()
    if what in ("k2", "all"): res["K2"] = k2()
    if what == "all":
        rows = [k0_as_hud(res["K0"])] + res["HUDS"]
        tpl = [(r["name"], r["fit"].get("_path", None), r["D"]) for r in rows]
        tl = [(t["name"], t["cube"] if os.path.isabs(t["cube"]) else os.path.join(HERE, t["cube"]), float(R10[t["name"]]["D"]))
              for t in targets() if t["kind"] == "hud" and t["name"] in R10 and not [r for r in res["HUDS"] if r["name"] == t["name"] and r["quality"]]]
        if not tl: tl = [("AGC 114905", CUBE114905, 78.7)]
        res["K1"] = k1(tl) if not MUT else json.load(open(os.path.join(HERE, "rhc1_all.json")))["K1"]
        good = [r for r in rows if not r["quality"]]
        res["LCDM"] = lcdm(good) if good and not MUT else None
        res["CORR"] = {f: correlates(good, f) for f in ("canonical", "alt")} if good else None
        res["WORDS"] = words(rows, res["K0"], res["K1"], res["K2"])
    json.dump(jsonable(res), open(os.path.join(HERE, f"rhc1_{what}{'_MUTATE' if MUT else ''}{'_v2' if V2 else ''}{'_v3' if V3 else ''}{'_v4' if V4 else ''}.json"), "w"), indent=1)
    open(os.path.join(HERE, f"rhc1_{what}{'_MUTATE' if MUT else ''}{'_v2' if V2 else ''}{'_v3' if V3 else ''}{'_v4' if V4 else ''}.out"), "w").write("\n".join(OUT) + "\n")
