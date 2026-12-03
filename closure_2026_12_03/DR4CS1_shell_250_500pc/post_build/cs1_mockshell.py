#!/usr/bin/env python3
"""DR4CS1 post-build: a MOCK 250-500 pc shell in the fetch lane's file formats, for the end-to-end dry run of cs1_post_build.py.

MOCK DATA ONLY. No shell star exists or is read here; nothing is written into the lane's real-result paths.  Everything goes
under real_research/data/widebinaries/dr4cs1_mockshell/ (a local .gitignore '*' keeps it out of git; `clean` deletes it).

One mock population (cs1_shell_popmocks: the pipeline's population model, 225-540 pc, DR4 error tables x 0.92, the builder's
modelled cuts), pairs kept only if they pass the modelled cuts under BOTH injected truths, and two data roots that share every
non-velocity file byte for byte and differ only in the sealed velocity files:
  T/   velocities at the declared shape with gamma_inf = 1.1375, canonical a0 (cs1_shell_popmocks 'T_canonical')
  N/   Newtonian velocities
Both truths carry the same mock 'companion' contamination, so that the positive controls have something to see: a random quarter
of the catalogue pairs (and of the seed reservoir) move 6 % faster and carry higher RUWE (they fill the top RUWE third); the pairs
the multiple-star screen removed (rung-only pairs) move 30 % faster.  Layout under each root, as the fetch lane writes it
(cs1fb_build.py, w1s / sf1s / w2s outputs): side/.../dr4_extract/stage_A.npz and stage_G_corr_primary.npz, stage_F/stage_F.npz,
catalogue/<name>_open.csv and sealed/<name>_sealed_velocity.csv (split by cs1_seal.seal) for wide_binaries_cs1_shell,
nss_off_rung_cs1_shell and every seed k, manifest_cs1_shell.json (19 multiple-star id files), records/ (the fetch lane's JSON
records: seal, cut flow, cut-13 cones, G-count), extra/dr3_pm.npz (DR3 proper motions) and extra/vet1_columns.csv (VET1 layout).
Field stars (default 300,000) give the field tables something to calibrate on.

  python3 -B cs1_mockshell.py build [--n 16500] [--seeds 4] [--nfield 300000]
  python3 -B cs1_mockshell.py check          (the dry run's word pattern: T run no NOT REPLICATED, N run no REPLICATED)
  python3 -B cs1_mockshell.py clean          (deletes the mock folder)
kappa = 1/2 FITTED; footings never pooled; adopts nothing.  No line here says data confirm, support or rule out a theory.
"""
import sys
sys.dont_write_bytecode = True
import argparse, csv, hashlib, json, os, shutil, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
sys.path.insert(0, LANE)
import cs1_harness as H  # noqa: E402  (socket guard)
import cs1_mocks as M  # noqa: E402
import cs1_shell_popmocks as S  # noqa: E402
import cs1_seal as SEAL  # noqa: E402
ROOT = H.ROOT
wbp = H.wbp
MOCK = os.path.join(ROOT, "real_research/data/widebinaries/dr4cs1_mockshell")
SUB = "side/real_research/data/widebinaries/dr4_extract"
SEED = 20261203950
NSS_TABLES = ("nss_acceleration_astro", "nss_acceleration_astro_supp", "nss_multiple_orbits", "nss_multiple_orbits_supp",
              "nss_non_linear_spectro", "nss_resolved_pair", "nss_resolved_pair_supp", "nss_two_body_orbit", "nss_two_body_orbit_supp",
              "nss_vim_fl", "nss_masses", "nss_multiplicity", "optical_pair", "bh_two_body_orbit", "resolved_pair_orbit",
              "rv_combined_orbital_solutions", "rv_constrained_multiple_systems", "rv_constrained_single_systems", "rvs_two_body_orbit")
# ICRS -> Galactic rotation (Hipparcos convention)
AG = np.array([[-0.0548755604162154, -0.8734370902348850, -0.4838350155487132],
               [+0.4941094278755837, -0.4448296299600112, +0.7469822444972189],
               [-0.8676661490190047, -0.1980763734312015, +0.4559837761750669]])


def sha(p):
    return H.sha256(p)


def gal_to_icrs(l, b):
    l, b = np.radians(l), np.radians(b)
    g = np.stack([np.cos(b) * np.cos(l), np.cos(b) * np.sin(l), np.sin(b)])
    e = AG.T @ g
    return np.degrees(np.arctan2(e[1], e[0])) % 360, np.degrees(np.arcsin(np.clip(e[2], -1, 1)))


def icrs_to_gal(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec)
    e = np.stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])
    g = AG @ e
    return np.degrees(np.arctan2(g[1], g[0])) % 360, np.degrees(np.arcsin(np.clip(g[2], -1, 1)))


def colour_rel():
    import cs1_h4 as H4
    return H4.colour_of_MG()


def write_pair_files(cat, rows, root, name, extra_note=None):
    """full builder-like CSV of the given rows (indices into cat) -> cs1_seal.seal -> <root>/catalogue/<name>_open.csv and
    <root>/sealed/<name>_sealed_velocity.csv (the fetch lane's names)."""
    sub = {k: np.asarray(v)[rows] for k, v in cat.items()}
    os.makedirs(os.path.join(root, "catalogue"), exist_ok=True); os.makedirs(os.path.join(root, "sealed"), exist_ok=True)
    full = os.path.join(root, "sealed", f"{name}_FULL_sealed.csv")
    S.write_catalogue(sub, full)
    op, sp = os.path.join(root, "catalogue", f"{name}_open.csv"), os.path.join(root, "sealed", f"{name}_sealed_velocity.csv")
    import contextlib, io
    with contextlib.redirect_stdout(io.StringIO()):
        SEAL.seal(full, sp, op)
    os.remove(full)
    return dict(n_pairs=int(len(rows)), open_path=os.path.relpath(op, ROOT), sealed_path=os.path.relpath(sp, ROOT),
                open_sha256=sha(op), sealed_sha256=sha(sp), sealer="cs1_seal.py seal() (mock)")


def build(a):
    t0 = time.time()
    os.makedirs(MOCK, exist_ok=True)
    open(os.path.join(MOCK, ".gitignore"), "w").write("*\n")
    rng = np.random.default_rng(SEED)
    T = S.shell_draw(a.ndraw, np.random.default_rng(SEED + 1))
    nt = a.n + a.nss + a.res + 1500
    print(f"[mock] {a.ndraw:,d} draws; selecting {nt:,d} pairs under each truth ...", flush=True)
    obT = S.observe(T, "T_canonical", n_target=nt)
    obN = S.observe(T, "H0_f1.0", n_target=nt)
    selT = (obT["cat"]["source_id1"] - 1) // 2
    inN = set(((obN["cat"]["source_id1"] - 1) // 2).tolist())
    sel = np.array([i for i in selT.tolist() if i in inN], np.int64)
    need = a.n + a.nss + a.res
    if len(sel) < need:
        raise SystemExit(f"only {len(sel)} pairs pass under both truths; raise --ndraw")
    sel = sel[:need]
    i_main, i_nss, i_res = sel[:a.n], sel[a.n:a.n + a.nss], sel[a.n + a.nss:]
    # contamination (both truths): a quarter of main + reservoir 6 % faster (high RUWE); rung-only pairs 30 % faster
    cont = np.zeros(a.ndraw, bool)
    mr = np.concatenate([i_main, i_res])
    cont[mr[rng.uniform(0, 1, len(mr)) < 0.25]] = True
    fac = np.ones(a.ndraw); fac[cont] = 1.06; fac[i_nss] = 1.30
    r3d = np.linalg.norm(T["r3"], axis=0)
    gT = S.boost_pop("T_canonical", T)
    obs = {}
    for tr, bst in (("T", gT * fac), ("N", fac)):
        o = S.observe(T, "H0_f1.0", boost=bst, sel=sel)
        assert np.array_equal((o["cat"]["source_id1"] - 1) // 2, sel)
        obs[tr] = o
    for k in ("sep_kAU", "M1_msun", "M2_msun", "d_pc", "l_gal", "b_gal", "pa_deg", "R_chance"):
        assert np.array_equal(obs["T"]["cat"][k], obs["N"]["cat"][k]), k
    cat0, star = obs["T"]["cat"], obs["T"]["star"]
    n = len(sel)
    role = np.array(["main"] * a.n + ["nss"] * a.nss + ["res"] * a.res)
    is_cont = cont[sel]
    print(f"[mock] {n:,d} pairs: main {a.n:,d}, rung-only (removed by the multiple-star screen) {a.nss:,d}, seed reservoir {a.res:,d}; "
          f"contaminated {int(is_cont.sum()):,d} ({time.time() - t0:.0f} s)", flush=True)
    # ------------------------------------------------ stars of the pairs
    cen, med = colour_rel()
    G1, G2 = star["phot_g_mean_mag1"], star["phot_g_mean_mag2"]
    p1, p2 = star["parallax1"], star["parallax2"]
    col1 = np.interp(G1 + 5 * np.log10(p1 / 100.0), cen, med) + 0.03 * rng.standard_normal(n)
    col2 = np.interp(G2 + 5 * np.log10(p2 / 100.0), cen, med) + 0.03 * rng.standard_normal(n)
    ra1, de1 = gal_to_icrs(cat0["l_gal"], cat0["b_gal"])
    th = cat0["sep_kAU"] * 1e3 / (1000.0 / p1)                                    # arcsec: s [AU] / (1000 / p1 [pc])
    pa = np.radians(cat0["pa_deg"])
    de2 = de1 + th * np.cos(pa) / 3600.0
    ra2 = ra1 + th * np.sin(pa) / 3600.0 / np.cos(np.radians(de1))
    l2, b2 = icrs_to_gal(ra2, de2)
    ruwe1 = np.clip(1.0 + 0.07 * rng.standard_normal(n), 0.75, 1.39)
    ruwe2 = np.clip(1.0 + 0.07 * rng.standard_normal(n), 0.75, 1.39)
    hi = is_cont | (role == "nss")
    ruwe1[hi] = np.clip(1.22 + 0.08 * rng.standard_normal(int(hi.sum())), 1.0, 1.39)
    zv = rng.standard_normal((n, 3))
    mE, mN, vr = M.systemic_draw(cat0["l_gal"], cat0["b_gal"], cat0["d_pc"], zv)
    pm_e1, pm_e2 = star["pmra_error1"], star["pmra_error2"]
    sid1, sid2 = cat0["source_id1"].astype(np.int64), cat0["source_id2"].astype(np.int64)
    pairs_star = dict(source_id=np.concatenate([sid1, sid2]), ra=np.concatenate([ra1, ra2]), dec=np.concatenate([de1, de2]),
                      parallax=np.concatenate([p1, p2]), parallax_error=np.concatenate([star["parallax_error1"], star["parallax_error2"]]),
                      pmra=np.concatenate([mE + pm_e1 * rng.standard_normal(n), mE + pm_e2 * rng.standard_normal(n)]),
                      pmdec=np.concatenate([mN + pm_e1 * rng.standard_normal(n), mN + pm_e2 * rng.standard_normal(n)]),
                      pmra_error=np.concatenate([pm_e1, pm_e2]), pmdec_error=np.concatenate([star["pmdec_error1"], star["pmdec_error2"]]),
                      pmra_pmdec_corr=np.zeros(2 * n), phot_g_mean_mag=np.concatenate([G1, G2]), bp_rp=np.concatenate([col1, col2]),
                      ruwe=np.concatenate([ruwe1, ruwe2]), ipd_frac_multi_peak=np.zeros(2 * n), radial_velocity=np.concatenate([vr, vr]),
                      radial_velocity_error=np.full(2 * n, 2.0), l=np.concatenate([cat0["l_gal"], l2]), b=np.concatenate([cat0["b_gal"], b2]))
    # ------------------------------------------------ field stars
    nf = a.nfield
    df = (rng.uniform(230.0 ** 3, 570.0 ** 3, nf)) ** (1 / 3)
    mf = np.exp(rng.uniform(np.log(0.15), np.log(1.4), nf))
    MGs = wbp.MG_of_mass(np.clip(mf, 0.232, None)) + np.where(mf < 0.232, 4.8 * np.log(0.232 / mf), 0.0)
    binf = rng.uniform(0, 1, nf) < 0.3
    MGo = MGs - np.where(binf, rng.uniform(0, 0.75, nf), 0.0)
    Gf = MGo + 5 * np.log10(df / 10.0)
    epf = S.ERR_SCALE * wbp.sigma_plx(Gf, True); emf = S.ERR_SCALE * wbp.sigma_pm(Gf, True)
    plf = 1000.0 / df + epf * rng.standard_normal(nf)
    sb = rng.uniform(np.sin(np.radians(10.0)), 1.0, nf) * np.where(rng.uniform(0, 1, nf) < 0.5, -1.0, 1.0)
    bf, lf = np.degrees(np.arcsin(sb)), rng.uniform(0, 360, nf)
    raf, def_ = gal_to_icrs(lf, bf)
    ruf = np.where(binf & (rng.uniform(0, 1, nf) < 0.4), np.exp(rng.normal(np.log(1.3), 0.35, nf)), 1.0 + 0.07 * rng.standard_normal(nf))
    ruf = np.clip(ruf, 0.7, 8.0)
    zvf = rng.standard_normal((nf, 3))
    mEf, mNf, vrf = M.systemic_draw(lf, bf, df, zvf)
    field = dict(source_id=10 ** 15 + np.arange(nf, dtype=np.int64), ra=raf, dec=def_, parallax=plf, parallax_error=epf,
                 pmra=mEf + emf * rng.standard_normal(nf), pmdec=mNf + emf * rng.standard_normal(nf), pmra_error=emf, pmdec_error=emf,
                 pmra_pmdec_corr=rng.uniform(-0.2, 0.2, nf), phot_g_mean_mag=Gf,
                 bp_rp=np.interp(MGs, cen, med) + 0.03 * rng.standard_normal(nf), ruwe=ruf,
                 ipd_frac_multi_peak=np.where(rng.uniform(0, 1, nf) < 0.05, 5, 0), radial_velocity=np.where(Gf < 14, vrf, np.nan),
                 radial_velocity_error=np.where(Gf < 14, 2.0, np.nan), l=lf, b=bf)
    dtypes = dict(source_id=np.int64, ra=np.float64, dec=np.float64, parallax=np.float64, parallax_error=np.float32, pmra=np.float64,
                  pmdec=np.float64, pmra_error=np.float32, pmdec_error=np.float32, pmra_pmdec_corr=np.float32, phot_g_mean_mag=np.float32,
                  bp_rp=np.float32, ruwe=np.float32, ipd_frac_multi_peak=np.int16, radial_velocity=np.float32, radial_velocity_error=np.float32,
                  l=np.float64, b=np.float64)
    A = {k: np.concatenate([np.asarray(pairs_star[k]), np.asarray(field[k])]).astype(dt) for k, dt in dtypes.items()}
    o = np.argsort(A["source_id"], kind="stable"); A = {k: v[o] for k, v in A.items()}
    rootT, rootN = os.path.join(MOCK, "T"), os.path.join(MOCK, "N")
    for r in (rootT, rootN):
        if os.path.exists(r):
            shutil.rmtree(r)
    ext = os.path.join(rootT, SUB); os.makedirs(ext)
    np.savez(os.path.join(ext, "stage_A.npz"), **A)
    np.savez(os.path.join(ext, "stage_G_corr_primary.npz"), source_id=np.sort(pairs_star["source_id"]),
             parallax_pmra_corr=np.zeros(2 * n, np.float32), parallax_pmdec_corr=np.zeros(2 * n, np.float32))
    # stage F: every mock pair plus random field-star pairs (not candidates once cuts 1-6 act)
    sidA = A["source_id"]
    ia, ib = np.searchsorted(sidA, sid1), np.searchsorted(sidA, sid2)
    fa = np.searchsorted(sidA, field["source_id"][rng.integers(0, nf, 20000)]); fb = np.searchsorted(sidA, field["source_id"][rng.integers(0, nf, 20000)])
    sf = os.path.join(rootT, "stage_F"); os.makedirs(sf)
    aa, bb = np.concatenate([ia, fa]), np.concatenate([ib, fb])
    np.savez(os.path.join(sf, "stage_F.npz"), a=aa, b=bb, th=np.zeros(len(aa)), R=np.concatenate([cat0["R_chance"], np.ones(20000)]),
             Xc=np.zeros((len(aa), 7)))
    # DR3 proper motions (every star; DR3 errors 2x DR4; contaminated pairs' first star moves by 4 sigma between releases)
    e3 = 2.0 * A["pmra_error"].astype(float)
    pm3a = A["pmra"] + e3 * rng.standard_normal(len(sidA)); pm3d = A["pmdec"] + e3 * rng.standard_normal(len(sidA))
    jc = np.searchsorted(sidA, sid1[is_cont])
    pm3a[jc] += 4 * e3[jc]
    cosd = np.cos(np.radians(A["dec"]))
    os.makedirs(os.path.join(rootT, "extra"))
    np.savez(os.path.join(rootT, "extra", "dr3_pm.npz"), source_id=sidA, ra=A["ra"] - pm3a * 1.5 / 3.6e6 / cosd, dec=A["dec"] - pm3d * 1.5 / 3.6e6,
             pmra=pm3a, pmdec=pm3d, pmra_error=e3.astype(np.float32), pmdec_error=e3.astype(np.float32), pmra_pmdec_corr=np.zeros(len(sidA), np.float32),
             phot_g_mean_mag=A["phot_g_mean_mag"], parallax=A["parallax"], bp_rp=A["bp_rp"])
    # VET1 columns (layout of vet1_columns_dr4.csv) for the pair stars
    with open(os.path.join(rootT, "extra", "vet1_columns.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["source_id", "gaiadr4.spurious_signal.astro_scanangle_sig35", "gaiadr4.all_source_rvs.rv_nb_transits",
                    "gaiadr4.all_source_rvs.rv_renormalised_gof", "gaiadr4.all_source_rvs.rv_chisq_pvalue"])
        for s_ in pairs_star["source_id"].tolist():
            sig = abs(1.3 * rng.standard_normal()); nb = int(rng.integers(0, 40)); gof = abs(2.0 * rng.standard_normal()); pv = rng.uniform(0, 1)
            w.writerow([s_, f"{sig:.4f}", nb, f"{gof:.4f}", f"{pv:.4f}"])
    # manifest with the 19 multiple-star id files (mock)
    json.dump({"cut12_nss": {"id_files": {t: f"mock/{t}_ids.fits" for t in NSS_TABLES}, "id_files_note": "MOCK"}},
              open(os.path.join(rootT, "manifest_cs1_shell.json"), "w"), indent=1)
    # ------------------------------------------------ pair files per truth (main, rung k = 0, seeds k = 1..K)
    idx_main = np.flatnonzero(role == "main"); idx_nss = np.flatnonzero(role == "nss"); idx_res = np.flatnonzero(role == "res")
    rung0 = np.concatenate([np.sort(rng.choice(idx_main, int(round(0.995 * len(idx_main))), replace=False)), idx_nss])
    seeds = []
    for k in range(1, a.seeds + 1):
        drop = rng.uniform(0, 1, len(idx_main)) < 0.01
        add = idx_res[rng.uniform(0, 1, len(idx_res)) < 0.3]
        base_k = np.concatenate([idx_main[~drop], add])
        rung_k = np.concatenate([base_k, idx_nss[rng.uniform(0, 1, len(idx_nss)) >= 0.02]])
        seeds.append((k, base_k, rung_k))
    flow = [["|b|>15", 0], ["G<17 both", 0], ["250<=d<500", 0], ["plx S/N>=40 both", 0], ["plx consistency", 0], ["2<s<30 kAU", 0],
            ["RUWE<1.4 both", 0], ["ipd_frac_multi_peak<=2 both", 0], ["mass range", 0], ["RV screen", 0], ["NSS screen", a.n + 400],
            ["triple search", a.n + 300], ["R_chance<0.01", a.n + 200], ["A_V<0.5", a.n + 100], ["vtilde error", a.n]]
    for tr, root in (("T", rootT), ("N", rootN)):
        os.makedirs(root, exist_ok=True)
        if tr == "N":                                           # non-velocity files: hard links to T's (byte-identical)
            for dp, dn, fn in os.walk(rootT):
                rel = os.path.relpath(dp, rootT)
                if rel.startswith(("catalogue", "sealed", "records")):
                    continue
                os.makedirs(os.path.join(rootN, rel), exist_ok=True)
                for f_ in fn:
                    os.link(os.path.join(dp, f_), os.path.join(rootN, rel, f_))
        cat = dict(obs[tr]["cat"])
        rec = os.path.join(root, "records"); os.makedirs(os.path.join(rec, "seeds"), exist_ok=True)
        s0 = write_pair_files(cat, idx_main, root, "wide_binaries_cs1_shell")
        json.dump(dict(step="G8 analogue: final shell catalogue (MOCK)", seed_offset=0, seal=s0,
                       report=dict(cut_flow=flow, cut13_cones=dict(mode="literal", n_pairs=a.n + 300, n_covered=a.n + 300, n_missing=0, missing_policy="error"),
                                   a17=dict(reading="A17_primary", n_rejected=400)),
                       G_count=dict(n_pairs=a.n, planning_count=16509, ratio=round(a.n / 16509, 4), within_factor_2=bool(16509 / 2 <= a.n <= 2 * 16509))),
                  open(os.path.join(rec, "wide_binaries_cs1_shell.json"), "w"), indent=1)
        r0 = write_pair_files(cat, rung0, root, "nss_off_rung_cs1_shell")
        json.dump(dict(step="NSS-off rung (MOCK)", seed_offset=0, seal=r0, report=dict(cut13_cones=dict(n_missing=0, missing_policy="extract-fallback"))),
                  open(os.path.join(rec, "nss_off_rung_cs1_shell.json"), "w"), indent=1)
        for k, bk, rk in seeds:
            for nm, ix in ((f"wide_binaries_cs1_shell_seed_k{k}", bk), (f"nss_off_rung_cs1_shell_seed_k{k}", rk)):
                sk = write_pair_files(cat, ix, root, nm)
                json.dump(dict(step="seed build (MOCK)", seed_offset=k, seal=sk), open(os.path.join(rec, "seeds", f"{nm}.json"), "w"), indent=1)
    # the non-velocity files of the two roots must be identical
    for f_ in sorted(os.listdir(os.path.join(rootT, "catalogue"))):
        assert sha(os.path.join(rootT, "catalogue", f_)) == sha(os.path.join(rootN, "catalogue", f_)), f_
    truth = dict(note="MOCK: injected truths for the dry run", T="declared shape gamma_inf 1.1375, canonical a0 (cs1_shell_popmocks T_canonical)",
                 N="Newton", contamination="25 % of catalogue + reservoir pairs x 1.06 velocity with RUWE ~1.22 on one star; rung-only pairs x 1.30",
                 n=dict(main=a.n, rung_only=a.nss, reservoir=a.res, field=nf, seeds=a.seeds), seed=SEED, ndraw=a.ndraw,
                 wall_s=time.time() - t0)
    json.dump(truth, open(os.path.join(MOCK, "truth.json"), "w"), indent=1)
    print(f"[mock] built under {os.path.relpath(MOCK, ROOT)} (T and N roots; {a.seeds} seeds; {nf:,d} field stars) in {time.time() - t0:.0f} s", flush=True)
    return 0


def check(a):
    """the dry run's word pattern on the R sample (both footings): the T run prints no NOT REPLICATED, the N run no REPLICATED."""
    out, ok = [], True
    P = lambda s_: (print(s_, flush=True), out.append(s_))
    P("DR4CS1 post-build DRY RUN on MOCK shells: word pattern check (R sample, primary word per footing; MOCK data only)")
    for tr, bad in (("T", "NOT REPLICATED"), ("N", "REPLICATED")):
        p = os.path.join(a.work, f"S8_{tr}", "cs1_score_result.json")
        if not os.path.exists(p):
            P(f"  [{tr}] no result file ({os.path.relpath(p, ROOT)}): FAIL"); ok = False; continue
        J = json.load(open(p))
        if "stop" in J:
            P(f"  [{tr}] scoring stopped: {J['stop']}: FAIL"); ok = False; continue
        for f in ("canonical", "alt"):
            g, r = J["words"][f]["R"]["gamma"], J["words"][f]["R"]["rb"]
            okf = g["final_word"] != bad
            ok &= okf
            P(f"  [{tr} {f:9s}] gamma-hat x {g['x']:.4f} (gamma_N {g['ref_N']:.4f}, T'_f {g['ref_T']:.4f}; z_N (b) {g['recipes']['b']['z_N']:+.2f}, "
              f"z_T (b) {g['recipes']['b']['z_T']:+.2f}) -> {g['final_word']}; r_b {r['x']:+.4f} -> {r['final_word']}  "
              f"[{'ok' if okf else 'WRONG: ' + bad}]")
        P(f"  [{tr}] G-pos {J['G_pos']['pass']}; C1: " + "; ".join(f"{f} {J['words'][f].get('C1', {}).get('overall', 'n/a')}" for f in ("canonical", "alt")))
    P(f"DRY RUN {'PASS' if ok else 'FAIL'} (both injected truths' word patterns). MOCK data only. " + H.HDR)
    open(os.path.join(a.work, "dryrun_check.out"), "w").write("\n".join(out) + "\n")
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser()
    sp = ap.add_subparsers(dest="cmd", required=True)
    b = sp.add_parser("build")
    b.add_argument("--n", type=int, default=16500); b.add_argument("--nss", type=int, default=1100); b.add_argument("--res", type=int, default=600)
    b.add_argument("--seeds", type=int, default=4); b.add_argument("--nfield", type=int, default=300000); b.add_argument("--ndraw", type=int, default=115000)
    c = sp.add_parser("check"); c.add_argument("--work", default=os.path.join(MOCK, "work"))
    sp.add_parser("clean")
    a = ap.parse_args()
    if a.cmd == "build":
        return build(a)
    if a.cmd == "check":
        return check(a)
    if a.cmd == "clean":
        shutil.rmtree(MOCK, ignore_errors=True)
        print(f"[mock] removed {os.path.relpath(MOCK, ROOT)}")
        return 0


if __name__ == "__main__":
    sys.exit(main())
