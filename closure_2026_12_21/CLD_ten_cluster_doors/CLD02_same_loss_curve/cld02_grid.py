#!/usr/bin/env python3
"""CLD02 step 2: every row's prediction as a function of the halo's total mass M500, per cluster, for standard cosmology (NFW, JCF1's own functions, own distances) and for form B (the record's
predictor with the cold share of lambda times the cluster's baryons, CFF1 addendum's layout 2; this framework's distances). Grades nothing; cld02_grade.py puts the loss curves on it.
    python3 -I cld02_grid.py lcdm|formb hsc|kids|efeds|pointed 0.672|0.686   -> cache/<model>_<part>_<h>.npz
Stored lanes are read only. kappa = 1/2, 5.41 and L* FITTED; footings agree to 0.001 on clusters (canonical run here); adopts nothing."""
import json, math, os, sys, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import warnings; warnings.filterwarnings("ignore")
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); D21 = os.path.dirname(os.path.dirname(HERE)); model, PART, hs = sys.argv[1:4]; T0 = time.time(); os.makedirs(os.path.join(HERE, "cache"), exist_ok=True); FR = "own" if model == "lcdm" else "rec"
p = os.path.join(D21, "JCF1_joint_cluster_fit", "jcf1_rival.py"); s = open(p).read(); a = sys.argv; sys.argv = [p, PART, hs, FR]; n = {"__file__": p, "__name__": "rival_ro"}; exec(compile(s[:s.index('if part == "hsc":')], "rival_ro", "exec"), n); sys.argv = a
ro, at_h, shear, qz, UP, REPO, FG, h, cosmology, concentration, profile_nfw = (n[k] for k in ("ro", "at_h", "shear", "qz", "UP", "REPO", "FG", "h", "cosmology", "concentration", "profile_nfw")); GRID = np.array([-.35, -.2, -.1, 0, .1, .2, .35, .5, .7]); LAM = np.array([.4, .6, .8, 1., 1.25, 1.6, 2.1, 2.8, 4.]); X = {"grid": GRID if model == "lcdm" else LAM}
MIC = os.path.join(D21, "MIC1_measured_inputs_clusters")
def fb(F, mg, R5, z, fs, lam=LAM, foot="canonical"):
    """record's predictor (ESH1 formb_full's body) with the cold function of lam x the baryons: projected grid, Delta Sigma, Sigma, total mass on RG, own M500, x = lg baryons in the fair-share radius"""
    NS, NZ, RM, KG = F.NS, F.NZ, F.RM, F.KG_PC2; NS["FSTAR_INJ"] = fs; Mb, Mbt = NS["_gc2_ext"](mg, R5, z, mg * F.MSUN * (1 + fs) * 3.0); rta = NS["r_ta_com"](Mbt) / (1 + z); o = []; m2 = NZ["zn1_m200_fs"](Mb, z)[0]; x = float("nan") if m2 is None else math.log10(m2 / (1 + NZ["NAT_RRAT"]) / NZ["MSUNE"])
    rho5 = 500 * cosmology.getCurrent().rho_c(z) * h ** 2 * 1e9 if R5 else 0; RG = F.RG
    for l in lam:
        try: M = Mb + NZ["zn1_fn"](foot, "A_c2b_refit", dict(Mb=Mb * l, rta=rta * l ** (1 / 3), Mfair=NS["NAT_RRAT"] * Mbt * l, R500=R5), z)(RM)
        except RuntimeError: o.append((np.full(len(NS["RF"]), np.nan), np.full(len(NS["RF"]), np.nan), np.full(len(RG), np.nan), np.nan)); continue        # no fair-share radius at this lambda: the node is left out
        Sig = NS["project_floor"](np.gradient(M, RM) / (4 * np.pi * RM ** 2)); m = M / F.MSUN; y = np.log(np.maximum(m, 1e-9) / (4 / 3 * math.pi * RG ** 3 * rho5)); k = np.where((y[:-1] > 0) & (y[1:] <= 0) & (RG[:-1] > .1))[0][0]; lr = np.log(RG[k]) + y[k] / (y[k] - y[k + 1]) * np.log(RG[k + 1] / RG[k]); o.append((NS["dsig_from_sig"](Sig) / KG, Sig / KG, m, math.log10(4 / 3 * math.pi * rho5) + 3 * lr / math.log(10)))
    return NS["RF"].copy(), [q[0] for q in o], [q[1] for q in o], [q[2] for q in o], np.array([q[3] for q in o]), x
il = lambda Rp, y, R: np.exp(np.interp(np.log(R), np.log(Rp), np.log(np.maximum(y, 1e-30))))
if PART == "hsc":
    N = ro(os.path.join(MIC, "mic1_hsc.py"), "use = [c for c in", "mic1_ro"); E, I = N["E"], N["I"]; F = E["F"]; lgF, _ = I.GAS["G0"]; fs = N["fs_of"]("S1", lgF); C = [(j, c) for j, b in enumerate(N["BINS"]) for c in E["ZB"][b] if c["name"] not in E["NOGAS"]]; D = [E["dset"](b) for b in N["BINS"]]; at_h(E); K = max(len(d[0]) for d in D)
    q = np.array([qz(F, c["cat_z"]) for _, c in C]); mg = np.array([c["MGAS500"] * 1e11 * 10 ** lgF[c["tercile_like"]] for _, c in C]) * q ** 2.5; f = np.array([fs(c) for _, c in C]); z = np.array([c["cat_z"] for _, c in C]); R5 = np.array([c["R500_kpc"] / 1e3 for _, c in C]) * q; T = np.full((len(C), 9, K), np.nan); L = np.zeros((len(C), 9)); xb = np.zeros(len(C))
    for i, (j, c) in enumerate(C):
        r = D[j][0]
        if model == "lcdm": L[i] = math.log10(mg[i] * (1 + f[i]) / FG) + GRID; T[i, :, :len(r)] = [shear(E, 10 ** l, z[i], r, c["Lz"], q[i]) for l in L[i]]
        else: Rp, ds, sg, _, L[i], xb[i] = fb(F, mg[i], R5[i], z[i], f[i]); T[i, :, :len(r)] = [q[i] * il(Rp, a, q[i] * r) / (1 - c["Lz"] * q[i] * il(Rp, b, q[i] * r)) for a, b in zip(ds, sg)]
    X.update(bin=np.array([j for j, _ in C]), W=np.array([c["W"] for _, c in C]), **{f"{k}{j}": D[j][i] for j in range(3) for i, k in enumerate("Rds")})
if PART == "kids":
    S = ro(os.path.join(D21, "LSC1_one_lensing_scale", "lsc1_scale.py"), "KD = {", "lsc1_ro"); sys.path.insert(0, MIC); import mic1_inputs as I; from astropy.io import fits; E = S["E"]; F = E["F"]; lgF, _ = I.GAS["G0"]; k = S["KiDS"](S["LEGP"], S["CAL"]["LEGACY"]["bin"]); Z = np.load(S["LEGP"], allow_pickle=True); t3 = np.digitize(k.mg, np.quantile(k.mg, [1 / 3, 2 / 3])); H = fits.open(os.path.join(REPO, "real_research", "data", "erass1cl_primary_v3.2.fits"))[1].data; ix = {str(q).strip(): j for j, q in enumerate(H["NAME"])}; J = np.array([ix[str(q).strip()] for q in Z["name"]]); KT = np.asarray(H["KT"], float)[J]; r5 = np.asarray(H["R500"], float)[J] / 1e3
    f = np.array([I.fstar(m, M, z, "S1", lgF[t]) for m, M, z, t in zip(k.mg, k.M, k.z, t3)]); q = np.array([qz(F, z) for z in k.z]); mg = k.mg * np.array([10 ** lgF[t] for t in t3]) * q ** 2.5; z = k.z; R5 = r5 * q; LZ = [E["lens_w"](x)["Lz"] for x in z]; at_h(E); RA = S["RALL"]; r = RA.reshape(8, 9); bn = lambda v: (v.reshape(8, 9) * r).sum(1) / r.sum(1); T = np.zeros((len(z), 9, 8)); L = np.zeros((len(z), 9)); xb = np.zeros(len(z)); ok = np.isfinite(KT) & (KT > 0); xk = np.log10(np.where(ok, KT, 1)); Tt = np.where(ok, np.digitize(xk, np.quantile(xk[ok], [1 / 3, 2 / 3])), -1)
    for i in range(len(z)):
        if model == "lcdm": L[i] = math.log10(mg[i] * (1 + f[i]) / FG) + GRID; T[i] = [bn(shear(E, 10 ** l, z[i], RA, LZ[i], q[i])) for l in L[i]]
        else: Rp, ds, sg, _, L[i], xb[i] = fb(F, mg[i], R5[i], z[i], f[i]); T[i] = [bn(q[i] * il(Rp, a, q[i] * RA) / (1 - LZ[i] * q[i] * il(Rp, b, q[i] * RA))) for a, b in zip(ds, sg)]
    X.update(t3=t3, Tt=Tt, nv=k.nv, WB=k.WB)
if PART == "efeds":
    C = ro(os.path.join(UP, "CAG5_efeds_spt_lensing_amplitude", "cag5_grade.py"), "E1 = {}\n", "cag5_ro"); F, W, G0 = C["F"], C["W45"], C["G0"]; z0 = .35; FS = (0.37159072056518117, 0.5953402660731781); MM = (2e14, 5e13); q0 = qz(F, z0); BE = C["BE1"]; m0 = np.array([C["Mg_rel"](M, z0, G0["Ag"], G0["Bg"], G0["gg"], G0["dg"]) for M in MM]); r0 = np.array([C["r500"](M, z0) for M in MM]); dat = np.array([math.log10(C["nfw_band"](C["bWL"](M, z0, W["A"], W["B"], W["g"]) * M, z0, BE, "diemer15")) for M in MM]); cosmology.setCosmology(f"cld_{h}", dict(flat=True, H0=100 * h, Om0=.3, Ob0=.048, sigma8=.81, ns=.96))
    q = np.full(2, q0); mg = m0 * q0 ** 2.5; f = np.array(FS); z = np.full(2, z0); R5 = r0 * q0; T = np.zeros((2, 9, 1)); L = np.zeros((2, 9)); xb = np.zeros(2)
    for i in range(2):
        if model == "lcdm":
            L[i] = math.log10(mg[i] * (1 + f[i]) / FG) + GRID
            for j, l in enumerate(L[i]): Mh = 10 ** l * h; pr = profile_nfw.NFWProfile(M=Mh, c=concentration.concentration(Mh, "500c", z0, model="diemer15"), z=z0, mdef="500c"); T[i, j, 0] = np.mean(q0 * pr.deltaSigma(q0 * BE * 1e3 * h) * h * 1e-6)
        else: Rp, ds, sg, _, L[i], xb[i] = fb(F, mg[i], R5[i], z0, f[i]); T[i, :, 0] = [np.mean(q0 * il(Rp, a, q0 * BE)) for a in ds]
    X.update(dat=dat, BE=BE)
if PART == "pointed":
    D = ro(os.path.join(UP, "CAG2_per_cluster_lensing_amplitude", "cag2_grade.py"), "RES = dict(tag=TAG, sets={}, checks={})", "cag2_ro"); F = D["F"]; sys.path.insert(0, MIC); import mic1_inputs as I; ST = I.ST; p5 = os.path.join(UP, "CAG5_efeds_spt_lensing_amplitude", "cag5_grade.py"); C5 = ro(p5, "E1 = {}\n", "cag5_ro"); row, ml, ap, gz, gm, gr, gf = [], [], [], [], [], [], []
    for sn in ("S4", "S1", "S2", "S3"):
        w = []
        for c in D[sn]:
            sp = D["spec_of"](sn, c); m5 = sp["Mg"] * (D["shape_ratio"](sp["Rg"], sp["R500"]) if abs(sp["Rg"] - sp["R500"]) > 1e-6 else 1.) * 1e14; w.append((None if c.get("LK") is None else .75 * c["LK"] * 1e12 * 1.07 / m5) if sn == "S1" else ST.mstar_a22({"S2": c.get("M_lens"), "S3": c.get("M500_U16"), "S4": c.get("M500MT")}[sn] * 1e14, c["z"], .07, 1.) / m5); row.append({"S4": 11, "S1": 12, "S2": 13, "S3": 14}[sn]); ml.append(sp["ML"] * 1e14); ap.append(sp["ap"]); gz.append(c["z"]); gm.append(m5); gr.append(sp["R500"])
        md = np.median([v for v in w if v is not None]); gf += [md if v is None else v for v in w]
    SP = json.load(open(os.path.join(UP, "CAG5_efeds_spt_lensing_amplitude", "cag5_spt.json"))); BD = {}; s5 = [(SP["schrabback"][k], SP["chiu2018"][k]) for k in SP["matched"]]; md = np.median([c["Mstar"] / c["MICM"] for _, c in s5 if c["Mstar"]])
    for u, c in s5: t = "T7" if "T7" in u else "T9"; BD[len(row)] = (.5, 1.5) if t == "T7" else (.5, .9); row.append(15); ml.append(u[t]["M500"] * 1e14); gz.append(c["z"]); gm.append(c["MICM"]); gr.append(C5["r500"](c["M500"], c["z"])); ap.append(gr[-1]); gf.append((c["Mstar"] / c["MICM"] if c["Mstar"] else md) * 1.07)
    q = np.array([qz(F, z) for z in gz]); from astropy.io import fits; DX = os.path.join(REPO, "real_research", "data", "xcop"); li = lambda r, y, t: float(10 ** np.interp(np.log10(t), np.log10(r), np.log10(y))); XR = (.1, .2, .3, .5, .7); xd = {}
    for k in sorted(os.listdir(DX)):
        d = os.path.join(DX, k)
        if not os.path.exists(os.path.join(d, f"{k}_mstar.fits")): continue
        with fits.open(os.path.join(d, f"{k}_hydro_mass.fits")) as H: hm = H[1].data.copy(); r5 = H[1].header["R500"]; zz = float(H[1].header["REDSHIFT"])
        with fits.open(os.path.join(d, f"{k}_fgas_profile.fits")) as H: g = H[1].data.copy(); rg = H[1].header["R500"]
        xd[len(row)] = [li(hm["RADIUS"], hm["M_FORW"], x * r5) for x in XR]; row.append(16); ml.append(np.nan); ap.append(r5 / 1e3); gz.append(zz); gm.append(li(g["RADIUS"] * rg, g["MGAS"], r5)); gr.append(r5 / 1e3); gf.append(.1211)
    q = np.r_[q, np.ones(len(xd))]; z = np.array(gz); f = np.array(gf); mg = np.array(gm) * q ** 2.5; R5 = np.array(gr) * q; nn = len(row); T = np.full((nn, 9, 5), np.nan); L = np.zeros((nn, 9)); xb = np.zeros(nn); hh = h
    for i in range(nn):
        h = .7 if i in xd else hh; n["h"] = h; cosmology.setCosmology(f"cldp_{h}", dict(flat=True, H0=100 * h, Om0=.3, Ob0=.048, sigma8=.81, ns=.96)); A = (np.array(XR) if i in xd else np.array([1.])) * ap[i] * q[i]
        if model == "lcdm":
            L[i] = math.log10(mg[i] * (1 + f[i]) / FG) + GRID
            for j, l in enumerate(L[i]): Mh = 10 ** l * h; T[i, j, :len(A)] = 10 ** l / q[i] if row[i] == 15 else profile_nfw.NFWProfile(M=Mh, c=concentration.concentration(Mh, "500c", z[i], model="diemer19"), z=z[i], mdef="500c").enclosedMass(A * 1e3 * h) / h / q[i]
        else:
            Rp, ds, _, mt, L[i], xb[i] = fb(F, mg[i], R5[i], z[i], f[i])
            if row[i] == 15:
                Bd = C5["band"](*BD[i]); cosmology.setCurrent(C5["cosmo"]); T[i, :, 0] = [np.nan if np.isnan(a[0]) else C5["m_eq"](float(np.mean(q[i] * il(Rp, a, q[i] * Bd))), z[i], Bd, "diemer19") for a in ds]
            else: T[i, :, :len(A)] = [np.exp(np.interp(np.log(A), np.log(F.RG), np.log(np.maximum(m, 1e-30)))) / q[i] for m in mt]
    h = hh; X.update(row=np.array(row), ML=np.array(ml), ap=np.array(ap), xd=np.array([xd.get(i, [np.nan] * 5) for i in range(nn)]))
np.savez(os.path.join(HERE, "cache", f"{model}_{PART}_{hs}.npz"), L=L, T=T, mg=mg, f=f, z=z, q=q, R5=R5, xb=xb, **X); print(model, PART, hs, "clusters", len(z), "shape", T.shape, f"{time.time() - T0:.0f} s", "nodes left out", int(np.isnan(L).sum()), "at lambda 1", int(np.isnan(L[:, 3]).sum()))
