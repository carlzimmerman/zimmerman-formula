#!/usr/bin/env python3
"""CLD01 (PLAN.md): shear profiles per cluster on a grid of lambda = baryons fallen in / baryons held. Nothing is compared with data here.
    python3 -I cld01_profiles.py B hsc|kids H LAMBDA [LAMBDA ...]     form B, layout 2 (the record's cold function for LAMBDA times the baryons) -> cache/B_<set>_<H>_<LAMBDA>.npz
    python3 -I cld01_profiles.py S hsc|kids H                         standard cosmology, M500 = LAMBDA x M_b(<R500) / 0.157, own distances    -> cache/S_<set>_<H>.npz
Same grader (ESH1), gas (G0), stars (S1) and distance conversion as the stored rows; other lanes are read only. kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import os, sys, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import warnings; warnings.filterwarnings("ignore")
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); D21 = os.path.dirname(os.path.dirname(HERE)); REPO = os.path.dirname(D21); CD = os.path.join(HERE, "cache"); os.makedirs(CD, exist_ok=True)
KIND, SET, H = sys.argv[1], sys.argv[2], float(sys.argv[3]); LAMS = [float(x) for x in sys.argv[4:]]; t0 = time.time(); RG = np.logspace(np.log10(0.05), np.log10(8.0), 72); LS = [1.0, 1.25, 1.5, 2.0, 3.0, 4.5]
def ro(path, cut, name, argv=None):
    src = open(path).read(); src = src[:src.index(cut)]; a = sys.argv; sys.argv = argv or [path]; ns = {"__file__": path, "__name__": name}; exec(compile(src, name, "exec"), ns); sys.argv = a; return ns
S = ro(os.path.join(D21, "LSC1_one_lensing_scale", "lsc1_scale.py"), "KD = {", "lsc1_ro"); E = S["E"]; F = E["F"]; sys.path.insert(0, os.path.join(D21, "MIC1_measured_inputs_clusters")); import mic1_inputs as I
lgF, slope = I.GAS["G0"]; E["NS"]["GC2_SLOPE"] = slope
if SET == "kids":
    from astropy.io import fits
    k = S["KiDS"](S["LEGP"], S["CAL"]["LEGACY"]["bin"], corr=True); X = np.load(S["LEGP"], allow_pickle=True); T3 = np.digitize(k.mg, np.quantile(k.mg, [1 / 3, 2 / 3])); FT = fits.open(os.path.join(REPO, "real_research", "data", "erass1cl_primary_v3.2.fits"))[1].data; ix = {str(q).strip(): j for j, q in enumerate(FT["NAME"])}; j = np.array([ix[str(q).strip()] for q in X["name"]])
    live = np.where((k.E < 1e8).any(1))[0]; Z, MG, R5 = k.z, k.mg * np.array([10 ** lgF[t] for t in T3]), np.asarray(FT["R500"], float)[j] / 1e3; FS = np.array([I.fstar(m, M, z, "S1", lgF[t]) for m, M, z, t in zip(k.mg, k.M, k.z, T3)]); NM = np.array(k.name); BIN = T3
else:
    C = [(b, c) for b, n in enumerate(("H_z1", "H_z2", "H_z3")) for c in E["ZB"][n] if c["name"] not in E["NOGAS"]]; live = np.arange(len(C)); Z = np.array([c["cat_z"] for _, c in C]); MG = np.array([c["MGAS500"] * 1e11 * 10 ** lgF[c["tercile_like"]] for _, c in C]); R5 = np.array([c["R500_kpc"] / 1e3 for _, c in C])
    FS = np.array([I.fstar(c["MGAS500"] * 1e11, c["M500cat"] * 1e13, c["cat_z"], "S1", lgF[c["tercile_like"]]) for _, c in C]); NM = np.array([c["name"] for _, c in C]); BIN = np.array([b for b, _ in C])
class Hook:
    """layout 2 of CFF1's addendum: the record's cold function for lam times the baryons; also keeps the baryon mass the rule reads"""
    def __init__(s, NZ): s.NZ, s.o, s.lam, s.x = NZ, NZ["zn1_fn"], 1.0, np.nan; NZ["zn1_fn"] = s
    def __call__(s, foot, tag, pp, z):
        M = s.NZ["zn1_m200_fs"](pp["Mb"], z)[0]; s.x = np.nan if M is None else float(np.log10(M / (1 + s.NZ["NAT_RRAT"]) / s.NZ["MSUNE"])); l = s.lam
        return s.o(foot, tag, pp if l == 1 else dict(pp, Mb=pp["Mb"] * l, Mfair=pp["Mfair"] * l, rta=pp["rta"] * l ** (1 / 3)), z)
if KIND == "B":
    hk = Hook(E["NZ"]); q = np.array([F.qd(z, H) for z in Z])
    for l in LAMS:
        f = os.path.join(CD, f"B_{SET}_{H}_{l}.npz")
        if os.path.exists(f): print(f, "exists"); continue
        hk.lam = l; A = np.zeros((4, len(live), len(RG)), "f4"); xs = []
        for n, i in enumerate(live):
            Rp, o = E["formb_full"](MG[i] * q[i] ** 2.5, R5[i] * q[i], Z[i], FS[i]); xs.append(hk.x)
            for a, (lab, m) in enumerate((("B", 0), ("B", 1), ("N", 0), ("N", 1))): A[a, n] = E["interp_log"](Rp, o[lab][m], RG)
        np.savez_compressed(f, ds=A[0], sg=A[1], dsN=A[2], sgN=A[3], x=np.array(xs), live=live, name=NM[live], z=Z[live], q=q[live], bin=BIN[live], Mb500=(MG * (1 + FS) * q ** 2.5)[live], Mg500=(MG * q ** 2.5)[live], fs=FS[live], R500=(R5 * q)[live], RG=RG); print(f"{SET} h {H} lambda {l}: {len(live)} clusters [{time.time() - t0:.0f} s]", flush=True)
else:
    RV = ro(os.path.join(D21, "JCF1_joint_cluster_fit", "jcf1_rival.py"), 'if part == "hsc":', "rival_ro", ["x", "hsc", str(H), "own"]); c = RV["at_h"](E); q = 0.7 / H; h = c.h; A = np.zeros((3, len(LS), len(live), len(RG)), "f4"); Mb = MG * (1 + FS) * q ** 2.5
    for n, i in enumerate(live):
        l2 = E["ds_lin"](RG, Z[i])
        for a, l in enumerate(LS):
            Mh = l * Mb[i] / 0.157 * h; cc = RV["concentration"].concentration(Mh, "500c", Z[i], model="diemer19"); p = RV["profile_nfw"].NFWProfile(M=Mh, c=cc, z=Z[i], mdef="500c"); A[0, a, n] = p.deltaSigma(RG * 1e3 * h) * h * 1e-6; A[1, a, n] = p.surfaceDensity(RG * 1e3 * h) * h * 1e-6
            A[2, a, n] = RV["hbias"].haloBias(RV["mass_defs"].changeMassDefinition(Mh, cc, Z[i], "500c", "200m")[0], Z[i], "200m", model="tinker10") * l2
    np.savez_compressed(os.path.join(CD, f"S_{SET}_{H}.npz"), ds=A[0], sg=A[1], two=A[2], lam=np.array(LS), live=live, name=NM[live], z=Z[live], q=np.full(len(live), q), bin=BIN[live], Mb500=Mb[live], RG=RG); print(f"standard {SET} h {H}: {len(live)} clusters [{time.time() - t0:.0f} s]")
