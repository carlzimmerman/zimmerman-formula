#!/usr/bin/env python3
"""CLD04: standard cosmology's KiDS rows (JCF1's rival, own distances) with no neighbours' term, the summed term (JCF1's stored rows) and the exclusion.
    python3 -I cld04_rival_kids.py 0.672|0.686   -> rival_kids_<h>.json     kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import json, math, os, sys
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import warnings; warnings.filterwarnings("ignore")
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); D21 = os.path.dirname(os.path.dirname(HERE)); REPO = os.path.dirname(D21); FG = .9 * .157; h = float(sys.argv[1]); q = .7 / h
sys.path.insert(0, HERE); import cld04_term as CT; sys.path.pop(0)
def ro(path, cut, name):
    src = open(path).read(); src = src[:src.index(cut)]; a = sys.argv; sys.argv = [path]; ns = {"__file__": path, "__name__": name}; exec(compile(src, name, "exec"), ns); sys.argv = a; return ns
S = ro(os.path.join(D21, "LSC1_one_lensing_scale", "lsc1_scale.py"), "KD = {", "lsc1_ro"); sys.path.insert(0, os.path.join(D21, "MIC1_measured_inputs_clusters")); import mic1_inputs as I; from astropy.io import fits
from colossus.halo import profile_nfw, concentration, mass_defs
E = S["E"]; NS, KG, MPC, MSUN = E["NS"], E["KG"], E["NS"]["MPC"], E["MSUN_"]; RG = NS["RG"]; lgF, slope = I.GAS["G0"]; k = S["KiDS"](S["LEGP"], S["CAL"]["LEGACY"]["bin"]); X = np.load(S["LEGP"], allow_pickle=True); t3 = np.digitize(k.mg, np.quantile(k.mg, [1 / 3, 2 / 3])); E_ = fits.open(os.path.join(REPO, "real_research", "data", "erass1cl_primary_v3.2.fits"))[1].data; ix = {str(a).strip(): j for j, a in enumerate(E_["NAME"])}; KT = np.asarray(E_["KT"], float)[np.array([ix[str(a).strip()] for a in X["name"]])]
fst = np.array([I.fstar(m, M, z, "S1", lgF[t]) for m, M, z, t in zip(k.mg, k.M, k.z, t3)]); mg = k.mg * np.array([10 ** lgF[t] for t in t3]); LZ = [E["lens_w"](z)["Lz"] for z in k.z]; RA = S["RALL"]; r = RA.reshape(8, 9); T = CT.Term(h); a_ = float(RG[-1])
ok = np.isfinite(KT) & (KT > 0); xk = np.log10(np.where(ok, KT, 1)); Tt = np.where(ok, np.digitize(xk, np.quantile(xk[ok], [1 / 3, 2 / 3])), -1); rows = {"G-IN-Mall": (np.ones(len(k.z), bool), [0, 1, 2]), **{f"G-MID-T{j + 1}": (Tt == j, [3, 4, 5]) for j in range(3)}, **{f"G-OUT-M{j + 1}": (t3 == j, [6, 7]) for j in range(3)}}
TM = {n: [] for n in ("none", "sum", "excl")}
for M, z, Lz in zip((mg + mg * fst) * q ** 2.5 / FG, k.z, LZ):
    T.use(); Mh = M * h; cc = concentration.concentration(Mh, "500c", z, model="diemer19"); p = profile_nfw.NFWProfile(M=Mh, c=cc, z=z, mdef="500c"); R = q * RA; ds = p.deltaSigma(R * 1e3 * h) * h * 1e-6; sg = p.surfaceDensity(R * 1e3 * h) * h * 1e-6; b = T.b(mass_defs.changeMassDefinition(Mh, cc, z, "500c", "200m")[0] / h, z)
    rh = p.density(RG * 1e3 * h) * h * h * 1e9; ad = np.maximum(rh, T.lin(RG, z, b)) - rh; Sg = NS["project_floor"](ad * MSUN / MPC ** 3); un = T.rhom(z) * ((4 / 3) * (a_ ** 3 - (a_ * a_ - R * R) ** 1.5) / R ** 2 - 2 * np.sqrt(a_ * a_ - R * R)) / 1e12
    for n, x in (("none", 0), ("sum", T.ds(R, z, b)), ("excl", np.interp(np.log(R), np.log(NS["RF"]), NS["dsig_from_sig"](Sg) / KG) - un)): TM[n].append(((q * (ds + x) / (1 - Lz * q * sg)).reshape(8, 9) * r).sum(1) / r.sum(1))
O = {n: {g: float(k.nv[w][:, b].sum() / (k.WB * np.array(v))[w][:, b].sum()) for g, (w, b) in rows.items()} for n, v in TM.items()}
st = json.load(open(os.path.join(D21, "JCF1_joint_cluster_fit", "cache", f"rival_kids_{h}_own.json")))["base"]; e = max(abs(O["sum"][g] - st[g]) for g in rows); print(f"h {h}: sum against JCF1's stored rows {e:.1e}: {'PASS' if e < 1e-6 else 'FAIL'}"); O["check"] = e
for g in rows: print(f"  {g:10s} data / prediction: none {O['none'][g]:.3f}  sum {O['sum'][g]:.3f}  exclusion {O['excl'][g]:.3f}   lg shift of the sum {math.log10(O['sum'][g] / O['none'][g]):+.4f}, exclusion {math.log10(O['excl'][g] / O['none'][g]):+.4f}")
json.dump(O, open(os.path.join(HERE, f"rival_kids_{h}.json"), "w"), indent=1)
