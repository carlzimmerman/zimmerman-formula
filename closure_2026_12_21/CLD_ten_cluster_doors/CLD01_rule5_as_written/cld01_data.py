#!/usr/bin/env python3
"""CLD01 (PLAN.md): the shear data and per-cluster weights the main script needs, copied once out of the record's own loaders (LSC1's KiDS class, ESH1's HSC sets).
    python3 -I cld01_data.py   -> cache/data.npz      Reads other lanes only; computes no model and compares nothing. Adopts nothing."""
import os, sys
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import warnings; warnings.filterwarnings("ignore")
import numpy as np
from astropy.io import fits
HERE = os.path.dirname(os.path.abspath(__file__)); D21 = os.path.dirname(os.path.dirname(HERE)); REPO = os.path.dirname(D21)
def ro(path, cut, name):
    src = open(path).read(); src = src[:src.index(cut)]; a = sys.argv; sys.argv = [path]; ns = {"__file__": path, "__name__": name}; exec(compile(src, name, "exec"), ns); sys.argv = a; return ns
S = ro(os.path.join(D21, "LSC1_one_lensing_scale", "lsc1_scale.py"), "KD = {", "lsc1_ro"); E = S["E"]; O = {}
k = S["KiDS"](S["LEGP"], S["CAL"]["LEGACY"]["bin"], corr=True); X = np.load(S["LEGP"], allow_pickle=True); FT = fits.open(os.path.join(REPO, "real_research", "data", "erass1cl_primary_v3.2.fits"))[1].data; ix = {str(q).strip(): j for j, q in enumerate(FT["NAME"])}; j = np.array([ix[str(q).strip()] for q in X["name"]])
KT = np.asarray(FT["KT"], float)[j]; ok = np.isfinite(KT) & (KT > 0); xk = np.log10(np.where(ok, KT, 1)); fz = np.interp(k.z, S["CAL"]["zl"], S["CAL"]["LEGACY"]["bin"])          # temperature thirds as in jcf1_rival.py
O.update(k_name=np.array(k.name), k_z=k.z, k_nv=k.nv, k_W=k.WB, k_B=k.B, k_E=np.where(k.E < 1e8, k.E * fz[:, None], 0.0), k_T3=np.digitize(k.mg, np.quantile(k.mg, [1 / 3, 2 / 3])), k_Tt=np.where(ok, np.digitize(xk, np.quantile(xk[ok], [1 / 3, 2 / 3])), -1), k_Lz=np.array([E["lens_w"](z)["Lz"] for z in k.z]), k_r=S["RALL"], k_ed=S["ED"], k_mg=k.mg, k_M=k.M)
for b in ("H_z1", "H_z2", "H_z3"):
    R, d, s = E["dset"](b); C = [c for c in E["ZB"][b] if c["name"] not in E["NOGAS"]]; O.update({f"{b}_R": R, f"{b}_d": d, f"{b}_s": s, f"{b}_W": np.array([c["W"] for c in C]), f"{b}_Lz": np.array([c["Lz"] for c in C]), f"{b}_name": np.array([c["name"] for c in C])})
np.savez_compressed(os.path.join(HERE, "cache", "data.npz"), **O); print({a: np.shape(v) for a, v in O.items()})
