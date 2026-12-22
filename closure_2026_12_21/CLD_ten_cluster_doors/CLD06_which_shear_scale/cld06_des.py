#!/usr/bin/env python3
"""CLD06 step 5: the predictions a DES row needs. Form B (rule 5 as graded, 5.41 times the baryons inside the gas aperture) and standard cosmology (halo = baryons / (0.90 x 0.157)) for a fixed random draw of eRASS1 catalogue
clusters, from catalogue gas and MIC1's measured star shares, as CAG5 built the eFEDS row: band 0.714 to 3.05 Mpc, both h, record's and GLC3's (M1) gas beyond R500.
    python3 -I cld06_des.py k/n   (k = 0 .. n-1; one part per run, a minute or two) -> cache/des_<k>.json.   Stored lanes read only.   kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import json, math, os, sys, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import warnings; warnings.filterwarnings("ignore")
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); D21 = os.path.dirname(os.path.dirname(HERE)); REPO = os.path.dirname(D21); UP = os.path.join(REPO, "closure_2026_11_19"); t0 = time.time(); kk, nn = map(int, sys.argv[1].split("/")); NPER = 60; SPLIT = 2.5e14; FG = .90 * .157; REC = 10 ** .005
sys.path.insert(0, HERE); from cld06_lib import catalogue; sys.path.pop(0)
GP = os.path.join(UP, "GLC3_where_the_gas_went", "glc3_grade.py"); src = open(GP).read(); a = src.index("# ----------------------------------------------------------------------------------------------", src.index("def mode(m)")); G = {"__file__": GP, "__name__": "glc3_ro"}; av = sys.argv; sys.argv = [GP]; exec(compile(src[:a], "glc3_head", "exec"), G); sys.argv = av; D5, mode = G["D5"], G["mode"]
sys.path.insert(0, os.path.join(D21, "MIC1_measured_inputs_clusters")); import mic1_inputs as I; sys.path.pop(0)
from colossus.cosmology import cosmology; from colossus.halo import profile_nfw, concentration
c = catalogue(); g = (c["z"] > .1) & (c["z"] <= .6) & (c["ext"] >= 6) & (c["cr"] > .01) & (c["mg"] > 0) & (c["r5"] > 0); rng = np.random.default_rng(20261221); PICK = {}
for lab, a, b in (("light", 1e14, SPLIT), ("heavy", SPLIT, 1e15)): i = np.where(g & (c["M"] > a) & (c["M"] <= b))[0]; PICK[lab] = rng.choice(i, NPER, replace=False)
ids = [(lab, int(i)) for lab in PICK for i in PICK[lab]][kk::nn]; B = D5["BE1"]; OUT = {}
def lcdm(M, z, h):
    """JCF1's rule for the eFEDS row, standard cosmology's own distances: q = 0.7 / h"""
    cosmology.setCosmology(f"cld06_{h}", dict(flat=True, H0=100 * h, Om0=.3, Ob0=.048, sigma8=.81, ns=.96)); q = .7 / h; M = M * q ** 2.5; p = profile_nfw.NFWProfile(M=M * h, c=concentration.concentration(M * h, "500c", z, model="diemer15"), z=z, mdef="500c"); return float(np.mean(q * p.deltaSigma(q * B * 1e3 * h) * h * 1e-6))
for lab, i in ids:
    z, mg, r5, M = float(c["z"][i]), float(c["mg"][i]) * REC, float(c["r5"][i]) / 1e3, float(c["M"][i]); fs = float(I.fstar(mg / REC, M, z, "S1", .005)); o = dict(row=lab, z=z, M=M, mg=mg, r5=r5, fs=fs, cr=float(c["cr"][i]), ecr=float(np.clip((c["crh"][i] - c["crl"][i]) / 2 / c["cr"][i], 0, 1)), dec=float(c["dec"][i]))
    D5["cosmology"].setCosmology("cag5ref2", dict(flat=True, H0=70., Om0=.3, Ob0=.048, sigma8=.81, ns=.96))
    for m in ("base", "R2M1"):
        mode(m)
        for h in (.672, .686): o[f"{m}|canonical|{h}"] = D5["formb_band"](mg, r5, z, fs, h, B)["B"]
    o["R2M1|stars1.5|0.672"] = D5["formb_band"](mg, r5, z, fs * 1.5, .672, B)["B"]; o["R2M1|gas0.05|0.672"] = D5["formb_band"](mg * 10 ** .05, r5, z, fs / 10 ** .05, .672, B)["B"]
    if len(OUT) < 3: o["R2M1|alt|0.672"] = D5["formb_band"](mg, r5, z, fs, .672, B, "alt")["B"]
    for h in (.672, .686): o[f"lcdm|{h}"] = lcdm(mg * (1 + fs) / FG, z, h)
    o["lcdm|gas0.05|0.672"] = lcdm(mg * (10 ** .05 + fs) / FG, z, .672); o["lcdm|stars1.5|0.672"] = lcdm(mg * (1 + 1.5 * fs) / FG, z, .672); OUT[str(i)] = o
    if len(OUT) in (1, 5): print(f"{len(OUT)} clusters, {time.time() - t0:.0f} s", flush=True)
os.makedirs(os.path.join(HERE, "cache"), exist_ok=True); json.dump(OUT, open(os.path.join(HERE, "cache", f"des_{kk}.json"), "w")); print(f"part {kk} of {nn}: {len(OUT)} clusters, {time.time() - t0:.0f} s")
