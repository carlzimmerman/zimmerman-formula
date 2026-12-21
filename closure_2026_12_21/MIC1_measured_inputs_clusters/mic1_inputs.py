#!/usr/bin/env python3
"""MIC1 inputs (FROZEN_CRITERIA.md, commit b832a2fdfc): measured stars and calibrated gas per cluster, for the KiDS sample (by name) and
the HSC sample (by catalogue gas tercile). Imported by mic1_kids.py and mic1_hsc.py; no lensing number is read here.
kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import importlib.util, json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); sys.dont_write_bytecode = True
_s = importlib.util.spec_from_file_location("sbc1_stars_ro", os.path.join(REPO, "closure_2026_11_19", "SBC1_cluster_stellar_budget", "sbc1_stars.py")); ST = importlib.util.module_from_spec(_s); _s.loader.exec_module(ST)
GD = json.load(open(os.path.join(REPO, "closure_2026_12_21", "GDC1_cluster_gas_decider", "gdc1.json"))); D, SD = GD["D"], GD["sD"]
S0, S1 = 2.7774425603108597, 2.825; FS0 = 0.034; REC = 0.005
A4 = [math.log10(x) for x in (1.406047524129914, 1.2941958414499861, 1.241652307592411)]        # terciles light, middle, heavy
A4ARF = [math.log10(x) for x in (1.3427649611378638, 1.2359474334445104, 1.1857687481671602)]   # A4's own ARF x1.1 factors
A4S = [math.log10(x) for x in (1.3931568029453032, 1.3001695780332903, 1.241652307592411)]      # A4's factors at slope 2.777
GAS = {"G0": ([REC] * 3, S0), "G1": (A4, S1), "Gcal": ([a - D for a in A4], S1), "Gcal+": ([a - D + SD for a in A4], S1), "Gcal-": ([a - D - SD for a in A4], S1),
       "GcalARF": ([a - D for a in A4ARF], S1), "Gcal2777": ([a - D for a in A4S], S0)}
STARS = {"S0": None, "S1": dict(icl=0.07, imf=1.0), "K18": dict(k18=True), "icl0": dict(icl=0.0, imf=1.0), "icl40": dict(icl=0.40, imf=1.0), "imf1.5": dict(icl=0.07, imf=1.5), "imf1.78": dict(icl=0.07, imf=10 ** 0.25),
         "S1x10": dict(icl=0.07, imf=10.0)}
def mstar(M500, z, star):
    r = STARS[star]; return ST.mstar_k18(M500) if r.get("k18") else ST.mstar_a22(M500, z, r["icl"], r["imf"])
def fstar(Mgcat, M500, z, star, lgF):
    """stars per unit CORRECTED gas; the record's 0.034 for S0"""
    return FS0 if STARS[star] is None else mstar(M500, z, star) / (Mgcat * 10 ** lgF)
CELLS = {  # tag: (stars, gas, extra)     the frozen list, plus the card's own star cells with the calibrated gas
    "MAIN": ("S1", "Gcal", {}), "S1_G0": ("S1", "G0", {}), "S1_G1": ("S1", "G1", {}), "Dminus": ("S1", "Gcal+", {}), "Dplus": ("S1", "Gcal-", {}), "ARF11": ("S1", "GcalARF", {}), "slope2777": ("S1", "Gcal2777", {}),
    "K18": ("K18", "Gcal", {}), "icl0": ("icl0", "Gcal", {}), "icl40": ("icl40", "Gcal", {}), "imf1.5": ("imf1.5", "Gcal", {}), "imf1.78": ("imf1.78", "Gcal", {}), "MUTATE": ("S1x10", "Gcal", {}),
    "S0_Gcal": ("S0", "Gcal", {}), "S0_G1": ("S0", "G1", {}), "S0_G0": ("S0", "G0", {})}
