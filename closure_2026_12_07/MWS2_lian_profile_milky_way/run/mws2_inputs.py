#!/usr/bin/env python3
"""MWS2 inputs (no grade): the Lian+2025 density's own numbers on the record's grid, and the census table.
Writes run/mws2_inputs.json. mws2_common reads it.

census tags (each a five-variant band s = (M + k sigma) / 5.43e10, k = -1 ... 1, as in MWS1):
  mcm        control: McMillan's census, McMillan's shape (must equal MWS1's mcm outputs)
  N1         control: MWS1's N1 (Lian's total in McMillan's shape) (must equal MWS1's N1 outputs)
  L1         Lian's shape AND Lian's published (Gaia-recalibrated) normalisation: s1 is the density exactly as built
  L2         beside, not headline: the same shape at the paper's APOGEE normalisation (x 43.218 / 31.563)
  L1_MUTATE  mutation twin: L1's census numbers with the shape hook skipped (McMillan's shape)
"""
import contextlib, io, json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
import lian_profile as LP
SRC = os.path.join(ROOT, "campaign_fresh_gravity", "CFG532_mw_gaia_rotation_curves", "cfg532_mw_curves.py")
src = open(SRC).read(); head = src.split("\n# ------------------------------------------------------------------ controls\n")[0]
L = "CR, CV, CE = parse_compilation(REVIEW_TEX)"; assert head.count(L) == 1
head = head.replace(L, "CR, CV, CE = np.array([10.0, 20.0]), np.array([220.0, 200.0]), np.array([5.0, 5.0])")
N5 = {"__file__": SRC}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(head, "cfg532_head", "exec"), N5)
GR = N5["GR"]; rho_mcm_st = N5["ns"]["ns"]["rho_stars_only"]; R0 = N5["ns"]["R0"]
mg = lambda f: float(2 * np.sum(2 * math.pi * f(GR.RR, GR.ZZ) * GR.VOL))
Mg_mcm, Mg_L = mg(rho_mcm_st), mg(LP.rho_lian)
z = np.linspace(0, 5.0, 50001)
sig = lambda f, R: 2 * np.trapz(f(np.full_like(z, R), z), z) / 1e6
MCM = 5.43e10; REL = math.hypot(0.353, 0.148) / 2.607
M1 = MCM * Mg_L / Mg_mcm
M2 = M1 * 43.218 / 31.563
mws1 = json.load(open(os.path.join(ROOT, "closure_2026_12_07/MWS1_milky_way_stellar_mass_census/run/mws1_inputs.json")))["census"]["N1_Lian2025_total"]
Rr = np.linspace(0.0, 80.0, 8001)[1:]
Menc = lambda f, Rm: float(np.trapz(2 * math.pi * Rr[Rr <= Rm] * np.array([sig(f, r) * 1e6 for r in Rr[Rr <= Rm]]), Rr[Rr <= Rm]))
out = dict(
    lian=dict(M_grid=Mg_L, M_bulge=LP.M_BULGE, thick_share=LP.F_THICK, inner_fit_dex_per_kpc=float(LP.FIT[0]),
              Sigma_star_8p2=sig(LP.rho_lian, 8.2), Sigma_star_R0_record=sig(LP.rho_lian, R0),
              Sigma_disc_8p2=float(LP.sigma_disc(8.2)), M_disc_grid=Mg_L - LP.M_BULGE,
              M_inside_8p2_cyl=Menc(LP.rho_lian, 8.2)),
    mcmillan=dict(M_grid=Mg_mcm, Sigma_star_R0_record=sig(rho_mcm_st, R0), M_inside_8p2_cyl=Menc(rho_mcm_st, 8.2)),
    census={
        "mcm": dict(M=MCM, err=0.57e10, shape="mcmillan", role="control: McMillan"),
        "N1": dict(M=mws1["M"], err=mws1["err"], shape="mcmillan", role="control: MWS1 N1"),
        "L1": dict(M=M1, err=M1 * REL, shape="lian", role="HEADLINE: Lian shape + Lian published normalisation"),
        "L2": dict(M=M2, err=M2 * REL, shape="lian", role="beside: Lian shape at the APOGEE normalisation"),
        "L1_MUTATE": dict(M=M1, err=M1 * REL, shape="mcmillan", role="mutation twin: shape hook skipped"),
    })
json.dump(out, open(os.path.join(HERE, "mws2_inputs.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
