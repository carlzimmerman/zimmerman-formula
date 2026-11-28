#!/usr/bin/env python3
"""GS4P1: what acceleration scale does this one disc imply? POST HOC illustration for the paper; no verdict, no label.
Law: the record's canonical law g_N = g^2 / (g + a0), so a0 = g_obs (V_c^2 / V_bar^2 - 1) at R_e. V_c = 206 km/s at R_e = 7.39 kpc
(RC100, as the sealed plan takes it). V_bar^2 = stars (Freeman disc, the plan's function) + gas (exponential disc, R_g = R_d),
through the governing harness's own functions (imported, not edited). The stellar mass is moved by the plan's 0.2 dex systematic.
Gas masses: none; the public [CI](1-0) limit, dust and CO(4-3) values (CFG572, re-quoted); and the post hoc candidate's flux in
its cell (cia1_a1_results.json, mode P and mode E, and mode P corrected for a 248 km/s FWHM line), all at X_CI 1.9e-5, T_ex 25 K.
    python3 -B gs4p1_implied_a0.py
kappa = 1/2 FITTED; one disc excludes no model; not theory closed."""
import os, sys, json, math
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(REPO, "campaign_fresh_gravity", "CFG942_alma_scoring_readiness"))
sys.argv = [sys.argv[0]]; os.environ.pop("CFG942_KERNEL", None)
import cfg942_common as C
import cfg942_gs4 as G4

KPC = 3.0856775814913673e19; Vc = C.GS4["Vc"]; R = G4.RE; gobs = (Vc * 1e3) ** 2 / (R * KPC)
A1 = json.load(open(os.path.join(REPO, "closure_2026_11_28", "CIA1_gs4_24110_ci21_aperture_search", "cia1_a1_results.json")))["A1_2"]
lgm = lambda S: math.log10(C.mgas_ci21(S, G4.Z_LINE, G4.NU_OBS, X=1.9e-5))
FR = math.erf(100.0 / (math.sqrt(2) * 248.0 / 2.3548200450309493))
J = G4.J572
rows = [("no gas", None), ("[CI](1-0) limit (public)", J["CI10"]["logM"]["X_CI 1.9e-5"]), ("dust (public)", J["DUST"]["logM"]["alphaCO 4.36 (primary)"]),
        ("CO(4-3) (public)", J["CO43"]["logM"]["r41 0.37"]), ("candidate, mode P", lgm(A1["P"]["S"])), ("candidate, mode E", lgm(A1["E"]["S"])),
        ("candidate, mode P, line-corrected", lgm(A1["P"]["S"] / FR))]
Ez = math.sqrt(0.3 * (1 + G4.Z_LINE) ** 3 + 0.7)
out = []; res = dict(g_obs=gobs, rows=[])
def P(s=""): print(s); out.append(s)
P("GS4P1 implied a0 from one disc (POST HOC illustration; no verdict; one disc excludes no model). kappa = 1/2 FITTED; not theory closed.")
P(f"V_c {Vc:.0f} km/s at R_e {R} kpc: g_obs = {gobs * 1e10:.3f}e-10 m/s^2 = {gobs / 9.36e-11:.2f} x 9.36e-11 (canonical) = {gobs / 1.13e-10:.2f} x 1.13e-10 (alt)")
P(f"for scale: a0 proportional to H(z) at z = 1.9975 (E = {Ez:.3f}) would be {9.36e-11 * Ez * 1e10:.2f}e-10 (canonical) / {1.13e-10 * Ez * 1e10:.2f}e-10 (alt); the dark-energy-tracking branch 0.87 x a0")
P("a0 implied [1e-10 m/s^2] = g_obs (V_c^2 / V_bar^2 - 1); negative means the baryons alone already exceed the measured speed")
P("  M*     gas                                  log M_gas   V_bar [km/s]   a0 implied   at M* -0.2 dex   at M* +0.2 dex")
for lm in C.GS4["lmstars"]:
    for name, lg in rows:
        def a0(dm):
            vb2 = G4.v2s(lm + dm) + G4.v2g(lg, G4.RD); return gobs * (Vc ** 2 / vb2 - 1), math.sqrt(vb2)
        a, vb = a0(0.0); hi, _ = a0(-0.2); lo, _ = a0(+0.2)
        P(f"  {lm}  {name:36s} {('%.2f' % lg) if lg is not None else '  -- '}        {vb:6.1f}        {a * 1e10:+6.2f}        {hi * 1e10:+6.2f}           {lo * 1e10:+6.2f}")
        res["rows"].append(dict(Mstar=lm, gas=name, logMgas=lg, Vbar=vb, a0=a, a0_Mstar_minus=hi, a0_Mstar_plus=lo))
cand = [r for r in res["rows"] if r["gas"].startswith("candidate")]
lo = min(r["a0_Mstar_plus"] for r in cand); hi = max(r["a0_Mstar_minus"] for r in cand)
P(f"with the candidate's gas, over both stellar masses, the three flux readings and the 0.2 dex stellar systematic: a0 implied from {lo * 1e10:+.2f}e-10 to {hi * 1e10:+.2f}e-10 m/s^2")
P("that range holds zero (no extra acceleration needed), holds the framework's 0.94e-10 and 1.13e-10, and lies below a0 proportional to H(z)")
res["candidate_range"] = [lo, hi]
json.dump(res, open(os.path.join(HERE, "gs4p1_implied_a0.json"), "w"), indent=1)
open(os.path.join(HERE, "gs4p1_implied_a0.out"), "w").write("\n".join(out) + "\n")
