"""DPV1: low-z growth graded against DESI DR1 PV f sigma8 (z_eff 0.07) and the growth index gamma.
Prediction: CO1's form B linear content (CO1 RESULT 3408454953), recipe re-used unchanged. Reads CO1/FINAL4 read-only.
Writes dpv1.json / dpv1.out in this folder only."""
import json, math, os
import numpy as np
from classy import Class

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
CO1 = json.load(open(os.path.join(REPO, "closure_2026_11_09", "CO1_form_b_cosmology_computed", "co1_linear.json")))
F4 = json.load(open(os.path.join(REPO, "closure_2026_11_11", "FINAL4_growth_history", "final4.json")))
OUT = []
def P(s=""): print(s); OUT.append(s)

# ---- data (read from the papers after FROZEN_CRITERIA.md was written) ----
# fsigma8(z_eff = 0.07), sigma8 of total matter at z_eff (paper's Planck comparison 0.446 / 0.449 is at z_eff)
ZEFF = 0.07
DATA = {
    "D3_consensus": (0.4497, 0.0548),                     # 2512.03230 / 2512.03229 consensus
    "D1_MLfields": (0.483, math.hypot(0.5 * (0.080 + 0.043), 0.018)),  # 2512.03229, stat symmetrised (+) sys in quadrature
    "D2_corrfunc": (0.391, 0.5 * (0.080 + 0.081)),          # 2512.03230
}
G1 = (0.633, 0.024)          # Cortes et al. 2611.15881, w0wa background
G2 = (0.58, 0.11)            # DESI DR1 PV + ShapeFit (reported only; added after the freeze)

# ---- engines (CO1's recipe) ----
def class_B(pr):
    M = Class()
    M.set({'output': 'mPk', 'h': pr["h"], 'omega_b': pr["ob"], 'omega_cdm': pr["oc"], 'A_s': math.exp(pr["lnA"]) * 1e-10,
           'n_s': pr["ns"], 'tau_reio': pr["tau"], 'N_ur': 3.046, 'T_cmb': 2.7255, 'P_k_max_1/Mpc': 12.0, 'z_max_pk': 20.0})
    M.compute(); return M
NU = {'N_ur': 2.0328, 'N_ncdm': 1, 'm_ncdm': 0.06, 'T_ncdm': 0.71611, 'T_cmb': 2.7255}
def class_fid():
    M = Class()
    M.set(dict(output='mPk', h=0.6736, omega_b=0.02237, omega_cdm=0.1200, A_s=2.083e-9, n_s=0.9649, tau_reio=0.0544,
               **NU, **{'P_k_max_1/Mpc': 12.0, 'z_max_pk': 3.0}))
    M.compute(); return M
def class_w0wa(w0, wa, Om, H0):
    h = H0 / 100.0; onu = 0.06 / 93.14
    M = Class()
    M.set(dict(output='mPk', h=h, omega_b=0.02237, omega_cdm=Om * h * h - 0.02237 - onu, A_s=2.083e-9, n_s=0.9649,
               tau_reio=0.0544, Omega_Lambda=0.0, w0_fld=w0, wa_fld=wa, use_ppf='yes', **NU,
               **{'P_k_max_1/Mpc': 12.0, 'z_max_pk': 3.0}))
    M.compute(); return M
def fs8(M, z, dz=0.005):   # CO1's function, verbatim logic
    R8 = 8.0 / M.h(); return -(1 + z) * (M.sigma(R8, z + dz) - M.sigma(R8, max(z - dz, 0.0))) / (z + dz - max(z - dz, 0.0))
def gamma(M):
    zs = np.arange(0.05, 1.0, 0.05); H0 = M.Hubble(0.0); Om0 = M.Omega_m(); g = []
    for z in zs:
        Omz = Om0 * (1 + z) ** 3 * (H0 / M.Hubble(z)) ** 2
        g.append(math.log(M.scale_independent_growth_factor_f(z)) / math.log(Omz))
    return float(np.mean(g)), float(g[0]), float(g[-1])

def word(p):
    a = abs(p)
    return "PASSES" if a <= 2 else ("STILL FAILS" if a > 3 else "NO VERDICT")

models = {}
for ft in ("canonical", "alt"):
    models[f"formB_{ft}"] = class_B(CO1["C1"][ft]["pars"])
models["LCDM_P18"] = class_fid()
models["w0wa_DR2_DESY5"] = class_w0wa(-0.752, -0.86, 0.3191, 66.74)
models["w0wa_DR2_PantheonPlus_bracket"] = class_w0wa(-0.838, -0.62, 0.3114, 67.51)

# ---- known answers ----
KA = {}
KA["KA1"] = {ft: dict(got=fs8(models[f"formB_{ft}"], 0.295), want=CO1["C3"][ft]["rows"][0]["fs8_B"]) for ft in ("canonical", "alt")}
KA["KA2"] = dict(got=fs8(models["LCDM_P18"], 0.295), want=CO1["C3"]["canonical"]["rows"][0]["fs8_fid"])
for ft in ("canonical", "alt"): KA["KA1"][ft]["pass"] = abs(KA["KA1"][ft]["got"] - KA["KA1"][ft]["want"]) <= 1e-4
KA["KA2"]["pass"] = abs(KA["KA2"]["got"] - KA["KA2"]["want"]) <= 1e-4
gL = gamma(models["LCDM_P18"]); KA["KA3"] = dict(got=gL[0], pass_=0.545 <= gL[0] <= 0.56)
KA["KA4_posthoc"] = dict(got=fs8(models["LCDM_P18"], ZEFF), paper_planck=[0.446, 0.449], note="reported only")
KA_ok = all(KA["KA1"][ft]["pass"] for ft in ("canonical", "alt")) and KA["KA2"]["pass"] and KA["KA3"]["pass_"]
P("DPV1 known answers: " + json.dumps(KA, default=float))
P(f"KA all pass: {KA_ok}")

# ---- rows ----
res = {}
for name, M in models.items():
    f8 = fs8(M, ZEFF); g = gamma(M)
    rows = {k: dict(data=v[0], err=v[1], pull=(f8 - v[0]) / v[1]) for k, v in DATA.items()}
    for r in rows.values(): r["word"] = word(r["pull"]) if KA_ok else "NO VERDICT"
    gp = (g[0] - G1[0]) / G1[1]; gp2 = (g[0] - G2[0]) / G2[1]
    res[name] = dict(fs8_zeff=f8, sigma8_0=M.sigma8(), Omega_m=M.Omega_m(), f_zeff=M.scale_independent_growth_factor_f(ZEFF),
                     rows=rows, gamma_mean=g[0], gamma_z005=g[1], gamma_z095=g[2],
                     G1=dict(pull=gp, word=word(gp) if KA_ok else "NO VERDICT"), G2_reported=dict(pull=gp2))
    # FRAGILE: does D1 <-> D2 switch cross a line relative to the consensus word?
    ws = {rows[k]["word"] for k in rows}
    res[name]["fs8_word"] = rows["D3_consensus"]["word"]; res[name]["fragile"] = len(ws) > 1
    P(f"\n[{name}] sigma8 {M.sigma8():.4f} Om {M.Omega_m():.4f}; f(0.07) {res[name]['f_zeff']:.4f}; fs8(0.07) {f8:.4f}")
    for k, r in rows.items(): P(f"   {k:14s} {r['data']:.4f} +- {r['err']:.4f}: pull {r['pull']:+.2f} -> {r['word']}")
    P(f"   gamma (mean 0.05-0.95) {g[0]:.4f} [z0.05 {g[1]:.4f}, z0.95 {g[2]:.4f}]; G1 pull {gp:+.2f} -> {res[name]['G1']['word']}; "
      f"G2 (DESI 0.58+-0.11, reported) pull {gp2:+.2f}; FRAGILE across D1/D2/D3: {res[name]['fragile']}")

# ---- separation ----
sig = DATA["D3_consensus"][1]; sep = {}
for a in ("formB_canonical", "formB_alt"):
    for b in ("LCDM_P18", "w0wa_DR2_DESY5", "w0wa_DR2_PantheonPlus_bracket"):
        d = res[a]["fs8_zeff"] - res[b]["fs8_zeff"]; dg = res[a]["gamma_mean"] - res[b]["gamma_mean"]
        sep[f"{a}_vs_{b}"] = dict(d_fs8=d, in_sigma_D3=d / sig, d_gamma=dg, in_sigma_G1=dg / G1[1],
                                  separates=bool(abs(d / sig) >= 2 or abs(dg / G1[1]) >= 2))
P("\nSeparation (|delta| / sigma_data >= 2 separates):")
for k, v in sep.items(): P(f"   {k}: d fs8 {v['d_fs8']:+.4f} ({v['in_sigma_D3']:+.2f} sigma); d gamma {v['d_gamma']:+.4f} ({v['in_sigma_G1']:+.2f} sigma) -> {'SEPARATES' if v['separates'] else 'does not separate'}")

# ---- P-H: FINAL4 H_A (excluded history), reported only ----
ph = {}
la1 = math.log(1 / 1.295); lae = math.log(1 / (1 + ZEFF))
for ft in ("canonical", "alt"):
    p1 = F4["part1"][ft]; z = p1["z"]; r = p1["Dm_ratio_k0p1"]
    r0 = r[z.index(0.0)]; r1 = r[z.index(0.295)]
    rz = r0 + (r1 - r0) * (lae / la1); df = math.log(r0 / r1) / (0.0 - la1)
    M = models[f"formB_{ft}"]; fB = M.scale_independent_growth_factor_f(ZEFF); s8z = res[f"formB_{ft}"]["fs8_zeff"] / fB
    f8H = s8z * rz * (fB + df); pull = (f8H - DATA["D3_consensus"][0]) / DATA["D3_consensus"][1]
    ph[ft] = dict(ratio_zeff=rz, d_f=df, fs8_H=f8H, shift=f8H / res[f"formB_{ft}"]["fs8_zeff"], pull_D3=pull)
    P(f"\nP-H FINAL4 H_A [{ft}] (already EXCLUDED; reported only): D ratio {rz:.4f}, df {df:+.4f}, fs8 {f8H:.4f} (x {ph[ft]['shift']:.3f}), pull vs D3 {pull:+.2f}")

json.dump(dict(lane="DPV1", data=DATA, G1=G1, G2_reported=G2, zeff=ZEFF, KA=KA, KA_ok=KA_ok, rows=res, separation=sep, PH_reported=ph,
               note="kappa = 1/2 FITTED; not theory closed; adopts nothing"), open(os.path.join(HERE, "dpv1.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "dpv1.out"), "w").write("\n".join(OUT) + "\n")
