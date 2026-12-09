"""LAW2 core: the measured-radius rows (raw HUDs, FRIDA, AGC 114905, SPARC R5, Coma), the typed variables V1-V9 + M1,
and LCU1's LCDM machinery executed read-only.  Spec: FROZEN_CRITERIA.md (82415f6ebd).
Adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled.  No network."""
import os, sys, json, math, csv, io, contextlib
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
C_LIGHT = 2.99792458e8; H0 = 5.79 * 9.3603e-11 / C_LIGHT        # forced: a0 = c H0 / 5.79 (canonical); used only in V9
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}

# ------------------------------------------------------------------ LCU1 executed up to its main block (read-only)
LCU = os.path.join(REPO, "closure_2026_11_19", "LCU1_lcdm_on_hud_wall", "lcu1.py")
_src = open(LCU).read(); _cut = _src.index("# ================================================================== main")
LC = {"__file__": LCU, "__name__": "lcu1_exec"}
_argv = sys.argv[:]; sys.argv = [LCU]
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(_src[:_cut], LCU, "exec"), LC)
sys.argv = _argv
G, MSUN, KPC = LC["G"], LC["MSUN"], LC["KPC"]
def nu_B(y): y = np.asarray(y, float); return 0.5 + np.sqrt(0.25 + 1.0 / y)

# ------------------------------------------------------------------ helpers from the record
sys.path.insert(0, os.path.join(REPO, "deepseek_push", "AGENTS_2026_12_09_WAVE2", "G10C_KEY"))
import keydata as KD                                                                  # noqa: E402
sys.path.insert(0, os.path.join(REPO, "closure_2026_12_09", "HLD1_holdout_survivor_test"))
with contextlib.redirect_stdout(io.StringIO()):
    import hld1_core as HC                                                            # noqa: E402
sys.path.insert(0, os.path.join(REPO, "closure_2026_12_09", "RAW10_g10c_raw_hi"))

def _all_huds():
    keep = dict(KD.I_FR); KD.I_FR.clear()
    try: rows = {r["name"]: r for r in KD.load_huds()}
    finally: KD.I_FR.update(keep)
    return rows

def incl_q(q, q0=0.30):
    c2 = (q * q - q0 * q0) / (1 - q0 * q0); return max(math.degrees(math.acos(math.sqrt(min(max(c2, 0.0), 1.0)))), 10.0)

def obj(group, name, R_kpc, Mb, Ms, Mgas, rh_kpc, inc, gbar=None, gobs=None, D=None):
    R = R_kpc * KPC
    gb = G * Mb * MSUN / R ** 2 if gbar is None else gbar
    return dict(group=group, name=name, R=R, R_kpc=R_kpc, Mb=Mb, Ms=Ms, Mgas=Mgas, rh=rh_kpc, inc=inc, gbar=gb, gobs=gobs, D=D or {})

def build():
    H = _all_huds(); out = []
    # L: raw HUDs (RAW10)
    for x in csv.DictReader(open(os.path.join(REPO, "closure_2026_12_09", "RAW10_g10c_raw_hi", "raw10_table.csv"))):
        if x["kind"] != "hud": continue
        h = H[x["name"]]; Mb = float(x["Mb"]); R = float(x["R_kpc"])
        gN = G * Mb * MSUN / (R * KPC) ** 2
        gobs = gN * float(nu_B(gN / A0["canonical"])) * 10 ** float(x["Delta_can"])
        out.append(obj("HUD", x["name"], R, Mb, h["Mstar"], h["Mgas"], h["rh"], incl_q(float(x["q"])), gbar=gN, gobs=gobs,
                       D={"canonical": float(x["Delta_can"]), "alt": float(x["Delta_alt"])}))
    # L: FRIDA (HLD1 lfl rows, measured HI inclination)
    fr = {f: HC.frida_rows(f) for f in ("canonical", "alt")}
    for r in fr["canonical"]:
        ft = dict(zip(HC.FEATS, r["x"])); Ms = 10 ** (ft["lms"] + 8); Mb = r["Mb"]; a0 = A0["canonical"]
        gN = r["y"] * a0; gobs = gN * r["nu"] * 10 ** r["D"]
        ra = [z for z in fr["alt"] if z["name"] == r["name"]][0]
        out.append(obj("FRIDA", r["name"], r["r_kpc"], Mb, Ms, Mb - Ms, 10 ** ft["lrh"], float(HC.H.T2[r["name"]][4]),
                       gbar=gN, gobs=gobs, D={"canonical": r["D"], "alt": ra["D"]}))
    # L: AGC 114905 (RAW_CUBE C+D central; baryons by the Leisman recipe)
    d = json.load(open(os.path.join(REPO, "deepseek_push/AGENTS_2026_12_10/RAW_CUBE/raw_cube_measure_agc114905_CD.json")))["row"]
    h = H["AGC 114905"]; Mb = h["Mstar"] + h["Mgas"]; R = d["R_kpc"]
    gobs = (d["central"]["v"] * 1e3) ** 2 / (R * KPC)
    gN = G * Mb * MSUN / (R * KPC) ** 2
    out.append(obj("AGC114905", "AGC 114905", R, Mb, h["Mstar"], h["Mgas"], h["rh"], d["central"]["i"], gbar=gN, gobs=gobs,
                   D={f: float(np.log10(gobs / (gN * nu_B(gN / A0[f])))) for f in A0}))
    # S: SPARC R5 (LCU1's objects: last three points)
    cat = KD.load_sparc_cat()
    for nm, s in LC["SOBJ"].items():
        R = float(np.mean(s["R"])); gb = float(10 ** np.mean(np.log10(s["gbar"]))); go = float(10 ** np.mean(np.log10(s["gobs"])))
        Ms = 10 ** s["lMs"]; Mb = 10 ** s["lMb"]
        out.append(obj("SPARC", nm, R, Mb, Ms, Mb - Ms, s["rh"], cat[nm]["inc"], gbar=gb, gobs=go,
                       D={f: float(np.log10(go / (gb * nu_B(gb / A0[f])))) for f in A0}))
    # C: Coma UDGs
    for r in HC.coma_rows("canonical"):
        ft = dict(zip(HC.FEATS, r["x"])); gN = r["y"] * A0["canonical"]
        out.append(obj("COMA", r["name"], r["r_kpc"], r["Mb"], r["Mb"], 0.0, r["r_kpc"], float("nan"), gbar=gN, D={"canonical": r["D"]}))
    return out

# ------------------------------------------------------------------ variables (SI + forced constants)
VARS = ["V1", "V2", "V3", "V4", "V5", "V6", "V7", "V8", "V9", "M1"]
VNAME = {"V1": "y = g_bar/a0", "V2": "tide (2 g/R) c^2/a0^2", "V3": "depth g R/c^2", "V4": "mass G M_b a0/c^4", "V5": "size R a0/c^2",
         "V6": "gas fraction", "V7": "Sigma_star/Sigma_0 at r_h", "V8": "R/r_h", "V9": "H0 t_dyn = H0 R/sqrt(gR)", "M1": "inclination (diagnostic)"}
def var(o, v, a0, units=(1.0, 1.0, 1.0)):
    """units = (L, T, Mass) factors: quantities re-expressed in those units; typed v must not change."""
    Lu, Tu, Mu = units
    g = o["gbar"] * Tu ** 2 / Lu; R = o["R"] / Lu; a = a0 * Tu ** 2 / Lu; c = C_LIGHT * Tu / Lu; Gs = G * Mu * Tu ** 2 / Lu ** 3
    M = o["Mb"] * MSUN / Mu; Ms = o["Ms"] * MSUN / Mu; rh = o["rh"] * KPC / Lu; h0 = H0 * Tu
    if v == "V1": return g / a
    if v == "V2": return 2 * g / R * c * c / (a * a)
    if v == "V3": return g * R / (c * c)
    if v == "V4": return Gs * M * a / c ** 4
    if v == "V5": return R * a / (c * c)
    if v == "V6": return o["Mgas"] / o["Mb"] if o["Mb"] > 0 else float("nan")
    if v == "V7": return (Ms / (2 * math.pi * rh * rh)) / (a / (2 * math.pi * Gs))
    if v == "V8": return R / rh
    if v == "V9": return h0 * R / math.sqrt(g * R)
    if v == "M1": return o["inc"]
    raise ValueError(v)
