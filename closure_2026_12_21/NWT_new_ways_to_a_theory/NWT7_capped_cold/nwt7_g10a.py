#!/usr/bin/env python3
"""NWT7 G10a: SPARC (QX8 / PD1 grader as DCS1 and HSX3 run it, line 0.0660) for g = f_law(g_bar) + g_cold, the cold part capped and not read.
Arms named as in nwt7_g11a.py. HSX3's hsx3.py section 2 is exec'd read-only for the grader.
    nice -n 10 python3 -B nwt7_g10a.py        -> nwt7_g10a.json / .out      (the frozen arms, finer scans, breaks, step 2's walls)
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, io, json, math, contextlib
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
os.environ.pop("MUTATE", None); sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); H3 = os.path.join(HERE, "..", "..", "HSX_healthy_screen_model_a", "HSX3_own_cold_field", "hsx3.py"); T = open(H3).read()
N = {"__file__": os.path.abspath(__file__), "__name__": "hsx3_lib"}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(T[:T.index("# =========================================================================================== 1. algebra")], H3, "exec"), N)
    exec(compile(T[T.index("# =========================================================================================== 2. SPARC"):T.index("# per-galaxy profiles on a fine grid")], H3, "exec"), N)
FEET, A0, G, MSUN, MPC, X, RC, GALS, f_law, lg, Mb_nodes = (N[k] for k in ("FEET", "A0", "G", "MSUN", "MPC", "X", "RHOC0", "GALS", "f_law", "lg", "Mb_nodes"))
RC70 = N["RHOC70"]; m = N["m_nfw"]
def sig3(Mb, a0, z=0.3):                                                 # as in nwt7_g11a.py
    rc = RC70 * (0.315 * (1 + z) ** 3 + 0.685); R = (3 * (1 + X) * Mb * MSUN / (800 * math.pi * rc)) ** (1 / 3)
    return (G * MSUN * (0.5 * Mb + np.sqrt(0.25 * Mb ** 2 + Mb * a0 * R * R / G / MSUN) + X * Mb) / R / 2) ** 1.5
def g_cold(nm, q, a0):
    base, *opt = nm.split(","); cf = float(opt[0][1:]) if opt else 1.0; Mb = Mb_nodes(q)[None, :]; Rm = q["Rm"][:, None]
    c = cf * 5.71 * ((1 + X) * Mb / (2e12 / 0.7)) ** -0.084; R200 = (3 * (1 + X) * Mb * MSUN / (800 * math.pi * RC70)) ** (1 / 3); tot = G * X * Mb * MSUN / Rm ** 2
    full = tot * m(np.minimum(Rm, R200) * c / R200) / m(c)
    if base == "LAW": return 0 * full
    if base == "DB": return full
    k = next(k for k in ("phaseball", "phase", "core", "ball") if base.startswith(k)); w = float(base[len(k):]) * (sig3(Mb, a0) / sig3(10 ** 10.75, a0) if k.startswith("phase") else 1.0)
    return np.minimum(tot if k.endswith("ball") else full, 4 * math.pi / 3 * G * w * RC * Rm)
def rms(nm, a0):
    wr2 = ws = 0.0
    for q in GALS:
        lgp = lg(f_law(q["GB"], a0) + g_cold(nm, q, a0)); OK, W = q["OK"], q["W"]; r = np.where(OK, np.log10(q["GO"])[:, None] - lgp, 0.0); Wm = np.where(OK, W[:, None], 0.0)
        a2, s = (Wm * r * r).sum(0), Wm.sum(0); k = int(np.argmin(a2 / np.maximum(s, 1e-300))); wr2 += a2[k]; ws += s[k]
    return float(math.sqrt(wr2 / ws))
GRID = ["DB", "LAW"] + [f"{l}{w}" for w in (3, 10, 30, 100, 300, 665, 2000) for l in ("ball", "core")]
FINE = [f"core{w}" for w in (40, 50, 60, 70, 80)] + ["ball60", "core60,c0.67", "core60,c1.5"] + [f"phase{w}" for w in (0.1, 0.15, 0.2, 30, 100, 300, 1000)]
if __name__ == "__main__":
    out = []; say = lambda s="": (print(s, flush=True), out.append(s)); RES = {}
    say("NWT7 G10a: SPARC rms, line 0.0660; law on baryons only, cold added as Newton. Information only; footings never pooled.")
    for nm in GRID + FINE:
        RES[nm] = {f: rms(nm, A0[f]) for f in FEET}; say(f"  {nm:14s} " + " / ".join(f"{RES[nm][f]:.4f} {'pass' if RES[nm][f] <= 0.0660 else 'FAIL'}" for f in FEET) + ("" if nm in GRID else "   (not in the word)"))
    ok = all(abs(RES[a][f] - v) < 6e-5 for a, vs in (("DB", (0.0644, 0.0720)), ("LAW", (0.0541, 0.0537))) for f, v in zip(FEET, vs)); say(f"controls DB and LAW equal DCS1's: {'PASS' if ok else 'FAIL'}")
    RES["controls_ok"] = ok; json.dump(RES, open(os.path.join(HERE, "nwt7_g10a.json"), "w"), indent=0); open(os.path.join(HERE, "nwt7_g10a.out"), "w").write("\n".join(out) + "\n"); sys.exit(0 if ok else 1)
