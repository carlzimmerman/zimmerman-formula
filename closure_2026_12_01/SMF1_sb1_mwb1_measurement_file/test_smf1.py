#!/usr/bin/env python3
"""SMF1 tests K1-K5 (criteria 3181e05a15), Gaia DR3 only, NON-SCORING. SMF1_MUTATE=1|2 for the twins (exit 1 = bites).
  python3 -B test_smf1.py
kappa = 1/2 FITTED; footings never pooled; not theory closed. DR3 labels printed here are not results.
"""
import hashlib, importlib.util, json, math, os, subprocess, sys, tempfile
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
SB1 = os.path.join(ROOT, "closure_2026_11_25/SB1_self_built_dr4_curve/sb1_dr3.json")
MWP = os.path.join(ROOT, "closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_score.py")
LFP = os.path.join(ROOT, "closure_2026_11_28/LFL1_like_for_like_milky_way/lfl1_score.py")
MW_SHA = "661cc415916148558b59ecbcf371cb5e79f9b86228614ce4702bef7ee962f6dd"
ok = []
def check(n, c): ok.append(bool(c)); print(f"[{'PASS' if c else 'FAIL'}] {n}")
def imp(name, path):
    s = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m

out = os.path.join(HERE, "rehearsal_dr3") if os.environ.get("SMF1_MUTATE", "0") == "0" else tempfile.mkdtemp()
r = subprocess.run([sys.executable, "-B", os.path.join(HERE, "smf1_build.py"), "--run", "dr3", "--input", SB1, "--out-dir", out],
                   capture_output=True, text=True, env=os.environ)
print(r.stdout.strip() or r.stderr.strip())
A = json.load(open(os.path.join(out, "sb1_dr3_mwb1.json"))); V2 = json.load(open(os.path.join(out, "sb1_dr3_mwb1_random_only.json")))
sb1 = json.load(open(SB1)); c = A["curve"]

# K1 schema
keys = {"id", "R0_kpc", "gaia_release", "published", "ref", "curve"} <= set(A) and {"R", "V", "sigma_stat", "norm_frac", "R_stretch_frac"} <= set(c)
n = len(c["R"])
check("K1 schema: keys present, no scalars, R0 8.178, norm_frac 0.03, R_stretch 0", keys and "scalars" not in A and A["R0_kpc"] == 8.178 and c["norm_frac"] == 0.03 and c["R_stretch_frac"] == 0.0)
check(f"K1 lengths equal ({n}), R increasing, all R <= 27.5, V > 0, sigma > 0",
      len(c["V"]) == len(c["sigma_stat"]) == n and all(b > a for a, b in zip(c["R"], c["R"][1:])) and max(c["R"]) <= 27.5
      and min(c["V"]) > 0 and min(c["sigma_stat"]) > 0)
# K2 recomputation (independent of smf1_build.py)
want = [(R, V, math.sqrt(((hi - lo) / 2) ** 2 + ((0.03 if R <= 22.0 else 0.15) * V) ** 2))
        for R, V, lo, hi in zip(sb1["R"], sb1["vc"], sb1["lo"], sb1["hi"]) if R <= 27.5 and V > 0]
check(f"K2 kept bins = SB1 bins with R <= 27.5 and V > 0 ({len(want)})", len(want) == n and all(w[0] == R for w, R in zip(want, c["R"])))
check("K2 sigma_stat recomputed to 1e-12 relative", len(want) == n and all(abs(w[2] - s) <= 1e-12 * w[2] for w, s in zip(want, c["sigma_stat"])))
check("K2 variant: sigma_stat = bootstrap half-width alone", all(abs(s - (hi - lo) / 2) <= 1e-12 * s for s, (R, V, lo, hi) in
      zip(V2["curve"]["sigma_stat"], [(R, V, lo, hi) for R, V, lo, hi in zip(sb1["R"], sb1["vc"], sb1["lo"], sb1["hi"]) if R <= 27.5 and V > 0])))
# K3 MWB1 path
sha = hashlib.sha256(open(MWP, "rb").read()).hexdigest()
check(f"K3 mwb1_score.py sha256 pinned ({sha[:12]})", sha == MW_SHA)
MW = imp("mwb1_score", MWP); S = MW.Sealed(MW.load_sealed())
res = MW.score_analysis(S, A); P2 = ("P2_vector", "P2_V20", "P2_Vc_R0", "P2_slope_15_22", "P2_slope_15_27.5")
check("K3 MWB1 labels every P2 row on both footings", all(q in res[f]["labels"] for f in MW.FOOTS for q in P2))
for f in MW.FOOTS: print(f"   MWB1 [{f}] (DR3, NON-SCORING): " + "; ".join(f"{q} {res[f]['labels'][q]}" for q in P2))
# K4 LFL1 path
LF = imp("lfl1_score", LFP); H = LF.Halo(S); rl = LF.score(S, H, A)
check("K4 LFL1 gives a vector label on both footings", all("vector" in rl[f]["labels"] for f in MW.FOOTS))
for f in MW.FOOTS: print(f"   LFL1 [{f}] (DR3, NON-SCORING): vector {rl[f]['labels']['vector']}")
# K5 refusal
p = subprocess.run([sys.executable, "-B", MWP, "--score", os.path.join(out, "sb1_dr3_mwb1.json")], capture_output=True, text=True)
check("K5 mwb1_score.py --score refuses the DR3 file", p.returncode != 0 and "REFUSED" in (p.stdout + p.stderr))

print(f"{sum(ok)}/{len(ok)} checks pass" + (f" (SMF1_MUTATE {os.environ['SMF1_MUTATE']})" if os.environ.get("SMF1_MUTATE", "0") != "0" else ""))
sys.exit(0 if all(ok) else 1)
