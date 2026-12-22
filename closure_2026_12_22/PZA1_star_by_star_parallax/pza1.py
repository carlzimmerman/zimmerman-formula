"""PZA1 (criteria 2d01a3fc84). Usage: python3 pza1.py RUNDIR   (RUNDIR outside the repository)"""
import sys; sys.dont_write_bytecode = True
import csv, hashlib, json, os, re, shutil, subprocess
import numpy as np
from concurrent.futures import ThreadPoolExecutor
H = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(H, "..", "..")); REG = os.path.join(ROOT, "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/wide_binaries_dr4.csv"); PIPE = os.path.join(ROOT, "prep_2026/gaia_dr4_prep/wide_binary_pipeline.py")
sys.path.insert(0, os.path.dirname(PIPE)); import wide_binary_pipeline as wbp; sys.path.pop(0)
FIT = re.compile(r"^\s+catalog \[a0 (canonical|alt footing)\]\s+gamma_inf = ([0-9.]+) \+- ([0-9.]+)"); run = sys.argv[1]; os.makedirs(run, exist_ok=True); sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
COLS = "sep_kAU v_perp_kms M1_msun M2_msun d_pc l_gal b_gal pa_deg source_id1 source_id2 R_chance".split()
rows = list(csv.DictReader(open(REG))); assert sha(REG).startswith("43badf73ec687097"); c = {k: np.array([float(r[k]) for r in rows]) for k in COLS[:8]}
B = {r["source_id"]: r for r in csv.DictReader(open(os.path.join(H, "pza1_bias.csv")))}; S = np.load(os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract/stage_A.npz")); sid = S["source_id"]; o = np.argsort(sid); st = {}
for n in "12":
    i = np.array([int(r["source_id" + n]) for r in rows]); k = o[np.searchsorted(sid[o], i)]; assert np.all(sid[k] == i); st["p" + n], st["g" + n] = S["parallax"][k].astype(float), S["phot_g_mean_mag"][k].astype(float); st["b" + n] = np.array([float(B[r["source_id" + n]]["tentative_parallax_bias"]) for r in rows]); d = max(abs(st["p" + n] - np.array([float(B[r["source_id" + n]]["parallax"]) for r in rows]))); assert d < 1e-6, d
p1, p2, g1, g2, b1, b2 = (st[k] for k in ("p1", "p2", "g1", "g2", "b1", "b2")); d0 = 500 / p1 + 500 / p2; th = c["sep_kAU"] * p1; dpm = c["v_perp_kms"] * 1000 / (4.74047 * d0); med = float(np.median(np.r_[b1, b2])); cp = os.path.join(run, "wide_binary_pipeline.py"); shutil.copyfile(PIPE, cp); out = []
def say(s): print(s, flush=True); out.append(s)
def go(name, q1, q2):
    D = 500 / q1 + 500 / q2; sep = th / q1; M = [wbp.mass_of_MG(g - 5 * np.log10(D / 10)) for g in (g1, g2)]; v = 4.74047 * dpm * D / 1000; f = os.path.join(run, name + ".csv")
    if name == "S0": assert max(np.max(abs(sep / c["sep_kAU"] - 1)), np.max(abs(M[0] / c["M1_msun"] - 1)), np.max(abs(v / c["v_perp_kms"] - 1))) < 1e-9
    with open(f, "w", newline="") as h:
        w = csv.writer(h); w.writerow(COLS); [w.writerow([repr(float(sep[i])), repr(float(v[i])), repr(float(M[0][i])), repr(float(M[1][i])), repr(float(D[i]))] + [r[k] for k in COLS[5:]]) for i, r in enumerate(rows)]
    r = subprocess.run([sys.executable, "-B", cp, "--catalog", f], cwd=run, capture_output=True, text=True, env=dict(os.environ, OMP_NUM_THREADS="1")); z = {m.group(1).split()[0]: (float(m.group(2)), float(m.group(3))) for m in map(FIT.match, r.stdout.splitlines()) if m}; assert set(z) == {"canonical", "alt"}, r.stderr[-300:]
    return name, dict(fit=z, median_d=float(np.median(D)), beyond250=int(np.sum(D >= 250)))
J = [("S0", p1, p2), ("star by star", p1 - b1, p2 - b2), ("one shift", p1 - med, p2 - med), ("MUTATE wrong sign", p1 + b1, p2 + b2)]
say(f"PZA1: {len(rows)} pairs; bias median {med:+.4f} mas, 5 to 95 per cent {np.percentile(np.r_[b1, b2], 5):+.4f} to {np.percentile(np.r_[b1, b2], 95):+.4f}; pair partners differ by {np.median(abs(b1 - b2)):.4f} (median)")
with ThreadPoolExecutor(3) as ex: R = dict(ex.map(lambda j: go(*j), J))
s = R["S0"]["fit"]; ok = s["canonical"][0] == 1.1375 and s["alt"][0] == 1.1575; say(f"S0 gives the registered 1.1375 / 1.1575: {'PASS' if ok else 'FAIL, no number'}")
for n, x in R.items(): f = x["fit"]; say(f"{n:18s} canonical {f['canonical'][0]:.4f} +- {f['canonical'][1]:.4f} ({f['canonical'][0] - s['canonical'][0]:+.4f}) | alt {f['alt'][0]:.4f} +- {f['alt'][1]:.4f} ({f['alt'][0] - s['alt'][0]:+.4f}) | median distance {x['median_d']:.1f} pc, beyond 250 pc {x['beyond250']}")
m = R["MUTATE wrong sign"]["fit"]; say("MUTATE raises both: " + ("BITES" if all(m[k][0] > s[k][0] for k in m) else "DOES NOT BITE")); say("Registered labels unchanged (UNDECIDED both footings). Information only.")
open(os.path.join(H, "pza1.out"), "w").write("\n".join(out) + "\n"); json.dump(dict(median_bias=med, runs=R), open(os.path.join(H, "pza1.json"), "w"), indent=1)
