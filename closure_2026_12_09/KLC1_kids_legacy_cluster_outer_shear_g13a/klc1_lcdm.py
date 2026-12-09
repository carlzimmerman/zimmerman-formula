#!/usr/bin/env python3
"""KLC1 LCDM information row (KLC1_CRITERIA.md section 7): hsb1.py job RRC ((1 - b) 0.925 record-only central, RC) and
hsb1_a2.py job A2C (eRASS1 WL M500, q = 1), unchanged, on LFX1's harness, with the shear set redirected (klc1_site/
sitecustomize.py on PYTHONPATH). LFX1's and HSB1's texts are executed read-only with only their TMPDIR and cache paths
moved into this lane, so nothing is written into their folders. Also runs OFF (injection off = form B's reading).
    python3 klc1_lcdm.py --set K1000_COMMITTED|SETDIR --label LABEL [--jobs RRC,A2C,OFF] [--fs 0.034,0.0615]
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing; information only."""
import os, sys, json, types
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE))
LFXD = os.path.join(REPO, "closure_2026_12_08", "LFX1_like_for_like_fail_ledger"); HSBD = os.path.join(REPO, "closure_2026_12_08", "HSB1_hydrostatic_bias_g13a")
RB6 = os.path.join(REPO, "rebuild_2026_10_22"); X7D = os.path.join(RB6, "X7_cluster_core_significance"); X2D = os.path.join(RB6, "X2_cluster_outskirts")
A = sys.argv[1:]
def arg(k, d=None): return A[A.index(k) + 1] if k in A else d
SET = arg("--set", "K1000_COMMITTED"); LABEL = arg("--label", "K0"); JOBS = arg("--jobs", "RRC,A2C,OFF").split(","); FSL = arg("--fs", "0.034,0.0615").split(",")
RED = {}
if SET != "K1000_COMMITTED":
    sd = os.path.abspath(SET)
    RED = {os.path.join(X7D, "x7_measure_percluster.npz"): os.path.join(sd, "x7_measure_percluster.npz"), os.path.join(X7D, "x7_analysis_results.json"): os.path.join(sd, "x7_analysis_results.json"),
           os.path.join(X2D, "x2_replay_percluster.npz"): os.path.join(sd, "x2_replay_percluster.npz")}
TMP = os.path.join(os.environ.get("KLC1_TMP", os.path.join(HERE, "tmp")), f"lcdm_{LABEL}"); os.makedirs(TMP, exist_ok=True)
os.environ["KLC1_REDIRECT"] = json.dumps(RED); os.environ["PYTHONPATH"] = os.path.join(HERE, "klc1_site"); os.environ["KLC1_HITLOG"] = os.path.join(TMP, "hits.log")
CJ = os.path.join(HERE, "cache_lcdm", LABEL); os.makedirs(CJ, exist_ok=True)
def sub(T, a, b):
    assert T.count(a) == 1, a; return T.replace(a, b)
def load_L():
    T = open(os.path.join(LFXD, "lfx1_g13a.py")).read()
    T = sub(T, 'os.environ["TMPDIR"] = os.path.join(HERE, "tmp_g13a")', f'os.environ["TMPDIR"] = {TMP!r}')
    T = sub(T, 'CJ = os.path.join(HERE, "cache_g13a"); os.makedirs(CJ, exist_ok=True)', 'CJ = None')
    T = T[:T.index('\nif __name__ == "__main__":')]
    M = types.ModuleType("lfx1_g13a"); M.__file__ = os.path.join(LFXD, "lfx1_g13a.py"); exec(compile(T, M.__file__, "exec"), M.__dict__); return M
def hsb(name, cj):
    L = load_L(); T = open(os.path.join(HSBD, name)).read()
    T = sub(T, 'spec = importlib.util.spec_from_file_location("lfx1_g13a", os.path.join(LFXD, "lfx1_g13a.py")); L = importlib.util.module_from_spec(spec); spec.loader.exec_module(L)', 'L = _KLC1_L')
    T = sub(T, 'os.environ["TMPDIR"] = os.path.join(HERE, "tmp")', f'os.environ["TMPDIR"] = {TMP!r}')
    T = sub(T, f'L.CJ = os.path.join(HERE, "{cj}")', f'L.CJ = {os.path.join(CJ, cj)!r}')
    T = T[:T.index('\nif __name__ == "__main__":')]
    g = {"__file__": os.path.join(HSBD, name), "__name__": "klc1_" + name, "_KLC1_L": L}; exec(compile(T, g["__file__"], "exec"), g); return g["L"]
L1 = hsb("hsb1.py", "cache_jobs") if any(j in JOBS for j in ("RRC", "OFF")) else None
L2 = hsb("hsb1_a2.py", "cache_a2") if "A2C" in JOBS else None
for j in JOBS:
    Lx = L2 if j == "A2C" else L1
    for fs in FSL:
        O = Lx.job(j, fs)
        for ft in ("canonical", "alt"):
            c = O["cells"][ft]; print(LABEL, j, fs, ft, " ".join(f"{h} M3 {c[h]['G-OUT-M3']['Z']:+.3f} (A {c[h]['G-OUT-M3']['meas']:.4f} pred {c[h]['G-OUT-M3']['pred']:.4f} s {c[h]['G-OUT-M3']['s']:.4f})" for h in ("h0672", "h0686")), flush=True)
hl = os.path.join(TMP, "hits.log"); n = len(open(hl).read().split()) if os.path.exists(hl) else 0
print(f"{LABEL} redirect hits {n}")
