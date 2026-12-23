"""RGS1: gathers the planted-bend tests into rgs1_mocks.out. python3 -B rgs1_mocks.py. A case whose planted bend does not come back is CLOSED (criteria, "Mocks")."""
import os, glob; H = os.path.dirname(os.path.abspath(__file__)); D = {}
for f in glob.glob(os.environ["RGS1_SCRATCH"] + "/mock_*.txt"): t = os.path.basename(f)[:-4].split("_"); D.setdefault((t[1], t[2]), []).extend(l.rstrip("\n").split("|") for l in open(f))
O = open(H + "/rgs1_mocks.out", "w"); n = bad = 0
for (l, f), r in sorted((k, v) for k, v in D.items() if v):
    r = {x[1]: x for x in r}; n += len(r); b = [x for x in r.values() if x[0] != "PASS"]; bad += len(b); m = f"{l} {f}: {len(r)} cases, {len(b)} closed; largest scatter over stated error {max(float(x[2]) for x in r.values()):.2f}"; print(m); print(m, file=O)
    for x in r.values(): print(f"   {x[0]} {x[1]} (error x {x[2]}): {x[3]}", file=O)
m = f"{n} cases, {bad} closed"; print(m); print(m, file=O)
