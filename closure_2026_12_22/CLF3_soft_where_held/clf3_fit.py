"""CLF3 step 3: the discs with this term's halos and clock fields. python3 -B clf3_fit.py <mock|real|mutate|calib|split> <foot> <row,row,...> [cut, for calib]. Rows are named in clf3_pull.py (H1_theta_mu: largest halos; H2_theta_mu: halos to at most k_min R_3); a row ending in _free is the power check, no stiffness outside. _own: the tail times the factor of clf3_push.py for the disc's own mass (DEPARTURES.md D5).
CLF2's fit program, its own lines: only the two arrays (near pull, tail) and the names are exchanged here. Rules FROZEN_CRITERIA.md section 5, ADDENDUM_A1.md. Footings never pooled."""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); C2 = os.path.join(os.path.dirname(HERE), "CLF2_how_stiff_is_the_clock"); mode, foot, rows = sys.argv[1:4]; ONLY = sys.argv[4] if len(sys.argv) > 4 else ""
src = open(C2 + "/clf2_fit.py").read(); SW = [
 ('T = np.load(SC + "/tail.npz"); jk = int(np.argmin(np.abs(T["KV"] - float(kk)))); jc = int(np.argmin(np.abs(E["KS"] - float(kk)))); near = E["dA"][:, :, jc, FI].astype(float); cov = E["nc"][:, :, jc] > 0; ', 'T = np.load(os.environ["CLF3_SCRATCH"] + "/pulls.npz"); NMS = [str(x) for x in T["NM"]]; TL, NR, NC = T["tail"], T["near"], T["nc"]; '),
 ('name = lambda m, md: f"{HERE}/clf2_fit_k{kk}_m{m}_{md}', 'name = lambda m, md: f"{MYDIR}/clf3_fit_{m}_{md}'),
 ('def run(m):\n', 'def run(m):\n    global near, cov\n    kd = m.split("_")[-1] if m.split("_")[-1] in ("free", "own") else ""; b_ = m[: -len(kd) - 1] if kd else m; iv = NMS.index(b_); near = NR[:, :, iv, FI].astype(float); cov = NC[:, :, iv, FI] > 0\n'),
 ('tail = 0 * near if m == "inf" else T["tail"][:, :, jk, int(np.argmin(np.abs(T["MU"] - float(m)))), FI].astype(float)', 'tail = TL[:, :, iv, FI, int(kd == "free")].astype(float) * (OWN(b_)[:, None, None] if kd == "own" else 1)'),
 ('P(f"CLF2, {mode}, {foot}: halos end at {kk} R_3, mu_K = {m} per Mpc.', 'P(f"CLF3, {mode}, {foot}: row {m}.'), ('P(f"WORD {foot} | k {kk} mu_K {m}: {wd}', 'P(f"WORD {foot} | {m}: {wd}'), ('P(f"CALIBRATION {foot} mu_K {m}:', 'P(f"CALIBRATION {foot} {m}:')]
for a, b in SW: assert src.count(a) == 1, a[:60]; src = src.replace(a, b)
def OWN(row):
    import numpy as np
    SC = os.environ["CLF3_SCRATCH"]; Z = np.load(f"{SC}/own_{row.split('_')[1]}.npz"); return np.interp(np.log10(np.load(SC + "/ownmass.npy")), Z["lg"], Z[row][("canonical", "alt").index(foot)])
sys.argv = ["x", mode, foot, "1", rows] + ([ONLY] if ONLY else []); exec(compile(src, "clf2", "exec"), {"__name__": "__main__", "__file__": C2 + "/clf2_fit.py", "MYDIR": HERE, "OWN": OWN})
