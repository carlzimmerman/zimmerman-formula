"""RGS1: SYN16's shielded discs and CLF1's family of laws solved again, each read through the old window (3 x 0.941 R_d) and the right one (3 k R_d). Their solvers, unedited; only the last step (ring heights -> w1) is done for both windows. No data.
python3 -B rgs1_rings.py shield <q index> ; family <lam> <h> ; join  ->  $RGS1_SCRATCH/shield.npz, family.npz, rgs1_rings.out"""
from rgs1_lib import *
import numpy as np, contextlib, io
import types; W = lambda k: Lane.wv(types.SimpleNamespace(np=np, sd=sys.modules["syn12_disc"]), k)
sys.path.insert(0, S15); import syn15_ring as r15; job = sys.argv[1]
if job == "shield":
    i = int(sys.argv[2]); src = open(S16 + "/syn16_shield.py").read(); av = sys.argv; sys.argv = ["x", str(i), "13"]; os.environ["SYN16_SCRATCH"] = SC + "/sh"; os.makedirs(SC + "/sh", exist_ok=True); sys.path.insert(0, S16); old = "W_ = WV @ np.linalg.pinv"; assert src.count(old) == 1
    exec(compile(src.replace(old, "W_ = WV2 @ np.linalg.pinv"), "shield", "exec"), {"__name__": "s", "__file__": S16 + "/syn16_shield.py", "WV2": np.stack([W(KOLD), W(KAP[0.2])])}); sys.exit(0)
if job == "family":
    lam, h = float(sys.argv[2]), float(sys.argv[3]); os.makedirs(SC + "/fam", exist_ok=True); src = open(C1 + "/clf1_ring.py").read().split('\nif __name__ == "__main__":')[0]; g = {"__name__": "g", "__file__": C1 + "/clf1_ring.py"}; exec(compile(src, "ring", "exec"), g); V = np.stack([W(KOLD), W(KAP[h])]); o = []
    def both(d, ret=False): S = 0.5 * (d["S"] + d["S"].T); S = S - np.diag(S.sum(1)); return V @ (np.linalg.pinv(S, rcond=1e-9) @ (d["E"] - d["m"]))
    g["B_of"] = both; M = g["Mesh"](**g["MESH"])
    for q in g["QS"]: o.append(g["bend"](M, q, lam, h)[0])
    np.savez(f"{SC}/fam/f_{lam}_{h}.npz", b=np.array(o), QG=g["QS"]); print(lam, h, np.array(o)[3], flush=True); sys.exit(0)
O = []; bad = 0
def ck(ok, m):
    global bad; bad += not ok; O.append(("PASS " if ok else "FAIL ") + m)
Z = [np.load(f"{SC}/sh/s_{i}.npz") for i in range(13)]; T = np.array([z["T"][0] for z in Z]); S = np.load(S16 + "/shield.npz"); d = np.abs(T[..., 0] - S["T"]).max() / np.abs(S["T"]).max(); ck(T.shape[:3] == S["T"].shape and d < 1e-4, f"shielded discs through the old window against SYN16's table: largest difference {d:.1e} of the largest bend"); np.savez(SC + "/shield.npz", T=T, QG=S["QG"], RS=S["RS"])
F = np.array([[np.load(f"{SC}/fam/f_{l}_{h}.npz")["b"] for h in HS] for l in LAMS]); R = np.load(C1 + "/ring.npz"); d = np.abs(F[..., 0] / R["b"] - 1).max(); ck((R["LAMS"] == LAMS).all() and d < 1e-3, f"family of laws through the old window against CLF1's table: largest relative difference {d:.1e}"); np.savez(SC + "/family.npz", b=F, LAMS=np.array(LAMS), QG=R["QG"])
for ih, h in enumerate(HS): O.append(f"height {h}: bend through the right window over the old one, form B's equation (lam 0), at q {R['QG'].round(2).tolist()}: {(F[0,ih,:,1]/F[0,ih,:,0]).round(3).tolist()}")
O.append("ALL PASS" if not bad else f"{bad} FAIL"); print("\n".join(O)); open(HERE + "/rgs1_rings.out", "w").write("\n".join(O) + "\n"); sys.exit(1 if bad else 0)
