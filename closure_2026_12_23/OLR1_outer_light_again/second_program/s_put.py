"""OLR1 second program, step 4: puts one set of random sums (old | rule | plain) into the copied tree, in the lanes' own files and format; nothing else in the files changes. Halves stay halves.
python3 -W ignore -B s_put.py KIND. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from s_common import *
import glob
KIND = sys.argv[1]; OLD = os.path.join(WORK, "old"); assert os.path.realpath(EXT) == EXT and EXT.endswith("olr1/second/_external_data")
def put(f, **o): np.savez(f + ".tmp.npz", **o); os.replace(f + ".tmp.npz", f)
def pieces(LANE, t): fs = sorted(glob.glob(os.path.join(WORK, f"sums_{LANE}_{KIND}", f"R{t}_*.npy"))); assert len(fs) == 10; return sum(np.load(f) for f in fs)
for f in sorted(glob.glob(OLD + "/clf5_blind/sum_*.npy")):
    n = os.path.basename(f); g = f if KIND == "old" or n.startswith("sum_l") else os.path.join(WORK, f"sums_clf5b_{KIND}", n); a, o = np.load(g), np.load(f, mmap_mode="r"); assert a.shape == o.shape and a.dtype == o.dtype; d = os.path.join(EXT, "clf5_blind", n); np.save(d + ".tmp.npy", a); os.replace(d + ".tmp.npy", d)
q = dict(np.load(OLD + "/clf5_sums.npz")); old = {k: q[k] for k in ("R0.2", "R0.3")}
if KIND != "old":
    for t in ("0.2", "0.3"): q["R" + t] = pieces("clf5", t); assert q["R" + t].shape == old["R" + t].shape
put(os.path.join(EXT, "clf5", "sums.npz"), **q); w = [q["R" + t][:, :, 2, :11].sum() / old["R" + t][:, :, 2, :11].sum() for t in ("0.2", "0.3")]
q = dict(np.load(OLD + "/kwh2b_sums.npz")); o = q["R"]
if KIND != "old": q["R"] = pieces("kwh2b", ""); assert q["R"].shape == o.shape
put(os.path.join(EXT, "kwh2b", "sums.npz"), **q); w.append(q["R"][:, :, :, 2, :11].sum() / o[:, :, :, 2, :11].sum())
s = f"{KIND}: put in place. Weight of the sources round the points over that round the old ones: CLF5's sums 0.2 and 0.3 behind {w[0]:.4f} {w[1]:.4f}, DECADE {w[2]:.4f}"; print(s); open(os.path.join(HERE, f"s_put_{KIND}.out"), "w").write(s + "\n")
