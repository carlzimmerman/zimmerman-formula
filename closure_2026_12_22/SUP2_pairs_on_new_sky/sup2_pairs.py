"""SUP2 step 3 for pairs: puts a sample (A or C) into SUP1's format and grades it with SUP1's own sup1_grade.py, unedited but for its folder. python3 -B sup2_pairs.py <A_decade|C_sdss|C_deep|A_kids> checks|real [far] (far = the two farthest bins only) -> sup2_<sample>_<mode>.out, .json. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import os, sys, shutil, subprocess; sys.dont_write_bytecode = True; import numpy as np; HERE = os.path.dirname(os.path.abspath(__file__)); X = os.path.join(HERE, "..", "..", "_external_data"); W = os.path.join(X, "sup2"); nm, mode = sys.argv[1:3]; far = "far" if "far" in sys.argv[3:] else ""; T = os.path.join(W, nm, "tree" + far); L = os.path.join(T, "a", "b"); D = os.path.join(T, "_external_data", "sup1"); N1 = os.path.join(X, "sup1_a2", "new_pool", "_external_data", "sup1"); m = dict(np.load(os.path.join(W, nm, "mem.npz"))); n = len(m["z"])
def build():
    shutil.rmtree(T, ignore_errors=True); os.makedirs(L); os.makedirs(D); two = lambda v: np.concatenate([np.concatenate(list(v[:, ::2]), 1), np.concatenate(list(v[:, 1::2]), 1)], 1); lm, red = m["lm"], m["red"]
    np.savez(os.path.join(D, "cat.npz"), ra=m["ra"], dec=m["dec"], z=m["z"], d=m["d"], dv=m["dv"], l1=lm[::2], l2=lm[1::2], r1=red[::2], r2=red[1::2], fresh=m["lab"], fra=two(m["fra"]), fde=two(m["fde"]), fz=two(m["fz"]), sid=two(m["sid"])); [shutil.copy(os.path.join(N1, f), D) for f in ("law.npz", "sim.npz")]
    for k in "23": F = np.load(os.path.join(W, nm, "sums2far.npz" if far else f"sums{k}.npz")); j = lambda v: np.concatenate([v[::2], v[1::2]], 1).reshape(-1, *v.shape[2:]); np.savez(os.path.join(D, f"sums{k}.npz"), p=F["p"], pr=F["pr"], ppatch=F["ppatch"], pNR=F["pNR"], s=j(F["s"]), sr=j(F["sr"]), spatch=j(F["spatch"]), sNR=F["sNR"])
    s = open(os.path.join(HERE, "..", "SUP1_do_two_pull_like_two", "sup1_grade.py")).read(); open(os.path.join(L, "sup1_grade.py"), "w").write(s)
if __name__ == "__main__":
    if mode == "checks" or not os.path.exists(L): build()
    subprocess.run([sys.executable, "-B", "sup1_grade.py", mode], cwd=L, check=True, stdout=subprocess.DEVNULL); t = open(os.path.join(L, f"sup1_{mode}.out")).read().rstrip(); o = [t]
    if mode == "checks":
        os.chdir(L); sys.path.insert(0, L); import sup1_grade as G; s = G.Sums("2"); w = s.w(range(5)); sid = G.C["sid"]
        def summ(ok):
            r = 0
            for h in (0, 1): z = np.zeros((n, 2 * G.K), bool); z[:, G.K * h:G.K * (h + 1)] = True; r = r + s.esd("s", (z & ok).ravel())
            return r
        h = np.random.default_rng(5).random(sid.max() + 1) < .5; x = (summ(h[sid]) @ w) / (summ(~h[sid]) @ w); e = G.je(x[1:]); o.append(f"(b2) singles split by galaxy: {x[0]:.3f} +- {e:.3f} -> {'PASS' if abs(x[0] - 1) < 3 * e else 'FAIL'}; {len(np.unique(sid)):,} different singles")
        a = summ(np.ones_like(sid, bool)); o.append(f"(e) sum of singles, this sample over SUP1's KiDS value [20.45 20.92 12.53 6.37 2.46]: weighted {(a[0] @ w) / (np.array([20.45, 20.92, 12.53, 6.37, 2.46]) @ w):.3f} +- {np.hypot(G.je((a @ w)[1:]) / (a[0] @ w), .1):.3f} (0.1 taken for KiDS)")
    else: shutil.copy(os.path.join(L, "sup1_real.json"), os.path.join(HERE, f"sup2_{nm}{far}.json"))
    print("\n".join(o)); open(os.path.join(HERE, f"sup2_{nm}{far}_{mode}.out"), "w").write("\n".join(o) + "\n")
