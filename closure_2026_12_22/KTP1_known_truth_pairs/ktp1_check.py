"""KTP1 check (a): two galaxies alone, MGP1's replay against the many-body program, 150 of MGP1's true pairs nearer than 1.5 Mpc, 3.8 Gyr. python3 -B ktp1_check.py [long step, Gyr] [short steps in it] (amendment A3)"""
from ktp1_lib import *; ST = dict(dt=float(sys.argv[1]) if len(sys.argv) > 1 else .025, nsub=int(sys.argv[2]) if len(sys.argv) > 2 else 40)
T = ML.truepairs(); d = np.sqrt((T["r"] ** 2).sum(1)); k = np.random.default_rng(0).choice(np.flatnonzero(d < 1500), 150, replace=False); T = {x: T[x][k] for x in T}; L = []; b1, b2 = 1.3 * 10 ** T["l1"], 1.3 * 10 ** T["l2"]
for foot, mu in (("canonical", None), ("canonical", 0), ("alt", 2)):
    q = ML.run(T, T8, mu=mu, foot=foot, dt=.0005); R = []
    for i in range(len(k)):
        A = np.zeros((2, 12)); A[1, :3] = T["r"][i]; A[1, 3:6] = T["v"][i]; A[:, 6] = T["M1"][i], T["M2"][i]; A[:, 7] = T["Rv1"][i], T["Rv2"][i]; A[:, 8] = b1[i], b2[i]; A[:, 10] = 1; A[1, 11] = 1; B, _ = move(A, "chk", foot, T=T8, iso=1, **ST, **({} if mu is None else dict(mu=mu))); R.append(np.r_[B[1, :3] - B[0, :3], B[1, 3:6] - B[0, 3:6]])
    R = np.array(R); D, V = np.sqrt((q["r"] ** 2).sum(1)), np.sqrt((q["v"] ** 2).sum(1)); D2, V2 = np.sqrt((R[:, :3] ** 2).sum(1)), np.sqrt((R[:, 3:] ** 2).sum(1)); e, g = np.abs(D2 / D - 1), np.abs(V2 / V - 1); L.append(f"{foot} mu_K {mu}: both within 0.5 per cent {np.mean((e < .005) & (g < .005)) * 100:.0f} of 100; distance off by {np.median(e):.1e} (median), {np.percentile(e, 95):.1e} (95 per cent), {e.max():.1e} (most); speed {np.median(g):.1e}, {np.percentile(g, 95):.1e}, {g.max():.1e}")
L.append(f"long step {ST['dt']} Gyr, {ST['nsub']} short steps in it; replay at 0.0005"); print("\n".join(L)); open(HERE + "/ktp1_check_a.out", "w").write("\n".join(L) + "\n")
