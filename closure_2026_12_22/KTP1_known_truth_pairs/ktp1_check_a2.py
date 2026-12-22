"""KTP1 check (a) followed up: is the tail a disagreement or the time step? Same 150 pairs, both programs, with finer and finer steps. python3 -B ktp1_check_a2.py <foot> <mu or none>"""
from ktp1_lib import *
foot, mu = sys.argv[1], None if sys.argv[2] == "none" else float(sys.argv[2]); T = ML.truepairs(); d = np.sqrt((T["r"] ** 2).sum(1)); k = np.random.default_rng(0).choice(np.flatnonzero(d < 1500), 150, replace=False); T = {x: T[x][k] for x in T}; b1, b2 = 1.3 * 10 ** T["l1"], 1.3 * 10 ** T["l2"]; L = []
n_ = lambda a: np.sqrt((a * a).sum(1))
def cc(dt):
    R = []
    for i in range(len(k)):
        A = np.zeros((2, 12)); A[1, :3] = T["r"][i]; A[1, 3:6] = T["v"][i]; A[:, 6] = T["M1"][i], T["M2"][i]; A[:, 7] = T["Rv1"][i], T["Rv2"][i]; A[:, 8] = b1[i], b2[i]; A[:, 10] = 1; A[1, 11] = 1; B, _ = move(A, f"ck{foot}{sys.argv[2]}", foot, T=T8, dt=dt, iso=1, **({} if mu is None else dict(mu=mu))); R.append(np.r_[B[1, :3] - B[0, :3], B[1, 3:6] - B[0, 3:6]])
    R = np.array(R); return n_(R[:, :3]), n_(R[:, 3:])
P = {}
for dt in (.004, .001, .00025): q = ML.run(T, T8, mu=mu, foot=foot, dt=dt); P["py", dt] = n_(q["r"]), n_(q["v"]); P["c", dt] = cc(dt)
def line(t, a, b): e = np.maximum(np.abs(a[0] / b[0] - 1), np.abs(a[1] / b[1] - 1)); L.append(f"{foot} mu_K {mu}: {t}: within 0.5 per cent in {np.mean(e < .005) * 100:.0f} of 100, median {np.median(e):.1e}, 95 per cent {np.percentile(e, 95):.1e}")
for dt in (.004, .001, .00025): line(f"the two programs at step {dt}", P["c", dt], P["py", dt])
line("MGP1's own program, step 0.004 against 0.00025", P["py", .004], P["py", .00025]); line("the many-body program, step 0.004 against 0.00025", P["c", .004], P["c", .00025])
print("\n".join(L)); open(HERE + f"/ktp1_check_a2_{foot}_{sys.argv[2]}.out", "w").write("\n".join(L) + "\n")
