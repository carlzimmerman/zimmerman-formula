"""TNG1, beside, no vote: OFC2's count of ONE clock over clusters, heavy galaxies and lone pairs with the pairs' sky at TNG300's t. LHL1's own functions (lhl1_joint.py), unchanged. python3 -W ignore -B tng1_joint.py -> tng1_joint.out
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, json, math, tempfile; sys.dont_write_bytecode = True; ME = os.path.dirname(os.path.abspath(__file__)); UP_ = os.path.dirname(ME); sys.argv = ["x", "none"]; sys.path[:0] = [UP_ + "/LHL1_lost_halos_in_the_pairs", UP_ + "/OFC2_one_clock_joint_count"]
import lhl1_joint as Jn, numpy as np, ofc2_core as K; FT = Jn.FT; H, RP = K.HERE, K.REPO; CD = K.load(); Zm = np.load(H + "/ofc2_model/map.npz"); H0 = K.curves_table(); NN = (1.0, 1.5, 2.0, 3.0); Y = {}; R = json.load(open(ME + "/tng1_mend.json")); G = []; P = lambda s: (print(s, flush=True), G.append(s))
for f in FT:
    for n in NN: N = np.load(f"{H}/ofc2_model/null_{f}_{n:g}.npz"); a = np.array([K.A_grid(CD[k], K.A0[f], n)[0][:, 0] for k in K.NAMES]); Y[f, n] = ((a - N["off"][0]).mean(0), (N["sd"][0] ** 2).sum(0) / 144)
P("X = joint count, in errors, of one clock over clusters, heavy galaxies and lone pairs at n = " + ", ".join(f"{n:g}" for n in NN) + "; in brackets the pairs' own part at the best place"); chk = None
for nm, q, t, al, sa in (("known answer: LHL1's row at Simba's t", "main", 1.56, .8784, .1114), ("the sky as it was", "one", 0., .8821, .1078), ("TNG300's t", "main", R["rows"]["P"]["t"], .8821, .1078), ("stripped ones, t_d", "main", R["direct"]["P"]["t"], .8821, .1078), ("DESI's faint companions", "main", -.11, .8821, .1078)):
    D, p, X_ = Jn.tables(q, t); d = tempfile.mkdtemp(); os.makedirs(d + "/_external_data/wgh1"); np.savez(d + "/_external_data/wgh1/score.npz", D=D, p=p); json.dump(X_, open(d + "/ofc2_pairs_runs.json", "w")); K.REPO, K.HERE, K.AL, K.SA = d, d, al, sa; T = K.pairs_table(); K.REPO, K.HERE, K.AL, K.SA = RP, H, .876, .127
    for f in FT:
        o = []
        for n in NN: m, e2 = Y[f, n]; c, h, r = np.maximum(m / np.sqrt(e2 + .04), 0) ** 2, K.read(H0[f], Zm[f"{f}|{n}|half"]), K.read(T[f], Zm[f"{f}|{n}|four"]); j = int(np.argmin(c + h + r)); o.append((math.sqrt((c + h + r)[j]), math.sqrt(r[j])))
        P(f"  {nm:40s} t {t:5.2f} {f:9s} " + "  ".join(f"{a:.2f} ({b:.2f})" for a, b in o))
        if nm.startswith("known"): L = json.load(open(UP_ + "/LHL1_lost_halos_in_the_pairs/lhl1_joint.json"))[f"main|{f}"]; x = max(abs(a[0] - b[0]) for a, b in zip(o, L)); P(("PASS" if x < .02 else "FAIL") + f" LHL1's printed row comes back, largest difference {x:.3f}")
P("TNG1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(ME + "/tng1_joint.out", "w").write("\n".join(G) + "\n")
