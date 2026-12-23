"""LHL2, after the fact, no vote: ONE clock over clusters, heavy galaxies and lone pairs (OFC2's count) for shapes n = 1 to 3, with the pairs read in a sky whose lost galaxies move as DESI's crowds say, and the weight of lone pairs from the whole sky (WGH3).
LHL1's own tables (lhl1_joint.py) and OFC2's own functions, unchanged.   python3 -W ignore -B lhl2_shapes.py -> lhl2_shapes.out, .json
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os; sys.dont_write_bytecode = True; HR = os.path.dirname(os.path.abspath(__file__)); sys.argv = ["x"]; sys.path.insert(0, os.path.dirname(HR) + "/LHL1_lost_halos_in_the_pairs")
from lhl1_joint import *
LG2 = []; P2 = lambda s="": (print(s, flush=True), LG2.append(s)); W = (.8821, .1078)
sys.path.insert(0, UP + "/OFC2_one_clock_joint_count"); import ofc2_core as K; H, RP = K.HERE, K.REPO; CD = K.load(); Zm = np.load(H + "/ofc2_model/map.npz"); H0 = K.curves_table(); NN = (1.0, 1.5, 2.0, 3.0); Y = {}
for f in FT:
    for n in NN: N = np.load(f"{H}/ofc2_model/null_{f}_{n:g}.npz"); a = np.array([K.A_grid(CD[k], K.A0[f], n)[0][:, 0] for k in K.NAMES]); d = a - N["off"][0]; Y[f, n] = (d.mean(0), (N["sd"][0] ** 2).sum(0) / 144)
rows = [("check: LHL1's row 'main', its weight", "main", json.load(open(HERE + "/lhl1_simba_real.json"))["P|main"]["t"], .8784, .1114), ("DESI's crowds, t 0.49", "main", .49, *W), ("one error slower, 0.26", "main", .26, *W), ("one error faster, 0.77", "main", .77, *W), ("blind program, t 0.19", "main", .19, *W), ("blind, slower, -0.06", "main", -.06, *W), ("blind, faster, 0.47", "main", .47, *W), ("all lost ones kept, t 0.75", "one", .75, *W), ("the sky as it was, this weight", "one", 0., *W)]
P2("Joint count, in errors, of one clock over clusters, heavy galaxies and lone pairs, at n = " + ", ".join(f"{n:g}" for n in NN) + "; in brackets the pairs' own part. Shut from 5, strained from 3. Weight of lone pairs 0.8821 +- 0.1078"); out = {}
for nm, q, t, al, sa in rows:
    D, p, X_ = tables(q, t); d = tempfile.mkdtemp(); os.makedirs(d + "/_external_data/wgh1"); np.savez(d + "/_external_data/wgh1/score.npz", D=D, p=p); json.dump(X_, open(d + "/ofc2_pairs_runs.json", "w")); K.REPO, K.HERE, K.AL, K.SA = d, d, al, sa; T = K.pairs_table(); K.REPO, K.HERE, K.AL, K.SA = RP, H, .876, .127
    for f in FT:
        o = []
        for n in NN: m, e2 = Y[f, n]; c, h, r = np.maximum(m / np.sqrt(e2 + .04), 0) ** 2, K.read(H0[f], Zm[f"{f}|{n}|half"]), K.read(T[f], Zm[f"{f}|{n}|four"]); j = int(np.argmin(c + h + r)); o.append((math.sqrt((c + h + r)[j]), math.sqrt(r[j]), math.sqrt((c + h).min())))
        out[f"{nm}|{f}"] = o; P2(f"  {nm:38s} {f:9s} " + "  ".join(f"{a:.2f} ({b:.2f})" for a, b, _ in o))
P2("  clusters and heavy galaxies alone, without any pair: " + "; ".join(f + " " + "  ".join("%.2f" % z[2] for z in out[f"{rows[0][0]}|{f}"]) for f in FT))
L1 = json.load(open(HERE + "/lhl1_joint.json")); b = max(abs(out[f"{rows[0][0]}|{f}"][i][0] - L1[f"main|{f}"][i][0]) for f in FT for i in range(4)); P2("%s LHL1's row comes back: largest difference %.4f" % ("PASS" if b < .01 else "FAIL", b)); P2("LHL2, after the fact, no vote; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); json.dump(out, open(HR + "/lhl2_shapes.json", "w"), indent=0); open(HR + "/lhl2_shapes.out", "w").write("\n".join(LG2) + "\n"); sys.exit(0 if b < .01 else 1)
