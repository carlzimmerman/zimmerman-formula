"""OPR12 A1, after the fact: at which lensing weight of lone pairs do two words turn, in each of the three skies? Error of the weight 0.111 (WGH2 joined). KWH1's grade unchanged, as in opr12_score.py. python3 -B opr12_lines.py -> opr12_lines.out. Information only."""
import opr12_score as Q; from opr12_score import *; O.LG.clear(); ER = .111; AS = (.70, .80, .878, .95, 1.0, 1.05, 1.1, 1.15, 1.2, 1.3); r = weight(); D0 = Z["D"]; CK = [c for c in CL if c[0] == "kwh"][:3]
P("weight: " + " ".join(f"{a:g}" for a in AS))
for i, s in enumerate(SKY):
    D = D0.copy(); D[:, :, 0] += np.log(S[:, :, 0]) - np.log(S[:, :, i]); p = np.array(Z["p"], float)
    for a, n in enumerate(WS.FR): p[:, a, 0] = np.array(rd("canonical", "back first" if n == "back first" else "main", ("none", 0), 1., s))
    d = tempfile.mkdtemp(); os.makedirs(d + "/wgh1"); np.savez(d + "/wgh1/score.npz", D=D, p=p); KP.EXT = d; fac = 1 / r if s == "OUT" else 1.
    for f in FT:
        A2, K2 = [], []
        for al in AS:
            KP.ALPHA = (("main", al * fac, ER),); a, e = .5 * math.log(al * fac), .5 * ER / (al * fac); lp = np.log(np.array(rd(f, "main", ("one", 2.), 1., s))) - np.log(p[0, 0, 0]); m = [WS.score(D[0, k, 0], D[0, k, 1], lp[k], a, e) for k in WS.SD]; A2.append(min(m[0], float(np.mean(m[1:])))); t = []
            for c in CK:
                R = {(f, n, c, 1., 0, False): rd(f, n, c, 1., s) for n in WS.FR}; R[f, "main", c, al * fac, 0, False] = rd(f, "main", c, .876, s); R["canonical", "main", None, al * fac, 0, False] = rd("canonical", "main", ("none", 0), .876, s); t.append(math.hypot(KL[f]["0.5"][KP.MU7.index(c[1])], KP.grade(R, f, c, 0)[0][0]))
            K2.append(min(t))
        x = lambda v, l: "never in 0.7 to 1.3" if min(v) >= l or max(v) < l else f"{float(np.interp(-l, -np.array(v)[np.argmax(v):], np.array(AS)[np.argmax(v):])):.3f}"
        P(f"{s} {f}: stiffness 2, raw main row " + " ".join(f"{v:.2f}" for v in A2) + f" -> below 5 from {x(A2, 5.)}"); P(f"{s} {f}: KWH1's clock, light + pairs " + " ".join(f"{v:.2f}" for v in K2) + f" -> below 3 from {x(K2, 3.)}")
    KP.EXT, KP.ALPHA = EX0, AL0
P("Halo masses in the 'halos times alpha' row stay at 0.876. Stiffness 2 here is WGH1's own forecast (main row), not KTP1's planted sky, whose line differs."); open(HERE + "/opr12_lines.out", "w").write("\n".join(O.LG) + "\n")
