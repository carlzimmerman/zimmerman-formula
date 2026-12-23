"""LHL1, after the fact, no vote: OFC2's count of ONE clock over clusters, heavy galaxies and lone pairs, with the pairs read in the mended skies. OFC2's own functions, unchanged; only the pairs' table is replaced.
  NPROC=9 python3 -W ignore -B lhl1_joint.py move    the stiffnesses OFC2 needs and lhl1_pairs.py did not run
  python3 -W ignore -B lhl1_joint.py count           -> lhl1_joint.out
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; A_ = sys.argv[1:]; sys.argv = ["x"]; from lhl1_pairs import *; A = A_; MU = (0., .5, .76, .95, 2., 3.5, 6.3, 10.)
J = [(f, n, ("one", m), 1.) for f in FT for n in WS.FR for m in (.5, .76, .95, 6.3, 10.)] + [(f, "main", ("one", m), .876) for f in FT for m in (6.3, 10.)]
def rd(f, n, c, a, q, t):
    k = (f, n, c, a)
    if k not in L_: L_[k] = json.load(open(f"{SM}/mv/{f}_{n.replace(' ', '-')}_{c[0]}_{c[1]:g}_{a:g}.json"))
    return np.array(at(L_[k], q, t))
def tables(q, t):
    """WGH1's score.npz and OFC2's extra runs, for the sky (q, t)"""
    L = load(); D = L["Z"]["D"].copy(); D[:, :, 0] += np.log(L["S0"][:, :, 0]) - np.log(np.array([[at(L["S"][n, k], q, t) for k in WS.SD] for n in WS.DR])); p = np.array(L["Z"]["p"], float); X_ = {}; nn = {n: rd("canonical", "back first" if n == "back first" else "main", ("none", 0), 1., q, t) for n in WS.FR}; na = rd("canonical", "main", ("none", 0), .876, q, t)
    for i, f in enumerate(FT):
        for a, n in enumerate(WS.FR):
            p[i, a, 0] = nn[n]
            for j, m in enumerate(MU[:6]): p[i, a, j + 1] = rd(f, n, ("one", m), 1., q, t)
            for m in (3.5, 6.3, 10): X_[f"{f}|{n}|{m}"] = (np.log(rd(f, n, ("one", m), 1., q, t)) - np.log(nn[n])).tolist()
        for m in (3.5, 6.3, 10): X_[f"{f}|halos times alpha|{m}"] = (np.log(rd(f, "main", ("one", m), .876, q, t)) - np.log(na)).tolist()
    return D, p, X_
if __name__ == "__main__":
    if A[0] == "move":
        t0 = time.time()
        with ProcessPoolExecutor(int(os.environ.get("NPROC", 4))) as ex: list(ex.map(move, J))
        print(f"joint moves done, {time.time() - t0:.0f} s"); sys.exit()
    sys.path.insert(0, UP + "/OFC2_one_clock_joint_count"); import ofc2_core as K; H, RP = K.HERE, K.REPO; CD = K.load(); Zm = np.load(H + "/ofc2_model/map.npz"); H0 = K.curves_table(); NN = (1.0, 1.5, 2.0, 3.0); Y = {}
    for f in FT:
        for n in NN: N = np.load(f"{H}/ofc2_model/null_{f}_{n:g}.npz"); a = np.array([K.A_grid(CD[k], K.A0[f], n)[0][:, 0] for k in K.NAMES]); d = a - N["off"][0]; Y[f, n] = (d.mean(0), (N["sd"][0] ** 2).sum(0) / 144)
    R1, R2 = json.load(open(HERE + "/lhl1_simba_real.json")), json.load(open(HERE + "/lhl1_sky_real.json")); rows = [("as is, WGH1's weight (OFC2 as printed)", "one", 0., .876, .127), ("as is, joined weight", "one", 0., .8784, .1114), ("main", "main", R1["P|main"]["t"], .8784, .1114), ("t from source C", "main", R2["desi|main"]["t"], .8784, .1114), ("t from the other class", "main", R1["A|main"]["t"], .8784, .1114), ("all kept", "one", R1["P|one"]["t"], .8784, .1114), ("none of them", "none", 0., .8864, .1124)]
    P("X = joint count of one clock over clusters, heavy galaxies and lone pairs at n = " + ", ".join(f"{n:g}" for n in NN) + "; in brackets the pairs' own part at the best place"); out = {}
    for nm, q, t, al, sa in rows:
        D, p, X_ = tables(q, t); d = tempfile.mkdtemp(); os.makedirs(d + "/_external_data/wgh1"); np.savez(d + "/_external_data/wgh1/score.npz", D=D, p=p); json.dump(X_, open(d + "/ofc2_pairs_runs.json", "w")); K.REPO, K.HERE, K.AL, K.SA = d, d, al, sa; T = K.pairs_table(); K.REPO, K.HERE, K.AL, K.SA = RP, H, .876, .127
        for f in FT:
            o = []
            for n in NN: m, e2 = Y[f, n]; c, h, r = np.maximum(m / np.sqrt(e2 + .04), 0) ** 2, K.read(H0[f], Zm[f"{f}|{n}|half"]), K.read(T[f], Zm[f"{f}|{n}|four"]); j = int(np.argmin(c + h + r)); o.append((math.sqrt((c + h + r)[j]), math.sqrt(r[j])))
            out[f"{nm}|{f}"] = o; P(f"  {nm:40s} {f:9s} " + "  ".join(f"{a:.2f} ({b:.2f})" for a, b in o))
    W = {"canonical": (6.61, 6.05), "alt": (7.23, 6.39)}; b = max(abs(out[f"{rows[0][0]}|{f}"][i][0] - W[f][k]) for f in FT for k, i in ((0, 0), (1, 3))); ck(b < .1, f"OFC2's printed counts come back at n = 1 and 3: largest difference {b:.3f}"); P("LHL1, after the fact, no vote; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); json.dump(out, open(HERE + "/lhl1_joint.json", "w"), indent=0); open(HERE + "/lhl1_joint.out", "w").write("\n".join(LG) + "\n")
