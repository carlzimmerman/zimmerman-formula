"""WFI20, post hoc, no vote: is a raised host really alone? In way A a host is raised but its neighbours are not, in way C heavy neighbours are taken out at random; both let hosts through that sit beside, or inside, something heavier. Here the lone rule sees every galaxy raised alike and none taken out, so hosts stay as lonely as at u = 0.
S1: companions keep their star masses (as in A). S2: companions are raised and thinned (as in C). For u of 0 and below: way A.
python3 -W ignore -B wfi20_strict.py pairs <desi|fresh> <draw> | light | fit. kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; adopts nothing; "cold" means cold dark energy, never a particle."""
import os, sys, pickle, time; sys.dont_write_bytecode = True; H = os.path.dirname(os.path.abspath(__file__)); E20 = os.environ["WFI20_STORE"]; mode = sys.argv[1]; UP = (.10, .20, .30, .42, .55)
if mode == "pairs":
    import wfi20_box as B; from wfi20_box import *; np.seterr(all="ignore"); nm, draw = sys.argv[2], int(sys.argv[3]); o = OB[nm]; shells(o); den = places(nm)[0] if nm == "fresh" else skypairs("desi", OS["desi"])[1]; SH = []
    for u in (0.,) + UP:
        T0 = time.time(); keep = B.thin; B.thin = lambda lm, u_, r: np.ones(len(lm), bool); P3 = simpairs_up(den, o, draw, u, "C"); B.thin = keep          # every galaxy raised, none taken out
        g = simcat(); lm = np.log10(g["obs_sm"].astype(float)); a = np.sort(lm)[::-1]; t, n = den; p = np.interp(n * (250 / o["h"]) ** 3, np.arange(1, len(a) + 1), a); lm = L.remap(lm, (p, t)); cut = min(LC.values()) - .15; k = (lm + u > cut); st = thin(lm, u, np.random.default_rng([20, draw]))[k] if u else np.ones(k.sum(), bool); base = lm[k]
        for way in ("S1", "S2") if u else ("S1",):
            r = np.random.default_rng(1000 + draw); HV = np.zeros((3, len(CUT), 2, NJ, nb)); nh, nc, sy, Kn, Ko = np.zeros((5, 3, NJ))
            for si, s in enumerate(SM):
                for T in P3:
                    sn = see(T, s, o, r); P1 = prep(T, s, o, sn); T2 = dict(T, lmj=base[T["J"]] if way == "S1" else np.where(st[T["J"]], T["lmj"], -9.)); P = prep(T2, s, o, sn); u_ = P1["ok"] & P["ok"]; j = np.clip(((T["lm"] - MC[0]) / .05 + 1e-6).astype(int), 0, NJ - 1); y = np.log10(T["Mv"]); ko = net(T2, s, o, P, T["orph"]); bc = lambda q, w=None: np.bincount(j[q], None if w is None else w[q], NJ); nh[si] += bc(u_); nc[si] += bc(u_ & T["cen"]); sy[si] += bc(u_ & T["cen"], y); Ko[si] += bc(u_, ko); Kn[si] += bc(u_, P["K"] - ko); v = u_[P["I"]]; R = T["R"][P["k"]]; oq = T["orph"][P["k"]].astype(int); jp = j[P["I"]]
                    for ci, (a_, b_, W) in enumerate(CUT.values()): q = v & (R > a_) & (R < b_); HV[si, ci] += np.bincount((oq[q] * NJ + jp[q]) * nb + P["b"][q], minlength=2 * NJ * nb).reshape(2, NJ, nb)
            if u: np.savez(os.path.join(E20, f"pairs_{nm}_0.0_{draw}_{way}_{u:+.2f}.npz"), HV=HV, nh=nh, nc=nc, sy=sy, Kn=Kn, Ko=Ko)
            else: Z = np.load(os.path.join(E20, f"pairs_{nm}_0.0_{draw}_A_+0.00.npz")); print("PASS" if np.array_equal(Z["HV"], HV) and np.allclose(Z["Kn"], Kn) else "FAIL", "raise 0 is way A's raise 0")
            SH.append((way, u, 1 - nc.sum((0, 1)) / nh.sum((0, 1)))); f = lambda w: [1 - np.load(os.path.join(E20, f"pairs_{nm}_0.0_{draw}_{w}_{u:+.2f}.npz"))[q].sum() for q in ("nc",)]
        z = lambda w: (lambda q: 1 - np.array([q["nc"][:, JC == c].sum() / q["nh"][:, JC == c].sum() for c in range(3)]))(np.load(os.path.join(E20, f"pairs_{nm}_0.0_{draw}_{w}_{u:+.2f}.npz"))); print(nm, draw, f"u {u:+.2f}, share of 'lone' hosts that are satellites, by class: " + "; ".join(f"{w} " + " ".join(f"{x:.3f}" for x in z(w)) for w in (("A", "C", "S1") if u else ("A",))), f"{time.time() - T0:.0f} s", flush=True)
if mode == "light":
    import wfi20_light as W; from wfi20_light import *; O = pickle.load(open(os.path.join(E20, "hosts.pkl"), "rb")); g, h = S.base(); c = S.cat(); Pos, Vel = g["pos"][:, :3].astype(float), g["pos"][:, 3:].astype(float); x = np.log10(g["obs_sm"].astype(float)); sc = S.scales(c, np.sort(x)[::-1], 2720.); r = np.random.default_rng(7); M = {(i, ax): [r.random(len(x)) < MEAS for _ in range(S.NDR)] for i in range(NC) for ax in range(3)}
    for u in UP:
        F = np.load(os.path.join(E20, f"sim_A0.0_{u:+.2f}.npz")); R = {}
        for i in range(NC):
            lm = S.remap(x, sc[i]); lm = np.where(lm < 0, sc[i][1][0] + x - sc[i][0][0], lm)
            for ax in range(3):
                D = [loners(Pos, Vel, lm + u, lm + u, i, ax, m) for m in M[i, ax]]; key = f"{i}{ax}_"; id_ = F[key + "id"]; mult = sum(np.isin(id_, d).astype(int) for d in D); assert all(np.isin(d, id_).all() for d in D); k = mult > 0
                for q in "BN": R[key + q] = F[key + q][:, k]
                R.update({key + q: F[key + q][k] for q in ("lm", "sat", "M", "ss", "xyz", "id")}); R[key + "mult"] = mult[k]
        np.savez(os.path.join(E20, f"sim_S0.0_{u:+.2f}.npz"), **R); print("light", u, flush=True)
    import wfi7_grade as G7; G7.STORE = E20; Z = {}
    for sk in ("kids", "new"):
        G7.STORE = W7; sky = G7.Sky(sk); G7.STORE = E20
        for u in UP:
            s = G7.Sim(f"S0.0_{u:+.2f}") if (sk, u) not in Z else None
            for i in range(NC): k = np.flatnonzero(sky.kl == i); v = s.weights(i, sky.lm[k], sky.W[k]); ce = s.C[i]["sat"] == 0; Z[sk, u, i] = dict(y=np.average(np.log10(s.C[i]["M"][ce]), weights=v[ce]), B=s.halo(i, v, "B", 1.), N=s.halo(i, v, "N", 9.))
    pickle.dump(Z, open(os.path.join(E20, "shapes_strict.pkl"), "wb"))
if mode == "fit":
    from wfi20_fit import *; np.seterr(all="ignore"); OUT = []; Z = pickle.load(open(os.path.join(E20, "shapes_strict.pkl"), "rb")); TT = {}
    def P_(s): print(s, flush=True); OUT.append(s)
    for sk in ("kids", "new"):
        light20(sk)
        for (sk_, u, i), d in Z.items():
            if sk_ == sk:
                for q in "yBN": SH[sk][0., "S", u, i, q] = d[q]
    g0 = BX.np.load
    def tabs(nm, way):
        def ld(p, *a, **k): return g0(p.replace("_C_", f"_{way}_") if "pairs_" in p else p, *a, **k)
        BX.np.load = ld
        try: B = BX.tables(nm, 0., (1, 2), "C")
        finally: BX.np.load = g0
        B["fix"] = np.zeros(9); return B
    for way in ("S1", "S2"):
        for nm in ("desi", "fresh"):
            B = tabs(nm, way)
            for sk in ("kids", "new"):
                l, v = light20(sk, way="S"), speeds20(nm, B=B); TT[sk] = l; TT[nm, way] = v; J = Joint(l, v); b = J.best(); w, p = word(b[0], 5); m, e, n, *_ = J.slip(); c = J.chi(b[1], b[2], parts=True); P_(f"[{nm}, {sk}] {way}: chi-square {b[0]:.1f} for 5 (chance {p:.2g}) {w}; D {fm(b[1])}, orphans kept {b[2]:.2f}; parts " + " ".join(f"{k} {x:.1f}" for k, x in c.items()) + f"; light over what matter feels {m:.2f} +- {e:.2f}, {n:.1f} errors")
                if sk == "kids":
                    q_ = lambda k, t, i: np.exp(v[k][i0, t, i] - v[k][:, t, i])
                    if nm == "desi": [P_(f"     {CL[i]}: D {fm(v['D'][:, i])} | light {fm(l['G'][:, i])} | pull {fm(q_('P', -1, i))} | numbers {fm(q_('M', -1, i))}") for i in range(3)]
                    J.use = ("light",); DL = J.best(qs=[1.])[1]
                    for q in (0., .5, 1.): x, y = need(J, DL, q); P_(f"     light's halo (D {fm(DL)}), orphans kept {q:g}: companions on the sky over its forecast {fm(x)}; pull on the sky over its {fm(y)}")
    pickle.dump(dict(l={(sk, w): TT[sk] for sk in ("kids", "new") for w in ("S1", "S2")}, v={(nm, w): TT[nm, w] for nm in ("desi", "fresh") for w in ("S1", "S2")}), open(os.path.join(E20, "tables_strict.pkl"), "wb")); open(os.path.join(H, "wfi20_strict_fit.out"), "w").write("\n".join(OUT) + "\n")
