"""WFI16, post hoc (written after the first reading): python3 -W ignore -B wfi16_after.py ways | break
ways: the same hosts read as LVM1 and RBS1 read theirs (every host with a companion once, no spread of masses, light with every lens once), on the sky and on the box; and sky over box for light and for speeds apart.
break: does S fall when hosts that may not be alone, or not be the centre, are left out? No word. kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; adopts nothing."""
from wfi16_sky import *; import wfi16_checks as CK
def oncew(D):
    """every host that has companions counts once in the speeds"""
    return dict(D, W=D["W"], w1=D["W"][D["I"]] / np.maximum(D["num"][D["I"]], 1))
def speeds(V, k, s, comp, npair, once, nu="bend"):
    """spread of the speeds alone, by ring: one factor on an isothermal shape is not used; each ring its own width (km/s) for a halo mix of spread s"""
    u = np.zeros(V["n"], bool); u[k] = True; u = u[V["I"]] & (V["R"] < 300); w = (oncew(V)["w1"] if once else V["W"][V["I"]])[u]; H = np.zeros((1, NV, NBV)); np.add.at(H[0], (np.digitize(V["R"][u], RV) - 1, np.clip(np.digitize(V["v"][u], VE) - 1, 0, NBV - 1)), w); neff = w.sum() ** 2 / (w ** 2).sum(); H *= (npair or neff) / H.sum(); e, wq = mixture(s); g = np.exp(np.arange(np.log(60), np.log(600), .02)); U = np.diff(VE) / 1500; out = []
    for r in range(NV): L = bestfloor(H[:, r], cdfs(e ** (2 / 3), 1500, 15., wq, g ** 2), U)[0][0]; P = np.exp(L - L.max()); P /= P.sum(); m = P @ np.log(g); out.append((np.exp(m), math.sqrt(P @ np.log(g) ** 2 - m * m)))
    return np.array(out)
if __name__ == "__main__":
    mode = sys.argv[1]; B, va, vp, NP_, w = load(); D, A = skydata(mode == "ways")
    if mode == "ways":
        say("pull from speeds, sky over box, no profile and no Jeans equation, each ring its own width; and light, sky over box, weighted by companions and every lens once, 60 to 300 kpc")
        for c in range(3):
            k, b = cls(D, c), cls(B, c); s, a, x = speeds(D, k, .35, True, None, False), speeds(A, cls(A, c), .35, True, None, False), speeds(B, b, .35, False, NP_[c], False); so, ao, xo = speeds(D, k, .35, True, None, True), speeds(A, cls(A, c), .35, True, None, True), speeds(B, b, .35, False, NP_[c], True); q = lambda p, r: (lambda v, e: f"{np.exp((v / e ** 2).sum() / (e ** -2).sum()):.2f} +- {np.exp((v / e ** 2).sum() / (e ** -2).sum()) * (e ** -2).sum() ** -.5:.2f}")(2 * np.log(p[:, 0] / r[:, 0]), 2 * p[:, 1])
            say(f"{NM[c]}: km/s by ring, lenses {f3(s[:, 0], 0)}; all of DESI {f3(a[:, 0], 0)}; box {f3(x[:, 0], 0)}; pull sky over box: lenses {q(s, x)}, all of DESI {q(a, x)}; every host once: lenses {q(so, xo)}, all of DESI {q(ao, xo)}")
            rg = slice(0, 7); lw = (D["num"] - D["b"])[k]; Y, Yp = light(D, k, lw[None])[0][rg], light(D, k, np.ones((1, len(k))))[0][rg]; z, zp = (boxone(B, b, va[c], vp[c], plain=p, trial=(0, NP_[c]))["Y"][rg] for p in (False, True)); r = lambda y, t, v: f"{(y * t / v).sum() / (t * t / v).sum():.2f} +- {(t * t / v).sum() ** -.5:.2f}"; say(f"   light sky over box: weighted by companions {r(Y, z, va[c][rg])}; every lens once {r(Yp, zp, vp[c][rg])}; companions per lens at 30 to 300 kpc less chance ones, sky over box {np.average(lw, weights=D['W'][k]) / np.average((B['num'] - B['b'])[b], weights=B['W'][b]):.2f}")
        for lab, V, comp, src in (("sky, the lenses", D, True, "sky"), ("box", B, False, "box")):
            V1 = dict(V, W=V["W"]); wt = oncew(V)["w1"]
            for nm, s in (("as LVM1: every host with a companion once in the speeds, no spread of masses, every lens once in the light", 0.),):
                F = []
                for c in range(3):
                    k = cls(V, c); E = dict(V); mult = 1 / np.maximum(V["num"], 1); keep = V["R"] < 1000; E["wp"] = wt; z = one(E, k, dict(s=s, comp=comp), nb=0, plain=True) if src == "sky" else boxone(E, k, va[c], vp[c], dict(s=s), plain=True, trial=(0, NP_[c])); F.append(z["F"][0])
                say(f"{lab}, read {nm}: light over motion by class {f3(F, 2)}, joined {w @ F:.2f}")
    if mode == "break":
        from wfi7_lib import cat, cKDTree, uv
        d = np.load(os.path.join(B4.XD, "desi.npz")); H = np.flatnonzero((d["z"] > .02) & (d["z"] < .20) & (d["lm"] >= 10.6) & (d["lm"] < 11.7))[D["h"]]; C_ = cat(); un = C_["fl"] > 0; uu = uv(C_["ra"], C_["de"]); T = cKDTree(uu); u = uv(d["ra"][H], d["dec"][H]); me = T.query(u)[1]; ap = C_["ap"]; th = 1. / (B4.dc(D["z"]) / (1 + D["z"])); bri, frac = np.zeros(len(H)), np.ones(len(H))
        for a in range(0, len(H), 5000):
            for t, n in enumerate(T.query_ball_point(u[a:a + 5000], th[a:a + 5000], workers=2), a): n = np.array(n); n = n[n != me[t]]; q = un[n]; bri[t] = np.sum(q & (ap[n] < ap[me[t]] + .5)); near = ap[n] < ap[me[t]] + 2.5; frac[t] = 1 - q[near].mean() if near.any() else 1.
        say(f"hosts with an unmeasured target of at least about their own light (0.5 mag fainter or brighter) within 1 Mpc: {np.mean(bri > 0):.2f}; median share measured of the targets within 2.5 mag {np.median(frac):.2f}")
        for lab, cut in (("main", None), ("no unmeasured target of the host's own light or more within 1 Mpc", bri == 0), ("some such target", bri > 0), ("more than 0.85 of the neighbours' targets measured", frac > .85), ("less", frac <= .85)): line("sky, " + lab, three(D, cut=cut, nb=150), w)
        nn = D["num"]; say("hosts with one companion and with more, light with every such lens once, speeds of their own companions (no chance pairs taken off the light)")
        for lab, cut in (("one", nn == 1), ("two or more", nn >= 2)): line("sky, hosts with " + lab, three(D, cut=cut, nb=150, plain=True), w)
        zz = []
        for lab, cut in (("one", B["num"] == 1), ("two or more", B["num"] >= 2)): line("box, hosts with " + lab, [boxone(B, cls(B, c, cut), va[c], vp[c], plain=True, trial=(0, NP_[c])) for c in range(3)], w)
    open(os.path.join(ME, f"wfi16_after_{mode}.out"), "w").write("\n".join(CK.OUT) + "\n")
