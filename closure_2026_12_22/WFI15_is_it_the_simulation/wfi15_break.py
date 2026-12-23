"""WFI15 step 5, POST HOC: trying to break the word of wfi15_fit.py. python3 -W ignore -B wfi15_break.py far <draw> <variants...> | simba | read
far: far neighbours (3 to 12 Mpc, 1500 km/s) of the lone hosts and of all galaxies of each class, for every variant (WFI12's measure, on a grid); read: scatter needed, a free factor between light and matter, far neighbours in the fit.
kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; adopts nothing; "cold" means cold dark energy, never a particle."""
from wfi15_fit import *
WS, WE = np.array([.166, .173, .064]), np.array([.081, .068, .066])           # WFI12, ln w sky over UM
def far(name, draw, n=250, lt_=10.3):
    p = os.path.join(OUT, f"far_{name}_{draw}.npy")
    if os.path.exists(p): return
    B, g = catalogue(name, draw); BX = B["BOX"]; o = OPT["desi"]; t, d = grid("desi", o); a = np.sort(g["x"])[::-1]; lm = L.remap(g["x"], (np.interp(d * (BX / .7) ** 3, np.arange(1, len(a) + 1), a), t)); z = np.load(os.path.join(OUT, f"v_{name}_{draw}.npz")); n = int(BX); VH = 100 * np.sqrt(B["OM"] / B["A"] ** 3 + 1 - B["OM"]) * B["A"]; half = 1500 / VH; W_ = np.zeros((2, 3)); C_ = np.zeros((2, 3)); k = np.flatnonzero(lm > lt_); m = np.abs(np.fft.fftfreq(n) * n); R = np.sqrt(m[:, None] ** 2 + m[None] ** 2); rg = ((R > 2.1) & (R < 8.4)).astype("f4"); lz = np.clip(half + .5 - m, 0, 1).astype("f4"); ker = np.fft.rfftn(rg[:, :, None] * lz[None, None]); vol = rg.sum() * lz.sum()
    for ax in range(3):
        q = [y for y in range(3) if y != ax]; pos = np.c_[g["P"][:, q], g["P"][:, ax] + g["V"][:, ax] / VH] % BX; ix = lambda j: tuple(np.minimum(pos[j].astype(int), n - 1).T); D = np.zeros((n, n, n), "f4"); np.add.at(D, ix(k), 1.); D = np.fft.irfftn(np.fft.rfftn(D) * ker, s=D.shape, axes=(0, 1, 2)) / (len(k) / BX ** 3 * vol) - 1
        for c in range(3):
            for w, j in enumerate((z[f"h{c}"][z[f"x{c}"] == ax], np.flatnonzero((lm >= MC[c]) & (lm < MC[c + 1])))): v = D[ix(j)]; W_[w, c] += v.sum(); C_[w, c] += len(v)
    np.save(p, W_ / C_); print(name, draw, "w lone", f_(W_[0] / C_[0], 3), "all", f_(W_[1] / C_[1], 3), flush=True)
def fars(v, draws=(1, 2)): return np.mean([np.load(os.path.join(OUT, f"far_{v}_{d}.npy")) for d in draws], 0)
def simba():
    """Simba, matched by number, with extra noise in its star masses (as measured, 0.1 to 0.15 dex, and more): its light from the lone centrals' own halos, over the same without noise, times SBL1's; no word"""
    import wfi15_light as LI; K = LI.W7.kernel(2.6); B, g = catalogue("simbaN", 1); Zl = np.load(os.path.join(OUT, "simba_light.npz")); J, hist = LI.sky(); F_ = B["H"] / .7
    def lig(v, n):
        o = []
        for d in range(1, 5):
            z = np.load(os.path.join(OUT, f"v_{v}_{d}.npz")); r = []
            for i in range(3): h = z[f"h{i}"]; lm = z[f"l{i}"].astype(float); k = g["cen"][h]; h, lm = h[k], lm[k]; M, R, ms = g["m"][h] / .7, g["r"][h] * B["A"] / .7, 10 ** lm; T = LI.ring(K(np.maximum(M - ms, .5 * M), R, np.clip(g["c"][h], 2.5, 44.9), np.zeros(len(h)))) + ms[:, None] * LI.PT; w = LI.wts(LI.hb(lm, i), hist[f"{n}{i}all"]); e = J[n]["rings"][f"{i}all"]; r.append(LI.amp((w[:, None] * T).sum(0) / w.sum(), e["T"], e["e"]))
            o.append(r)
        return np.mean(o, 0)
    P_("POST HOC. Simba (by number) with extra noise in its star masses; four draws; chi-square for 9 with the box's noise; no other freedom")
    for s_ in ("", "_n0.1", "_n0.15", "_n0.2", "_n0.3", "_n0.4"):
        z = load("simbaN" + s_, (1, 2, 3, 4)); u = load("um"); lm0 = catalogue("simbaN", 1)[1]["x"]; t = []
        for n, nm in (("kids", "desi"), ("kids", "fresh"), ("new", "desi"), ("new", "fresh")):
            M = Model(nm, n); red = lambda y: (y.reshape(3, 3) * M.wp).sum(0); L0 = Zl["N" + n][0] * lig("simbaN" + s_, n) / lig("simbaN", n); dP = 2 * red(z[f"{nm}_Y"][0] - u[f"{nm}_Y"][0]); jP = np.array([2 * red(j - u[f"{nm}_Y"][0]) for j in z[f"{nm}_JK"][0]]); dN = np.log(z[f"{nm}_N"] / u[f"{nm}_N"]).reshape(3, 3).mean(0); jN = np.log(np.maximum(z[f"{nm}_NJ"], 1e-3) / u[f"{nm}_N"]).reshape(27, 3, 3).mean(1); X = np.c_[np.log(Zl["N" + n][1:]), jP, jN]; D = X - X.mean(0); Cb = 26 / 27 * D.T @ D; r = np.r_[(M.a - L0) / L0, M.P0 - dP, M.N0 - dN]; C = np.zeros((9, 9)); Ci = [np.linalg.inv(M.C[k]) for k in ("light", "speed", "number")]; C[:3, :3] = Ci[0] / np.outer(L0, L0); C[3:6, 3:6], C[6:, 6:] = Ci[1], Ci[2]; x = float(r @ np.linalg.solve(C + Cb, r)); t.append(f"{x:.1f} ({chi2.sf(x, 9):.2g})")
            if n == "kids" and nm == "desi": P_(f"   extra noise {s_[2:] or '0'}: over UM light {f_(L0)}, pull {f_(np.exp(dP))}, numbers {f_(np.exp(dN))}; sky over Simba: light {f_(M.a / L0)}, pull {f_(np.exp(M.P0 - dP))}, numbers {f_(np.exp(M.N0 - dN))}")
        P_("      chi-square (chance): KiDS+DESI, KiDS+fresh, DECADE+DESI, DECADE+fresh " + ", ".join(t))
def read():
    P_("POST HOC. 1. How much scatter does it take? best chi-square plus ranges for 9 with the true scatter of star mass at fixed halo held (its own penalty left out)")
    M4 = [Model(nm, n) for n, nm in (("kids", "desi"), ("kids", "fresh"), ("new", "desi"), ("new", "fresh"))]
    def gs(M, st): return float(np.interp(st, np.interp(0, [0, 1], [0, 1]) + M.st.mean(0), range(len(SG))))
    for st in (.10, .15, .17, .19, .21, .23, .25):
        r = []
        for M in M4: M.pen = (PEN[0], (0, 0)) + PEN[2:]; M.fix = {1: gs(M, st)}; r.append(M.best())
        P_(f"   scatter {st:.2f}: " + " ".join(f"{q[0]:.1f}" for q in r) + "   chance " + " ".join(f"{chi2.sf(q[0], 9):.2g}" for q in r) + f"   main: {show(M4[0], r[0][1])}")
    P_("   the same without gas, with sigma_8 and concentrations as in the box")
    for st in (.17, .19, .21, .23, .25):
        r = []
        for M in M4: M.pen = (PEN[0], (0, 0)) + PEN[2:]; M.fix = {1: gs(M, st), 3: 0., 4: .823, 5: 1.}; r.append(M.best())
        P_(f"   scatter {st:.2f}: " + " ".join(f"{q[0]:.1f}" for q in r) + "   chance " + " ".join(f"{chi2.sf(q[0], 9):.2g}" for q in r))
    P_("2. A free factor between what light feels and what matter feels, all ranges on: best factor, chi-square up by 1 on either side; chi-square at 1 and at 0.70")
    for M, lab in zip(M4, ("KiDS + DESI", "KiDS + fresh", "DECADE + DESI", "DECADE + fresh")):
        M.pen = PEN; M.fix = {}; a0 = M.a.copy(); ms = np.array([.5, .6, .7, .8, .9, 1., 1.1, 1.25, 1.4]); c = []
        for m in ms: M.a = a0 / m; M.ea, e0 = M.ea / m, M.ea; M.cov(); c.append(M.best()[0]); M.ea = e0
        M.a = a0; M.cov(); c = np.array(c); f = np.linspace(.5, 1.4, 901); y = np.interp(f, ms, c); from scipy.interpolate import CubicSpline; y = CubicSpline(ms, c)(f); i = y.argmin(); ok = f[y < y[i] + 1]; P_(f"   {lab}: {f[i]:.2f} [{ok[0]:.2f}, {ok[-1]:.2f}]; at 1 {c[5]:.1f}, at 0.70 {c[2]:.1f}, best {y[i]:.1f}")
    P_("3. Far neighbours, 3 to 12 Mpc: ln w of the variant over UM's, light middle heavy; lone hosts | all galaxies of the class. UM is tuned to how galaxies cluster; the sky's lone hosts are at +0.17 +- 0.08, +0.17 +- 0.07, +0.06 +- 0.07 (WFI12)")
    U = fars("um"); T = np.full((3, len(SG), 3, 2, 3), np.nan)
    for (ia, a), (ig, s), (iq, q) in itertools.product(enumerate(AL), enumerate(SG), ((0, 0.), (2, 1.))): T[ia, ig, iq] = np.log(fars(fn(a, s, q)) / U)
    T[:, :, 1] = .5 * (T[:, :, 0] + T[:, :, 2])
    for s in range(len(SG)): P_(f"   alpha 0.5, true scatter {M4[0].st[1, s]:.2f}: orphans kept {f_(T[1, s, 2, 0])} | {f_(T[1, s, 2, 1])}; dropped {f_(T[1, s, 0, 0])} | {f_(T[1, s, 0, 1])}")
    P_("   alpha 0 and 1 at scatter " + f"{M4[0].st[1, 2]:.2f}: {f_(T[0, 2, 2, 0])} | {f_(T[0, 2, 2, 1])}; {f_(T[2, 2, 2, 0])} | {f_(T[2, 2, 2, 1])}")
    Ci = np.linalg.inv(np.diag(WE ** 2 + .03 ** 2) + .05 ** 2); C2 = np.linalg.inv(np.diag(np.array([.05, .05, .08]) ** 2) + .05 ** 2)
    P_("   the fit with far neighbours added: (i) WFI12's three numbers for the lone hosts, for 12; (ii) and the clustering of all galaxies held to UM's within 0.05 0.05 0.08 and 0.05 in common, for 15")
    for lab, two in (("(i)", False), ("(ii)", True)):
        for M, nm in zip(M4, ("KiDS + DESI", "KiDS + fresh", "DECADE + DESI", "DECADE + fresh")):
            M.pen, M.fix = PEN, {}; ch0 = Model.chi
            def chi(s, x, parts=False, slip=1.):
                c = ch0(s, x, True, slip); t = s.tri(T, min(max(x[0], 0), 1) * 2, min(max(x[1], 0), 4), min(max(x[2], 0), 1) * 2); r = WS - t[0]; c["far"] = float(r @ Ci @ r); c["all far"] = float(t[1] @ C2 @ t[1]) if two else 0.; return c if parts else sum(c.values())
            Model.chi = chi; b = M.best(); nn = 15 if two else 12; P_(f"   {lab} {nm}: {b[0]:.1f} for {nn} (chance {chi2.sf(b[0], nn):.2g}); parts " + " ".join(f"{k} {v:.1f}" for k, v in M.chi(b[1], True).items()) + f"; {show(M, b[1])}"); Model.chi = ch0
    P_("4. Share of galaxies that are lone, DESI against the boxes (WFI4's rule, third shell): a recipe that spoils it is wrong"); o = OPT["desi"]; T_, _ = F.skypairs("desi", o); near = np.zeros(T_["n"], bool); near[T_["I"][(T_["lmj"] - T_["lm"][T_["I"]] > -o["iso"]) & (np.abs(T_["dv"]) < o["W"])]] = True; k = (T_["z"] > .13) & (T_["z"] < .18); ib = np.searchsorted(MC, T_["lm"], "right") - 1; P_("   DESI " + f_([(~near[k & (ib == c)]).mean() for c in range(3)], 3))
    B, g = catalogue("um", 1)
    for v in ("um", "a0.5_s0.15_q1", "a0.5_s0.25_q1", "a0.5_s0.35_q1", "a0.5_s0.5_q1", "a0.5_s0.5_q0"):
        z = np.load(os.path.join(OUT, f"v_{v}_1.npz")); n = [np.diff(np.interp(MC[c:c + 2], *(lambda q: (q[0], q[1]))(grid("desi", o))))[0] * -(250 / .7) ** 3 for c in range(3)]; P_(f"   {v:16s} " + f_(z["desi_HN"][6:9] / 3 / np.array(n), 3) + "  (hosts dropped by unseen heavier neighbours not put back)")
if __name__ == "__main__":
    np.seterr(all="ignore"); m = sys.argv[1]
    if m == "far": [far(v, int(sys.argv[2])) for v in sys.argv[3:]]
    if m == "simba": simba(); open(os.path.join(HERE, "wfi15_break_simba.out"), "w").write("\n".join(LOG) + "\n")
    if m == "read": read(); open(os.path.join(HERE, "wfi15_break.out"), "w").write("\n".join(LOG) + "\n")
