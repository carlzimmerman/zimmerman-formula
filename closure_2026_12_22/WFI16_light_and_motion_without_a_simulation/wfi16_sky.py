"""WFI16 on the sky: S = pull from the companions' speeds over the pull from bent light, the same lone lenses with the same weights on both sides, no simulated halo in it. python3 -W ignore -B wfi16_sky.py main | rows | colours | plain | law
kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; adopts nothing; "cold" means cold dark energy, never a particle."""
from wfi16_checks import *; import wfi16_checks as CK
OUT = CK.OUT
def three(D, o=None, cut=None, nb=300, V=None, vcut=None, comp=0, plain=False, seed=0): return [one(D, cls(D, c, cut), o or {}, V=V, kv=None if V is None else cls(V, c, vcut), nb=nb, comp=comp, plain=plain, seed=seed + c) for c in range(3)]
def line(lab, z, w):
    f, ow, sh, _ = join(z, w); say(f"{lab}: S {1 / f:.3f} (F {f:.3f} +- {ow:.3f}, concentration {sh:.3f}); S by class {f3([1 / q['F'][0] for q in z], 2)}; F by class {f3([q['F'][0] for q in z])} +- {f3([q['own'] for q in z])}, concentration {f3([q['shape'] for q in z])}"); return dict(F=[q["F"][0] for q in z], own=[q["own"] for q in z], shape=[q["shape"] for q in z], s=[q["s"][0] for q in z], f=f, fo=ow, fs=sh)
def word(S, e): return "LIGHT AND MOTION AGREE" if abs(S - 1) <= 2 * e and 1.43 - S > 2 * e else "LIGHT SEES LESS" if S - 1 >= 3 * e else "LIGHT SEES MORE" if 1 - S >= 3 * e else "CANNOT TELL"
if __name__ == "__main__":
    mode = sys.argv[1]; rd = lambda x: open(os.path.join(ME, f"wfi16_checks_{x}.out")).read(); assert "FAIL" not in rd("made") + rd("power") + rd("prep"); w = np.load(ST("prep.npz"))["w"]; JF = os.path.join(ME, f"wfi16_sky_{mode}.json"); J = {}
    if mode == "main":
        D, _ = skydata(); z = three(D, nb=400); J["main"] = line("sky, main", z, w)
        for c, q in enumerate(z): say(f"{NM[c]}: light, weighted by companions, Msun/pc^2 by ring to 1 Mpc {f3(q['Y'], 1)} +- {f3(q['var'] ** .5, 1)}; mean stars {math.log10(q['ms']):.2f}; halo of mean log mass {q['lm']:.2f}, spread 0.35, mass inside 100, 200, 300 kpc {f3(np.array(q['m']) / 1e12, 2)} e12; km/s by ring from light {f3(np.sqrt(q['s2']), 0)}, from speeds {f3(np.sqrt(q['s2'] * np.exp(q['av'][0])), 0)}; floors {f3(q['floor'], 2)}; number profile {f3(q['nu'], 2)} (chi-square {q['nc']:.1f}); concentrations {f3(q['p'], 2)}; pairs {q['pairs']}")
    if mode == "rows":
        D, _ = skydata()
        for r, o in ROWS.items():
            if r != "main": J[r] = line("sky, " + r, three(D, o, nb=60), w)
        for r, c in {"KiDS alone": D["sky"] == 0, "DECADE alone": D["sky"] == 1, "lone by 0.5 dex": D["strict"], "redshift below 0.13": D["z"] < .13, "redshift above 0.13": D["z"] >= .13}.items(): J[r] = line("sky, " + r, three(D, cut=c, nb=200), w)
        X_ = dict(D, O=D["O"].copy()); n0 = lambda k, m: (m @ D["O"][k, 2]) / (m @ D["Rn"][k, 2])
        for a in (0, 1):
            for c in range(3): k = cls(D, c, D["sky"] == a); X_["O"][k, 0] *= n0(k, (D["num"] - D["b"])[k]) / n0(k, np.ones(len(k)))
        J["extra sources round hosts with companions put right"] = line("sky, extra sources round hosts with companions put right", three(X_, nb=60), w); J["no correction for unmeasured targets"] = line("sky, no correction for unmeasured targets", three(D, dict(comp=False), nb=60), w); E, _ = skydata(src="f"); J["DECADE's far source bins"] = line("sky, DECADE's far source bins", three(E, nb=200), w); del E
        D, A = skydata(True); J["speeds from all of DESI"] = line("sky, speeds from all of DESI", three(D, V=A, nb=200), w); say(f"   pairs {[int(np.sum((A['R'] < 300) & (A['cl'][A['I']] == c))) for c in range(3)]}")
    if mode == "colours":
        D, _ = skydata()
        for lab, u in (("red", D["red"]), ("blue", ~D["red"])): z = three(D, cut=u, nb=300); J[lab] = line("sky, " + lab + " (classes joined by their own errors)", z, None); say("   weights " + f3(join(z)[3], 2) + "; light by ring " + " | ".join(f3(q["Y"][:7], 0) + " +- " + f3(q["var"][:7] ** .5, 0) for q in z) + "; pairs " + " ".join(str(q["pairs"]) for q in z))
    if mode == "plain":             # third number: every lens once in the light; and how much brighter lenses with companions are
        D, _ = skydata(); B, va, vp, NP_, _ = load(); z, zp = three(D, nb=200), three(D, nb=200, plain=True); zb, zq = ([boxone(B, cls(B, c), va[c], vp[c], plain=p, trial=(0, NP_[c])) for c in range(3)] for p in (False, True)); J["plain"] = line("sky, light with every lens counted once, speeds as before", zp, w); line("box, the same", zq, w)
        for c in range(3): rg = slice(0, 7); u = zp[c]["Y"][rg]; q = 1 / zp[c]["var"][rg]; r = lambda a: (a[rg] * u * q).sum() / (u * u * q).sum(); g = one(D, cls(D, c), dict(), nb=0); say(f"{NM[c]}: light weighted by companions over light with every lens once, one factor: sky {r(z[c]['Y']):.2f} +- {math.sqrt((u * u * q * q * z[c]['var'][rg]).sum()) / (u * u * q).sum():.2f}; box {(zb[c]['Y'][rg] * zq[c]['Y'][rg] * q).sum() / (zq[c]['Y'][rg] ** 2 * q).sum():.2f}")
        t = halotable("nfw")[2]; sp_ = (.2, .3, .4, .5); fac = []
        for s in sp_: e, wq = mixture(s); L_ = lambda x: (wq @ look(t, x + np.log10(e), 1))[:7].mean(); m = np.array([12.5, 12.9, 13.6]); fac.append([(L_(x + .9 * s * s * LT)) / L_(x) for x in m])
        for s, f in zip(sp_, fac): F = [q["F"][0] * y for q, y in zip(zp, f)]; J[f"plain, spread {s}"] = dict(F=F, f=float(w @ F)); say(f"third number, spread {s} dex, companions as mass to the 0.9: light of hosts with companions {f3(f, 2)} times the plain one; S {1 / (w @ F):.2f}, by class {f3(1 / np.array(F), 2)} +- {f3([q['own'] / q['F'][0] ** 2 / y for q, y in zip(zp, f)], 2)}")
    if mode == "law":               # RBS1's way of reading the law off the speeds, on the sky and on the box's own companions
        D, A = skydata(True); B, va, vp, NP_, _ = load(); NS = np.exp(np.linspace(np.log(.3), np.log(40), 50)); L_ = B4.L
        def need(V, k, foot, comp, s=0., npair=None):
            u = np.zeros(V["n"], bool); u[k] = True; u = u[V["I"]]; wp = V["W"][V["I"]]; nu, _ = numberprofile(V["R"][u], V["v"][u], (wp / (V["cp"] if comp else 1.))[u]); H = histo(V, k, wp, np.ones((1, len(k)))); iu = u & (V["R"] < 300); neff = wp[iu].sum() ** 2 / (wp[iu] ** 2).sum(); H *= (neff if npair is None else npair) / H.sum(); ms = 10 ** np.average(V["lm"][V["I"][iu]], weights=wp[iu]); LL = []; U = np.diff(VE) / 1500; e, wq = mixture(s)
            for N in NS: s2 = ringmean(nu, L_.A.lawmass(RG, N * ms, L_.A.A0K[foot]), 0., V["R"][iu], wp[iu]); LL.append(sum(bestfloor(H[:, r], cdfs(s2[r] * e, 1500, 15., wq, np.ones(1)), U)[0][0, 0] for r in range(NV)))
            LL = np.array(LL); j = int(np.clip(LL.argmax(), 1, len(NS) - 2)); q = LL[j - 1:j + 2]; h = q[0] - 2 * q[1] + q[2]; st = np.log(NS[1] / NS[0]); return np.exp(np.log(NS[j]) + st * .5 * (q[0] - q[2]) / h), st * abs(h) ** -.5, LL.max()
        blueB = np.zeros(B["n"], bool)
        for c in range(3):
            for s in range(3): k = np.flatnonzero((B["cl"] == c) & (B["shell"] == s)); a = np.flatnonzero((A["cl"] == c) & (A["shell"] == s)); blueB[k[B["ss"][k] > np.quantile(B["ss"][k], A["red"][a].mean())]] = True
        for ft in L_.FT:
            for lab, V, col, comp in (("sky, all of DESI", A, A["red"], True), ("sky, the lenses", D, D["red"], True), ("box", B, ~blueB, False)):
                for cn, u in (("all", np.ones(V["n"], bool)), ("red", col), ("blue", ~col)): r = [need(V, cls(V, c, u), ft, comp, npair=NP_[c] if lab == "box" else None) for c in range(3)]; J[f"{ft} {lab} {cn}"] = [x[:2] for x in r]; say(f"[{ft}] {lab}, {cn}: star masses the law needs by RBS1's way, light middle heavy " + " ".join(f"{x[0]:.2f}+-{x[0] * x[1]:.2f}" for x in r))
    json.dump(J, open(JF, "w"), indent=0, default=float); open(os.path.join(ME, f"wfi16_sky_{mode}.out"), "w").write("\n".join(OUT) + "\n")
