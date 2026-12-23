"""LSP1: light over spin. python3 -W ignore -B lsp1_grade.py forecast | plant | checks | real. Only real reads the shear towards the lenses. kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; adopts nothing"""
from lsp1_lib import *; import glob, wfi21_lib as W21; from scipy.stats import chi2
EF = np.array([9.6, 9.9, 10.2, 10.4, 10.6, 10.9, 11.2]); UMOFF = .04      # DESI's log star mass + UMOFF = simulated log star mass (WFI7's ranking: 10.6 is 10.643, 10.9 is 10.918, 11.2 is 11.230)
MAIN = (2, 7); SKY = ("kids", "dec_"); NP = 20; NBT = 300; NRD = 24; SPIN, SIM = .11, .08; N.NRD = SH.NRD = NRD      # rings 45 to 300 kpc; share of error put on the spin's forecast and on the simulated one
def umlight(lm, tag="_b"):
    U = np.load(S + f"/um{tag}.npz"); eb = U["eb"]; t = np.log(np.maximum(np.array([np.mean([U[f"{i}_{a}"].sum(0) for a in range(3)], 0) for i in range(len(eb) - 1)]), 1e-3)); x = np.clip((lm + UMOFF - eb[0] - .1) / .2, 0, len(eb) - 2.001); i = np.clip(np.floor(x).astype(int), 0, len(eb) - 3); f = (x - i)[:, None]; return np.exp((1 - f) * t[i] + f * t[i + 1])
def parts(what, sk):
    f = [np.load(q) for q in sorted(glob.glob(os.path.join(S, f"{what}_{sk}_*_*.npz")))]; I = np.concatenate([q["I"] for q in f]); o = np.argsort(I); return I[o], np.concatenate([q["O"] for q in f], 1)[:, o], np.concatenate([q["R"] for q in f], 2)[:, :, o]
KC = np.load(os.path.join(E_, "lvm1", "light.npz"))
class Lenses:
    """what: field (lone star-forming galaxies, speed from discs of like star mass) or own (discs with their own speed). Holds, per sky, calibrated sums [lens, 0 shear / 1 cross / 2 weight, ring] and those of the random points, for every choice of source bins and repair"""
    def __init__(F, what):
        F.what = what
        if what == "field": F.d = pd.read_pickle(S + "/field.pkl"); F.lm = F.d.lm.values; F.cl = F.d.cl.values; F.ra = F.d.ra.values
        else: D = table(); ok, _ = lone(D, .5, 1000., .3); F.d = D; F.ok = ok; F.lm = D.lms.values - np.where(D.kind == "radio", .284, .199); F.cl = np.where(ok, np.digitize(D.mb.values, [9.8, 10.3, 10.7]), -1); F.ra = D.ra.values
        F.z = F.d.z.values; F.raw = {sk: parts(what, sk) for sk in SKY}; F.Q = {}
        for tag, bins, rep in (("main", range(4), True), ("far", (2, 3), True), ("near", (0, 1), True), ("norep", range(4), False)):
            for sk in SKY:
                I, O, R = F.raw[sk]; z = F.z[I]; q = F.cl[I]
                if sk == "kids": k = np.interp(z, KC["GR"], KC["cal"])[:, None, None]; o, r = O[0][:, :3].copy(), R[:, 0][:, :, :3].sum(0); o[:, :2] *= k; r[:, :2] *= k
                else:
                    if rep: kk = np.flatnonzero(q >= 0); H_ = N.hidden(O[:, kk], R[:, :, kk], z[kk], np.where(q[kk] == q[kk].min(), 0, 1)); O = O.copy(); O[:, kk] = N.repair(O[:, kk], R[:, :, kk], z[kk], q[kk], H_)[0]
                    ra = N.con(F.ra[I]); o, r = W21.join(O, z, ra, bins=bins, dz=.15)[:, :3], sum(W21.join(R[i], z, ra, bins=bins, dz=.15) for i in (0, 1))[:, :3]
                F.Q[tag, sk] = I, o, r
        F.fore()
    def fore(F):
        F.T = {}
        if F.what == "own":
            D = F.d; star = ring((1 / (np.pi * RM ** 2) / 1e6)[None])[0]
            for ft in FT: F.T["law " + ft] = lawlight(lawmass(D, ft), ft)
            lh, _, _ = spinhalo(D); F.T["halo by spin"] = ring(nfwlight(10 ** lh, cmr(10 ** lh))) + 10 ** D.mb.values[:, None] * star; F.T["simulated"] = umlight(D.lms.values - np.where(D.kind == "radio", .284, .199)); F.TM = lawlight(D.mb.values, "canonical"); return
        s = F.s = spinners(); F.rad = (s.kind == "radio").values; star = ring((1 / (np.pi * RM ** 2) / 1e6)[None])[0]; e = {("law " + ft): lawlight(lawmass(s, ft), ft) for ft in FT}
        for nm, kw in (("halo by spin", {}), ("halo by spin, denser", dict(dc=.1)), ("halo by spin, looser", dict(dc=-.1)), ("halo by spin, squeezed", dict(contract=.3))): lh, _, _ = spinhalo(s, **kw); e[nm] = ring(nfwlight(10 ** lh, cmr(10 ** lh, kw.get("dc", 0.)))) + 10 ** s.mb.values[:, None] * star
        F.T = {k: F.spread(v) for k, v in e.items()}
        for ft in FT: F.T[f"law {ft}, radio"], F.T[f"law {ft}, optical"] = F.spread(e["law " + ft], F.rad), F.spread(e["law " + ft], ~F.rad)
        F.T["simulated"] = umlight(F.lm); F.TM = lawlight(F.lm + .35, "canonical")      # weights only
    def spread(F, T, m=None):
        """light of a lens = mean over the discs of like star mass (0.07 dex wide), radio and optical discs half each"""
        s, t, gr = F.s, 0, np.arange(9.5, 11.31, .05); ms = [m] if m is not None else [F.rad, ~F.rad]
        for q in ms: K = np.exp(-.5 * ((s.lmd.values[q][None] - gr[:, None]) / .07) ** 2); K /= K.sum(1, keepdims=True); mu = K @ s.lmd.values[q]; y = np.log(K @ T[q]); sl = np.gradient(y, mu, axis=0); t = t + np.exp(y + sl * (gr - mu)[:, None]) / len(ms)
        x = (F.lm - gr[0]) / .05; i = x.astype(int); f = (x - i)[:, None]; return np.exp((1 - f) * np.log(t[i]) + f * np.log(t[i + 1]))
    def amp(F, T, cl=None, rg=MAIN, tag="main", comp=0, skies=SKY, cut=None, sub=True, err=True, seed=1):
        """light over the forecast T, and its error: the larger of 20 patches per sky left out and lenses drawn again; the random points' own noise added"""
        cl = np.unique(F.cl[F.cl >= 0]) if cl is None else cl; a, b, g = [], [], []; r = slice(*rg)
        for n, sk in enumerate(skies):
            I, o, R = F.Q[tag, sk]; k = np.isin(F.cl[I], list(cl)) & (True if cut is None else cut[I]); J = I[k]; q = F.cl[J]; x = o[k, comp][:, r].copy()
            if sub:
                for c in cl: u = q == c; x[u] -= o[k][u, 2][:, r] * (R[k][u, comp].sum(0) / np.maximum(R[k][u, 2].sum(0), 1e-9))[r]
            a.append((F.TM[J][:, r] * x).sum(1)); b.append((F.TM[J][:, r] * T[J][:, r] * o[k, 2][:, r]).sum(1)); ra = F.ra[J] if sk == "kids" else N.con(F.ra[J]); g.append(n * NP + np.clip(np.searchsorted(np.quantile(ra, np.linspace(0, 1, NP + 1)[1:-1]), ra), 0, NP - 1))
        a, b, g = map(np.concatenate, (a, b, g)); A = a.sum() / b.sum()
        if not err: return A
        ga, gb = np.bincount(g, a), np.bincount(g, b); jk = (a.sum() - ga) / (b.sum() - gb); m = len(ga); ej = np.sqrt((m - 1) / m * ((jk - jk.mean()) ** 2).sum()); rn = np.random.default_rng(seed); bt = []
        for _ in range(NBT): w = np.bincount(rn.integers(0, len(a), len(a)), minlength=len(a)); bt.append((w @ a) / (w @ b))
        return A, max(ej, np.std(bt)) * np.sqrt(1 + 1 / NRD)
    def noise(F, T, cl=None, rg=MAIN, tag="main", skies=SKY):
        """error to expect, from the shear towards random points, brought to the lenses' own weights"""
        cl = np.unique(F.cl[F.cl >= 0]) if cl is None else cl; n = d = 0.; r = slice(*rg)
        for sk in skies: I, o, R = F.Q[tag, sk]; k = np.isin(F.cl[I], list(cl)); J = I[k]; n += ((F.TM[J][:, r] * R[k, 0][:, r]).sum(1) ** 2).sum() / NRD * o[k, 2][:, r].sum() / (R[k, 2][:, r].sum() / NRD); d += (F.TM[J][:, r] * T[J][:, r] * o[k, 2][:, r]).sum()
        return n ** .5 / d
    def over(F, X, Y, cl=None, rg=MAIN): return F.amp_model(X, Y, cl, rg)
    def amp_model(F, X, Y, cl=None, rg=MAIN):
        cl = np.unique(F.cl[F.cl >= 0]) if cl is None else cl; a = b = 0.; r = slice(*rg)
        for sk in SKY: I, o, R = F.Q["main", sk]; k = np.isin(F.cl[I], list(cl)); J = I[k]; w = o[k, 2][:, r] * F.TM[J][:, r]; a += (w * X[J][:, r]).sum(); b += (w * Y[J][:, r]).sum()
        return a / b
LOW, HIGH = (0, 1, 2, 3), (4, 5)
def w1(A, e): z = (A - 1) / np.hypot(e, SPIN); return z, "LIGHT KEEPS UP WITH THE SPIN" if abs(z) < 2 else ("LIGHT FALLS SHORT OF THE SPIN" if z < 0 else "LIGHT OUTRUNS THE SPIN") if abs(z) >= 3 else "STRAINED"
def w2(f, e): z = (f - 1) / np.hypot(e, SIM); return z, "TOO HEAVY" if z <= -3 else "LEANS TO TOO HEAVY" if z <= -2 else "FIT" if z < 2 else "TOO LIGHT"
def lane(A, e, f, ef):
    z, a = w1(A, e); y, b = w2(f, ef); return "THE SPIN EXPLAINS THE WEAK LIGHT: SIMULATED HALOS ARE TOO HEAVY" if a.startswith("LIGHT KEEPS") and b == "TOO HEAVY" else "THE LIGHT IS TOO WEAK EVEN FOR THE SPIN" if z <= -3 else "THE LIGHT IS TOO STRONG FOR THE SPIN" if z >= 3 else "CANNOT TELL"
if __name__ == "__main__":
    mode = sys.argv[1]; OUT = []
    def P_(s): print(s, flush=True); OUT.append(s)
    F = Lenses("field"); G = Lenses("own"); B = {f: F.T["law " + f] for f in FT}
    if mode == "forecast":
        P_("lone star-forming galaxies per class (log star mass 9.6 9.9 10.2 10.4 10.6 10.9 11.2) " + " ".join(str((F.cl == i).sum()) for i in range(6)) + f" = {len(F.d)}; discs that give the speed, radio + optical: " + " ".join(f"{((np.digitize(F.s.lmd, EF) - 1 == i) & F.rad).sum()}+{((np.digitize(F.s.lmd, EF) - 1 == i) & ~F.rad).sum()}" for i in range(6)))
        P_("forecasts over the law's by spin, canonical, 45 to 300 kpc: per class | all | below 10.6 | above | rings 45-95, 95-205, 205-300")
        for nm, T in F.T.items(): P_(f"  {nm:26s} " + " ".join(f"{F.over(T, B['canonical'], [i]):.2f}" for i in range(6)) + f" | {F.over(T, B['canonical']):.3f} | {F.over(T, B['canonical'], LOW):.3f} | {F.over(T, B['canonical'], HIGH):.3f} | " + " ".join(f"{F.over(T, B['canonical'], None, r):.2f}" for r in ((2, 4), (4, 6), (6, 7))))
        P_("error to expect: per class " + " ".join(f"{F.noise(B['canonical'], [i]):.3f}" for i in range(6)) + f" | all {F.noise(B['canonical']):.3f} | below 10.6 {F.noise(B['canonical'], LOW):.3f} | above {F.noise(B['canonical'], HIGH):.3f} | rings " + " ".join(f"{F.noise(B['canonical'], None, r):.3f}" for r in ((2, 4), (4, 6), (6, 7))) + f" | KiDS {F.noise(B['canonical'], skies=SKY[:1]):.3f} DECADE {F.noise(B['canonical'], skies=SKY[1:]):.3f}")
        g = G.T["law canonical"]; P_(f"discs with their own speed: {G.ok.sum()} lone of {len(G.d)}; error to expect {G.noise(g):.3f}; law alt {G.over(G.T['law alt'], g):.3f}, halo by spin {G.over(G.T['halo by spin'], g):.3f}, simulated {G.over(G.T['simulated'], g):.3f}")
    if mode == "plant":
        import ctypes; LB = ctypes.CDLL(os.path.join(W0.STORE, "wfi7_loop.so")); lr = np.log(RM); T = lawlight(lawmass(F.s, "canonical"), "canonical"); x = np.linspace(np.log(20.), np.log(1000.), 60); gr = np.arange(9.5, 11.31, .05)
        pt = np.array([law(10 ** m, "canonical", np.exp(x)) for m in (10.5, 11.0)]); m_ = np.where(F.lm < 10.4, 0, 1); tab = pt[m_]; ex = ring(np.array([law(10 ** m, "canonical") for m in (10.5, 11.0)]))[m_]; o_ = []
        for sk in SKY:
            I, O, R = F.raw[sk]; J = I[::12]; g_ = [SH.kids()] if sk == "kids" else W21.grids(); ra = F.ra[J] if sk == "kids" else N.con(F.ra[J]); v = np.array([SH.run(LB, q, ra, F.d.de.values[J], F.z[J], .2, (x[0], x[1] - x[0], tab[J])) for q in g_]); v = v[0] if sk == "kids" else W21.join(v, F.z[J], ra, dz=.2); r = slice(*MAIN); o_.append((v[:, 5][:, r].sum() / (v[:, 2][:, r] * ex[J][:, r]).sum())); P_(f"planted light of a known law galaxy, {sk}: comes back at {o_[-1]:.4f}")
        P_("PASS" if all(abs(v - 1) < .02 for v in o_) else "FAIL")
    if mode == "checks":
        A, e = F.amp(B["canonical"], comp=1); a2, e2 = G.amp(G.T["law canonical"], comp=1); P_(f"(b) cross shear over the spin's light {A:+.3f} +- {e:.3f}; discs with their own speed {a2:+.3f} +- {e2:.3f}: {'PASS' if abs(A) < 3 * e and abs(a2) < 3 * e2 else 'FAIL'}"); q = [F.amp(B["canonical"], [i], (r, r + 1), comp=1) for i in range(6) for r in range(*MAIN)]; c = sum((u / v) ** 2 for u, v in q); P_(f"    by class and ring: chi-square {c:.1f} for {len(q)}, chance {chi2.sf(c, len(q)):.2f}: {'PASS' if chi2.sf(c, len(q)) > .01 else 'FAIL'}")
        for sk in SKY: I, o, R = F.Q["main", sk]; r = slice(*MAIN); a = (F.TM[I][:, r] * R[:, 0][:, r]).sum(1); b = (F.TM[I][:, r] * B["canonical"][I][:, r] * R[:, 2][:, r]).sum(); g = np.clip(np.searchsorted(np.quantile(F.ra[I], np.linspace(0, 1, 21)[1:-1]), F.ra[I]), 0, 19); v = np.bincount(g, a) / b; P_(f"(c) shear towards random points over the spin's light, {sk}: {a.sum() / b:+.4f} +- {np.sqrt(20 / 19 * ((v - v.mean()) ** 2).sum()):.4f}")
        # (d) known answer: WFI7's own lone RED galaxies of 10.9 to 11.2, its sums and this lane's rings: light times radius, 65 (60) to 300 kpc
        LB = SH.ctypes.CDLL(os.path.join(W0.STORE, "wfi7_loop.so"))
        for sk, nm in (("kids", "kids"), ("dec_", "new")):
            Z = np.load(os.path.join(W0.STORE, f"lens_{nm}.npz")); X = np.load(os.path.join(W0.STORE, f"sums_{nm}.npz")); k = np.flatnonzero((Z["kl"] == 1) & Z["red"]); tag = "O2" if nm == "kids" else "On"; O7 = X[tag][k]; E7 = np.array([60., 75, 95, 120, 150, 190, 240, 300]); m7 = np.sqrt(E7[1:] * E7[:-1]); c = np.interp(Z["z"][k], KC["GR"], KC["cal"])[:, None] if nm == "kids" else 1.; a7 = (O7[:, 0, :7] * c / m7).sum() / (O7[:, 2, :7] / m7 ** 2).sum(); g_ = [SH.kids()] if nm == "kids" else W21.grids(); ra = Z["ra"][k] if nm == "kids" else N.con(Z["ra"][k]); v = np.array([SH.run(LB, q, ra, Z["de"][k], Z["z"][k], .2) for q in g_]); v = v[0] if nm == "kids" else W21.join(v, Z["z"][k], ra); mm = np.sqrt(ED[1:] * ED[:-1])[3:7]; a = (v[:, 0, 3:7] * c / mm).sum() / (v[:, 2, 3:7] / mm ** 2).sum(); P_(f"(d) WFI7's red lone galaxies 10.9 to 11.2 on {nm}: light times radius {a:.0f} here, {a7:.0f} from WFI7's sums, ratio {a / a7:.3f}: {'PASS' if abs(a / a7 - 1) < .05 else 'FAIL'}")
    if mode == "real":
        f0, ef0 = F.amp(F.T["simulated"]); rows = {}
        for ft in FT:
            T = B[ft]; A, e = F.amp(T); z, a = w1(A, e); y, b = w2(f0, ef0); main = lane(A, e, f0, ef0); P_(f"[{ft}] light over the law's light by spin {A:.3f} +- {e:.3f} (with the spin's own error {np.hypot(e, SPIN):.3f}), {z:+.1f} errors from 1: {a}; light over simulated halos' {f0:.3f} +- {ef0:.3f}, {y:+.1f}: {b}\n   LANE: {main}")
            cl = [F.amp(T, [i]) for i in range(6)]; P_("   per class " + "  ".join(f"{u:.2f} +- {v:.2f}" for u, v in cl)); lo, hi = F.amp(T, LOW), F.amp(T, HIGH); P_(f"   below 10.6 (never read before) {lo[0]:.3f} +- {lo[1]:.3f}: {w1(*lo)[1]}; above {hi[0]:.3f} +- {hi[1]:.3f}: {w1(*hi)[1]}")
            c = hi[0] / lo[0]; ec = c * np.hypot(np.hypot(hi[1] / hi[0], lo[1] / lo[0]), .05); u = F.over(F.T["simulated"], T, HIGH) / F.over(F.T["simulated"], T, LOW); P_(f"   climb with star mass, no level needed: {c:.2f} +- {ec:.2f}; spin 1, simulated halos {u:.2f}: " + ("CLIMBS AS THE SPIN" if abs(c - 1) < 2 * ec and u - c >= 3 * ec else "CLIMBS AS SIMULATED HALOS" if abs(c - u) < 2 * ec and c - 1 >= 3 * ec else "CANNOT TELL"))
            P_("   by ring, 20 kpc to 1 Mpc: " + " ".join(f"{u:.2f}({v:.2f})" for u, v in (F.amp(T, None, (r, r + 1)) for r in range(NR))))
            g, eg = G.amp(G.T["law " + ft]); P_(f"   discs with their own speed ({G.ok.sum()}): {g:.3f} +- {eg:.3f}: {w1(g, eg)[1]}; against the large sample {(g - A) / np.hypot(e, eg):+.1f} errors: {'SAME' if abs(g - A) < 2 * np.hypot(e, eg) else 'NOT THE SAME'}; by ordinary mass " + "  ".join(f"{u:.2f} +- {v:.2f}" for u, v in (G.amp(G.T["law " + ft], [i]) for i in range(4))) + "; radio, optical " + "  ".join(f"{u:.2f} +- {v:.2f}" for u, v in (G.amp(G.T["law " + ft], cut=(G.d.kind == q).values) for q in ("radio", "optical"))))
            R = {"KiDS alone": dict(skies=SKY[:1]), "DECADE alone": dict(skies=SKY[1:]), "far sources, DECADE": dict(skies=SKY[1:], tag="far"), "near sources, DECADE": dict(skies=SKY[1:], tag="near"), "lone by WFI7's rule": dict(cut=F.d.strict.values), "rings 65 to 300": dict(rg=(3, 7)), "rings 45 to 205": dict(rg=(2, 6)), "rings 20 to 300": dict(rg=(0, 7)), "no repair": dict(tag="norep"), "random points not taken off": dict(sub=False), "z above 0.10": dict(cut=F.z > .10), "z below 0.14": dict(cut=F.z < .14), "below 10.6": dict(cl=LOW), "above 10.6": dict(cl=HIGH)}; ch = []
            for nm, kw in R.items(): p, q = F.amp(T, **kw); s_, t_ = F.amp(F.T["simulated"], **kw); w = lane(p, q, s_, t_); ch += [nm] * (w != main); P_(f"     {nm:28s} {p:.3f} +- {q:.3f}; simulated {s_:.3f} +- {t_:.3f}  {w if w != main else '='}")
            for q in ("radio", "optical"): p, v = F.amp(F.T[f"law {ft}, {q}"]); w = lane(p, v, f0, ef0); ch += [q + " speeds alone"] * (w != main); P_(f"     {q + ' speeds alone':28s} {p:.3f} +- {v:.3f}  {w if w != main else '='}")
            P_(f"   [{ft}] {main}" + (f" [FRAGILE: {', '.join(ch)}]" if ch else ", no row changes it"))
        P_("light over other forecasts: " + "; ".join(f"{nm} {u:.3f} +- {v:.3f}" for nm in ("halo by spin", "halo by spin, denser", "halo by spin, looser", "halo by spin, squeezed") for u, v in [F.amp(F.T[nm])]))
    open(os.path.join(H, f"lsp1_{mode}.out"), "w").write("\n".join(OUT) + "\n")
