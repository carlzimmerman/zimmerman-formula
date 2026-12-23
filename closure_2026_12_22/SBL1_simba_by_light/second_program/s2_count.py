"""SBL1 second program: Simba's light bending round lone galaxies beside WFI7's. python3 -W ignore -B s2_count.py count | rows | mutate | um   -> s2_<mode>.out, .json
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from s2_lib import *; from scipy.stats import chi2
OUT = []; IN = slice(0, 7)
def P(s=""): print(s, flush=True); OUT.append(s)
def typical(b, D):
    k = np.flatnonzero(b.cen & np.isfinite(D[0][b.par])); g = np.arange(9.6, 12.01, .1); k = k[b.lm[k] > 9.5]; b.typ = (g, np.array([np.median(D[0][b.par[k[np.argsort(np.abs(b.lm[k] - x))[:40]]]]) for x in g]))
def sample(b, H, D, lmf, S, iso=.15, seed=5, hist="h", pick=None, **kw):
    """lmf(i): star mass of every galaxy on the scale of class i -> per class: galaxies, weights, signals"""
    out = []; g = np.random.default_rng(seed)
    for i in range(3):
        l = lmf(i); K, W, T = [], [], []
        for ax in range(3):
            dr = [lone(b, l, i, ax, g.random(len(l)) < MEAS, iso) for _ in range(4)]; k, m = np.unique(np.concatenate(dr), return_counts=True)
            if pick is not None: u = pick[k]; k, m = k[u], m[u]
            K.append(k); W.append(m); T.append(signal(b, H, D, k, l[k], ax, **kw))
        k, m, T = np.concatenate(K), np.concatenate(W).astype(float), np.concatenate(T, 1); room = (np.clip((b.gx[k] / (b.L / 2)).astype(int), 0, 1) @ np.array([4, 2, 1])); q = dict(k=k, m=m, T=T, l=l[k], room=room, w=weights(l[k], m, S[f"{hist}{i}"], i)); q["mean"] = (q["w"][None, :, None] * T).sum(1) / q["w"].sum(); J = []
        for r in range(8): u = room != r; w = weights(l[k][u], m[u], S[f"{hist}{i}"], i); J.append((w[:, None] * T[:, u].sum(0)).sum(0) / w.sum())
        q["jk"] = np.array(J); q["share"] = m.sum() / 12 / (MEAS * ((l >= EDGE[i]) & (l < EDGE[i + 1])).sum()); out.append(q)
    return out
def grade(s, Y, e, A, E, rg=IN):
    T = np.array([q["mean"].sum(0) for q in s]); a = np.array([amp(Y[i], e[i], T[i], rg) for i in range(3)]); j = np.array([amp(Y[i], e[i], s[i]["jk"], rg) for i in range(3)]); d = j - j.mean(1, keepdims=True); B = 7 / 8 * d @ d.T; sg = E * a / A; C = np.diag(sg ** 2 + .05 ** 2) + .04 ** 2 + B; return a, sg, np.sqrt(np.diag(B)), C
def line(nm, g):
    a, sg, bx, C = g; w, f, er, x, p = word(a, C); P(f"{nm}: a_c {a[0]:.3f} {a[1]:.3f} {a[2]:.3f} (own errors {sg[0]:.3f} {sg[1]:.3f} {sg[2]:.3f}; box {bx[0]:.3f} {bx[1]:.3f} {bx[2]:.3f}); f {f:.3f} +- {er:.3f}; chi-square {x:.1f} for 3, chance {p:.1e} -> {w}"); return dict(a=a.tolist(), own=sg.tolist(), box=bx.tolist(), f=f, ef=er, chi2=x, p=p, word=w)
def about(b, D, s):
    for i, q in enumerate(s):
        k = q["k"]; h = b.par[k]; c = b.c0[h] == k; Mv = D[0][h] + b.ms[k]; w = q["w"]; P(f"   class {i}: {len(np.unique(k))} different galaxies, {q['m'].sum() / 12:.0f} per draw and line of sight; lone share {q['share']:.2f}; satellites {(w * ~c).sum() / w.sum():.3f}; mean star mass {(w * q['l']).sum() / w.sum():.3f}; centrals: log of mean M200c {np.log10((w * b.M[h, 0])[c].sum() / w[c].sum()):.2f}, of mean virial mass {np.log10((w * Mv)[c].sum() / w[c].sum()):.2f}"); P("      signal " + " ".join(f"{x:.1f}" for x in q["mean"].sum(0)) + " | dark " + " ".join(f"{x:.1f}" for x in q["mean"][0]) + " | others " + " ".join(f"{x:.1f}" for x in q["mean"][2]))
def shuffled(b, D, g):
    h = b.par[np.flatnonzero(b.cen & (b.ms > 1e10))]; p = g.permutation(h); o = [x.copy() for x in D[:3]]
    for x, y in zip(o, D): x[h] = y[p]
    return o
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
def lawsig(M, foot, cut=1000.):
    """the law g^2 / (a0 + g) = g_N round M star masses, extra mass cut at 1 Mpc"""
    a0 = A0[foot] * 3.0857e13; r = np.geomspace(.05, cut, 3000); m = M * (np.sqrt(1 + 4 * a0 * r ** 2 / (GK * M)) - 1) / 2; o = []
    for R in RP: o.append((M + np.interp(R, r, m) + quadout(r, m, R, cut)) / np.pi / R ** 2 - sigma(r, m, R, cut))
    return ringmean(np.array(o)) / 1e6
def sigma(r, m, R, cut): v = np.linspace(0, np.arccosh(cut / R) if cut > R else 0., 1500); x = R * np.cosh(v); d = np.interp(x, r, np.gradient(m, r)) / (4 * np.pi * x * x); return 2 * np.trapz(d * x, v)
def quadout(r, m, R, cut): v = np.linspace(0, np.arccosh(cut / R) if cut > R else 0., 1500); x = R * np.cosh(v); return np.trapz(np.interp(x, r, np.gradient(m, r)) * (1 - np.tanh(v)) * R * np.sinh(v), v)
def law(s, Y, e, sg, C, TS):
    """best N from 1.15 to 2, chi-square of the a_c against the law's, all in units of the signal TS"""
    G = np.arange(9.9, 12.61, .1); NG = np.linspace(1.15, 2, 18); a = np.array([amp(Y[i], e[i], TS[i], IN) for i in range(3)])
    for ft in A0:
        L = np.array([lawsig(10 ** x, ft) for x in G]); X = []
        for N in NG:
            t = []
            for i in range(3): q = s[i]; x = np.clip((q["l"] + np.log10(N) - G[0]) / .1, 0, len(G) - 1.001); j = x.astype(int); z = (x - j)[:, None]; T = (q["w"][:, None] * ((1 - z) * L[j] + z * L[j + 1])).sum(0) / q["w"].sum() + q["mean"][2]; t.append(amp(T, e[i], TS[i], IN))
            X.append((a - t) @ np.linalg.solve(C, a - t))
        k = int(np.argmin(X)); P(f"   the law [{ft}] on {NG[k]:.2f} star masses per listed one (1.15 to 2): chi-square {X[k]:.1f} for 3")
def umbox():
    """UniverseMachine (z 0.19) in the shape of a Simba box; halos above 1e11 Msun/h"""
    p = os.path.join(CACHE, "um.npz")
    if not os.path.exists(p):
        DT = np.dtype([('id', 'i8'), ('descid', 'i8'), ('upid', 'i8'), ('flags', 'i4'), ('updist', 'f4'), ('pos', 'f4', 6), ('vmp', 'f4'), ('lvmp', 'f4'), ('mp', 'f4'), ('m', 'f4'), ('v', 'f4'), ('r', 'f4'), ('x', 'f4', 6), ('icl', 'f4'), ('sfr', 'f4'), ('obs_sm', 'f4'), ('obs_sfr', 'f4'), ('obs_uv', 'f4'), ('empty', 'f4')]); F = np.memmap(os.path.join(EXT, "universemachine_dr1_bolshoip", "sfr_catalog_0.842842.bin"), DT, "r"); G = []
        for a in range(0, len(F), 1000000): x = np.array(F[a:a + 1000000]); G.append(x[((x["flags"] & 16) == 0) & ((x["obs_sm"] > 8e9) | ((x["upid"] == -1) & (x["m"] > 1e11)))])
        G = np.concatenate(G); h = G["upid"] == -1; ix = dict(zip(G["id"][h].tolist(), range(h.sum()))); g = G["obs_sm"] > 8e9; own = G["id"][g]; up = G["upid"][g]; par = np.array([ix.get(o if u == -1 else u, -1) for o, u in zip(own.tolist(), up.tolist())]); k = par >= 0
        np.savez(p, gx=G["pos"][g][k][:, :3].astype(float), gv=G["pos"][g][k][:, 3:].astype(float), ms=G["obs_sm"][g][k].astype(float), cen=(up == -1)[k], par=par[k], hx=G["pos"][h][:, :3].astype(float), m=G["m"][h] / .7, rv=G["r"][h] * .842842 / .7, v=G["v"][h].astype(float))
    b = Box(); D = np.load(p); [setattr(b, k, D[k]) for k in D.files]; b.L, b.a = 250., .842842; b.E2 = .307 / b.a ** 3 + .693; b.vh = 100 * b.E2 ** .5 * b.a; b.kp = 1e3 * b.a / .7; b.lm = np.log10(b.ms); b.M = b.m[:, None].astype(float); b.c0 = np.full(len(b.m), -1); k = np.flatnonzero(b.cen); b.c0[b.par[k]] = k; H = halo(); f = np.array([np.sqrt((np.exp(L - np.log(H.x3))).max() / (m / c)) for L, m, c in zip([np.where(H.x3 <= c, q, -99) for q, c in zip(H.lm3, H.cv)], H.mcv, H.cv)]); r = np.clip(b.v / np.sqrt(GK * b.m / b.rv), 1.001, 3); u = H.cv > 2.2; cv = np.clip(np.exp(np.interp(r, f[u], np.log(H.cv[u]))), 2.3, 55); ms = np.zeros(len(b.m)); q = b.c0 >= 0; ms[q] = b.ms[b.c0[q]]; return b, [np.maximum(b.m - ms, .5 * b.m).astype(float), b.rv / cv, cv]
if __name__ == "__main__":
    mode = sys.argv[1]; H = halo(); S = sky(); J = {}; Y, e, A, E = data()
    if mode != "um":
        b = simba(); D = dress(b, H); typical(b, D); as_is = lambda i: b.lm; vol = (100 / .7) ** 3
    if mode == "count":
        P("log star mass classes 10.6 to 10.9, 10.9 to 11.2, 11.2 to 11.7; 60 to 300 kpc; signals in Msun/pc^2, rings to 1 Mpc shown"); P("   measured, both skies"); [P("      " + " ".join(f"{x:.1f}+-{y:.1f}" for x, y in zip(Y[i], e[i]))) for i in range(3)]
        for nm, f in (("S", as_is), ("N", lambda i: match(b, S, i, vol))):
            P(f"reading {nm}"); s = sample(b, H, D, f, S); about(b, D, s); g = grade(s, Y, e, A, E); J[nm] = line(nm, g); law(s, Y, e, g[1], g[3], np.array([q["mean"].sum(0) for q in s]))
            if nm == "S": TU = np.mean([[json.load(open(os.path.join(W7, f"wfi7_{z}_real.json")))["rings"][f"{i}all"]["T"] for i in range(3)] for z in ("kids", "new")], 0); P("   the same in WFI7's units (it gives 8.3 and 8.5 for joined skies):"); law(s, Y, e, E, np.diag(E ** 2 + .05 ** 2) + .04 ** 2, TU); P("   Simba's signal over UniverseMachine's of WFI7's file, by class: " + " ".join(f"{amp(s[i]['mean'].sum(0), e[i], TU[i], IN):.3f}" for i in range(3)))
        ss = b.sfr / b.ms; red = ss < 1e-11
        for hh, c, u in (("hr", "red", red), ("hb", "blue", ~red)):
            y, q, _, _ = data(col=c); s = sample(b, H, D, as_is, S, hist=hh, pick=u); T = [x["mean"].sum(0) for x in s]; P(f"   beside the word, S, {c} alone (Simba: star formation {'below' if c == 'red' else 'above'} 1e-11 per year): a_c " + " ".join(f"{amp(y[i], q[i], T[i], IN):.2f}+-{(((T[i] / q[i])[IN]) ** 2).sum() ** -.5:.2f}" for i in range(3)) + "; galaxies " + " ".join(str(len(np.unique(x["k"]))) for x in s))
    if mode == "rows":
        s = sample(b, H, D, as_is, S); J["S"] = line("S", grade(s, Y, e, A, E))
        for r, k in (("r1 KiDS alone", "kids"), ("r2 DECADE alone", "new")): J[r] = line(r, grade(s, *data((k,))))
        J["r3"] = line("r3 no ring inside 95 kpc", grade(s, *data(row="without 60 to 95 kpc"), rg=slice(2, 7))); J["r8"] = line("r8 all rings to 1 Mpc", grade(s, *data(row="all rings to 1 Mpc"), rg=slice(0, 11)))
        rs0 = b.r[:, 0]; m2 = np.maximum(b.M[:, 0], 1e9); z = .192; bb = -.101 + .026 * z; aa = .520 + .385 * np.exp(-.617 * z ** 1.21); c2 = 10 ** (aa + bb * np.log10(m2 * .7 / 1e12)); hs = b.c0 >= 0; star = np.zeros(len(m2)); star[hs] = b.ms[b.c0[hs]]; r_ = np.where(b.good, rs0, np.nan) / c2; cv = np.exp(np.interp(np.log(c2), np.log(H.c200), np.log(H.cv))); M4 = np.maximum(b.M[:, 0] - star, .1 * b.M[:, 0]) / H.m3(np.where(np.isfinite(r_), rs0 / r_, 5.), cv); D4 = [np.where(b.good, x, y) for x, y in zip((M4, r_, cv), D)]; J["r4"] = line("r4 published concentration", grade(sample(b, H, D4, as_is, S), Y, e, A, E))
        M5 = np.maximum(b.tot - star, .1 * b.tot); D5 = [np.where(b.good, M5, D[0]), np.where(b.good, rvir(b, M5) / D[2], D[1]), D[2]]; J["r5"] = line("r5 all bound matter as halo mass", grade(sample(b, H, D5, as_is, S), Y, e, A, E))
        l0 = b.lm.copy()
        for r, f in (("r7 star masses blurred by 0.1 dex", .1 * np.random.default_rng(3).standard_normal(len(l0))), ("r9 star masses +0.1", .1), ("r10 star masses -0.1", -.1)): J[r[:3].strip()] = line(r, grade(sample(b, H, D, lambda i: l0 + f, S), Y, e, A, E))
        P("not counted, sizes of this program's own choices:")
        for r, kw in (("lone satellites without a halo of their own", dict(sub=0.)), ("with the whole one", dict(sub=1.)), ("other random draws", dict(seed=6)), ("no other halos", dict(near=False))): line("   " + r, grade(sample(b, H, D, as_is, S, **kw), Y, e, A, E))
        q = .7 / .68; line("   halo masses and lengths left at Simba's own H0", grade(sample(b, H, [D[0] * q, D[1] * q, D[2]], as_is, S), Y, e, A, E))
    if mode == "mutate":
        s = sample(b, H, D, as_is, S, near=False); t0 = np.array([q["mean"][0][IN].mean() for q in s]); g = np.random.default_rng(1); R = []
        for n in range(20): o = shuffled(b, D, g); R.append([q["mean"][0][IN].mean() for q in ([dict(mean=np.array([(q["w"][:, None] * ringmean(H.light(*[x[b.par[q["k"]]] for x in o])) * (b.c0[b.par[q["k"]]] == q["k"])[:, None]).sum(0) / q["w"].sum()])) for q in s])])
        R = np.array(R); r = R / R[:, :1]; P(f"dark signal, mean of seven rings, by class: true {t0[0]:.1f} {t0[1]:.1f} {t0[2]:.1f} (over the light class {t0[1] / t0[0]:.2f} {t0[2] / t0[0]:.2f}); halos shuffled {' '.join('%.1f' % x for x in R.mean(0))} (over light {np.median(r[:, 1]):.2f} {np.median(r[:, 2]):.2f}, spread {r[:, 1].std():.2f} {r[:, 2].std():.2f})"); gone = np.median(r[:, 2]) < 1.3 and t0[2] / t0[0] > 2; P("MUTATE: the rise is " + ("gone, as it must be" if gone else "STILL THERE")); open(os.path.join(HERE, "s2_mutate.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if gone else 0)
    if mode == "um":
        b, D = umbox(); typical(b, D); vol = (250 / .7) ** 3; TU = np.mean([[json.load(open(os.path.join(W7, f"wfi7_{z}_real.json")))["rings"][f"{i}all"]["T"] for i in range(3)] for z in ("kids", "new")], 0); sc = [match(b, S, i, vol) for i in range(3)]; T = {}
        for iso in (.15, .5): s = sample(b, H, D, lambda i: sc[i], S, iso=iso); T[iso] = np.array([q["mean"].sum(0) for q in s]); about(b, D, s); J[str(iso)] = T[iso].tolist()
        for i in range(3): P(f"   class {i}: this program over WFI7's file, seven rings " + " ".join(f"{x:.3f}" for x in T[.15][i][IN] / TU[i][IN]) + f"; as one factor {amp(T[.15][i], e[i], TU[i], IN):.3f}")
        P("   a_c of UniverseMachine through this program: " + " ".join(f"{amp(Y[i], e[i], T[.15][i], IN):.3f}" for i in range(3)))
        b2 = simba(); D2 = dress(b2, H); typical(b2, D2); s = sample(b2, H, D2, lambda i: b2.lm, S, iso=.5); _, _, As, Es = data(row="lone by 0.5 dex"); TT = np.array([q["mean"].sum(0) for q in s]); y6 = np.array([As[i] * TU[i] * T[.5][i] / T[.15][i] for i in range(3)]); P("r6: WFI7 lists only a_c for lenses lone by 0.5 dex; turned back into a signal with UniverseMachine's own change from 0.15 to 0.5 dex in this program"); J["r6"] = line("r6 lone by 0.5 dex", grade(s, y6, e, As, Es))
    open(os.path.join(HERE, f"s2_{mode}.out"), "w").write("\n".join(OUT) + "\n"); json.dump(J, open(os.path.join(HERE, f"s2_{mode}.json"), "w"), indent=1)
