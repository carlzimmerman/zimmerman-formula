"""AFTER the reading; none of this gives a word. How fair is the yardstick? (a) the simulated lone galaxies' own halos, nothing free; (b) ORDINARY with halo mass scattered 0.3 dex at fixed star mass, and ONE with the same scatter in X; (c) ORDINARY not cut at the virial radius; (d) single bins, red and blue, old and fresh sky."""
import b_company as B, b_fit as F, b_tables as T; from b_halo import *
def pr(*a): print(*a, flush=True)
S2 = F.sums("2"); r = F.row("main", S2, None); Y, C, _ = F.signal(r["O"], r["R"], F.ALL); wl = ("2m", r["O"][:, 2].sum(1)); use = np.arange(11); hf = (120 - 13) / 119; v_ = F.v_
if sys.argv[1] == "sim":
    com, e, mh, t = B.main(seed=7); g = np.arange(9, 15.6, .1); KV = float(F.CO["KV"]); tab = np.array([rings(*nfw(10 ** m, KV * 10 ** (m / 3), 9 * 10 ** (-.1 * (m - 12))), 10 ** m, ED) for m in g]); sp = F.CubicSpline(g, tab); star = rings(np.array([.01, .02]), np.ones(2), 1., ED); own = sp(np.log10(t["MH"].astype(float))) + 10 ** t["L"][:, None] * star; MB = np.arange(10.3, 11.501, .05); tot = 0
    np.savez(os.path.join(W, "sim_own.npz"), own=own, L=t["L"], B=t["B"], MH=t["MH"], SAT=t["SAT"], T=t["T"])
    for b in range(4):
        k = t["B"] == b; ix = np.clip(((t["L"][k] - 10.3) / .05).astype(int), 0, 23); s = np.histogram(t["L"][k], MB)[0]; d = np.histogram(Z_ := F.Z["lm"], MB, weights=wl[1])[0]; w = np.divide(d, s, out=np.zeros(24), where=s > 0)[ix]; w /= w.sum(); m = w @ (own[k] + t["T"][k]); V = np.linalg.inv(C[b][:11, :11]) * hf; y = Y[b][:11]; q = lambda a: (y - a * m[:11]) @ V @ (y - a * m[:11]); al = (y @ V @ m[:11]) / (m[:11] @ V @ m[:11]); tot += q(1)
        pr(f"(a) bin {b}: simulated {v_(m)}; chi-square {q(1):.1f} for 11, nothing free; best factor {al:.2f} +- {(m[:11] @ V @ m[:11]) ** -.5:.2f} (chi-square {q(al):.1f}); mean halo over geometric mean {w @ t['MH'][k] / np.exp(w @ np.log(t['MH'][k])):.2f}; scatter of log M_h {np.sqrt(w @ (np.log10(t['MH'][k]) - w @ np.log10(t['MH'][k])) ** 2):.2f}")
    pr(f"(a) all bins: {tot:.1f} for 44, nothing free")
if sys.argv[1] == "rows":
    def smear(M, XF, s): lx = np.log10(XF); K = np.exp(-.5 * ((lx[:, None] - lx) / s) ** 2); K /= K.sum(1, keepdims=True); return np.einsum("xy,bnyr->bnxr", K, M)
    # ORDINARY not cut: the profile runs on to 3 virial radii
    KV = float(F.CO["KV"]); t = np.load(os.path.join(W, "tab_ORD.npz")); TT = np.zeros_like(t["T"]); g_ = lambda x: np.log1p(x) - x / (1 + x)
    for i, l in enumerate(T.LM):
        for j, X in enumerate(T.XO): M = X * 10 ** l; R = KV * M ** (1 / 3.); c = 9 * (M / 1e12) ** -.1; rr = np.exp(np.linspace(np.log(R * 1e-4), np.log(3 * R), 800)); TT[i, j] = rings(rr, g_(rr / R * c) / g_(c), M, ED) + rings(np.array([.01, .02]), np.ones(2), 10 ** l, ED)
    np.savez(os.path.join(W, "tab_ORDX_x_0.npz"), T=TT, XG=T.XO, LM=T.LM)
    ft = lambda M, XF, Y=Y, C=C, **k: F.fit(Y, C, M, XF, r["com"], use, **k)
    MO, XO = F.models("ORD", None, None, F.ALL, .15, wl); o = {"ORDINARY as frozen": ft(MO, XO), "ORDINARY, halo mass scattered 0.3 dex": ft(smear(MO, XO, .3), XO), "ORDINARY run on to 3 virial radii": ft(*F.models("ORDX", "x", 0, F.ALL, .15, wl)), "both": ft(smear(F.models("ORDX", "x", 0, F.ALL, .15, wl)[0], XO, .3), XO)}
    for k, v in o.items(): pr(f"(b,c) {k}: chi-square {v['chi']:.1f} (bins {v_(v['each'])}), N {v_(v['N'], 2)}, X {v_(v['X'])}")
    for foot in A0:
        for m in F.GRID: M, XF = F.models("ONE", foot, m, F.ALL, .15, wl); a, b = ft(M, XF), ft(smear(M, XF, .3), XF); pr(f"(b) {foot} ONE {m:g}: as frozen {a['chi']:.1f}, X scattered 0.3 dex {b['chi']:.1f} (bins {v_(b['each'])}, N {v_(b['N'], 2)}, X {v_(b['X'])})")
    for nm, s in (("red", F.Z["red"]), ("blue", ~F.Z["red"]), ("old sky", ~F.Z["fresh"]), ("fresh sky", F.Z["fresh"])):
        y, c, _ = F.signal(r["O"], r["R"], s); w = (nm, wl[1])
        for foot in A0: pr(f"(d) {nm}, {foot}: ORDINARY {ft(*F.models('ORD', None, None, s, .15, w), y, c)['chi']:.1f}; " + "; ".join(f"ONE {m:g} {ft(*F.models('ONE', foot, m, s, .15, w), y, c)['chi']:.1f}" for m in F.GRID))
    for foot in A0:
        for m in F.GRID: M, XF = F.models("ONE", foot, m, F.ALL, .15, wl); v = ft(M, XF, Nlim=(1, 1.5)); q = ft(M[:, :, [int(np.argmin(abs(XF - 59.5)))]], np.array([59.5])); pr(f"(d) {foot} ONE {m:g}: N held to 1 to 1.5 {v['chi']:.1f}; X held at 59.5 {q['chi']:.1f}")
