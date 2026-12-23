"""TNG1: how fast do pair-like satellites move in TNG300, against UniverseMachine (UM) with its lost galaxies' speeds raised by t and their number cut to q(d)? FROZEN_CRITERIA.md. LHL1's measuring functions are imported unchanged.
  python3 -W ignore -B tng1_core.py checks   known answers; no speed of TNG or EAGLE is touched
  python3 -W ignore -B tng1_core.py real     the reading (once)
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); A_ = sys.argv[1:]; sys.argv = ["x", "none"]; sys.path.insert(0, UP + "/LHL1_lost_halos_in_the_pairs"); import lhl1_simba as Z; sys.argv = ["x"] + A_
import numpy as np; from concurrent.futures import ProcessPoolExecutor
EXT, XB, TG, G, m_, f2 = Z.EXT, Z.XB, Z.TG, Z.G, Z.m_, Z.f2; HM = (12.7, 13.2); LG = []; BAD = []; NB = 4; VU = (Z.UBOX / Z.UH) ** 3; SIMS = {"TNG300-1_84": (205000., .6774, .3089, 1 / 1.1973), "TNG300-1_99": (205000., .6774, .3089, 1.), "TNG300-1_78": (205000., .6774, .3089, 1 / 1.2977), "TNG100-1_84": (75000., .6774, .3089, 1 / 1.1973), "TNG100-1_99": (75000., .6774, .3089, 1.), "RefL0100N1504_26": (67770., .6777, .307, 1 / 1.1827)}
P = lambda s="": (print(s, flush=True), LG.append(s))
def ck(ok, s): P(("PASS " if ok else "FAIL ") + s); BAD.append(0 if ok else 1)
def kind(T, c):
    k = (T["d"] > 40) & (T["x"] >= XB[0]) & (T["x"] < XB[-1])
    if c == "P": return k & (T["ls"] >= 10.6) & (np.abs(T["ls"] - T["lh"]) <= .5)
    if c == "F": return k & (T["ls"] >= 9.95) & (T["ls"] < 10.6) & (T["lh"] >= 10.6) & (T["lh"] < 11.7)
    return k
def gas(name, star="in"):
    """satellites of a gas simulation in LHL1's form, dark: dark mass over the median of centres of equal star mass"""
    L, h, om, a = SIMS[name]; d = np.load(f"{EXT}/tng1/{name}.npy"); eg = name.startswith("Ref"); g = lambda n: d[n].astype(float)
    if eg: ms = g("Subhalo_MassType_Star") * 1e10 / h; gr = d["Subhalo_GroupNumber"]; cen = d["Subhalo_SubGroupNumber"] == 0; pn, vn, dm = "Subhalo_CentreOfPotential_", "Subhalo_Velocity_", g("Subhalo_MassType_DM"); c = np.full(gr.max() + 1, -1); c[gr[cen]] = np.flatnonzero(cen); hh = c[gr]; M2, M5, R2, R5 = (g("FoF_Group_" + q) for q in ("M_Crit200", "M_Crit500", "R_Crit200", "R_Crit500"))
    else:
        d = d[d["Subhalo_Flag"]]; ms = g("Subhalo_MassInRadType_stars" if star == "in" else "Subhalo_MassType_stars") * 1e10 / h; i_ = d["Subhalo_id"]; cen = i_ == d["Group_FirstSub"]; s = np.argsort(i_); w = np.clip(np.searchsorted(i_[s], d["Group_FirstSub"]), 0, len(s) - 1); hh = np.where(i_[s[w]] == d["Group_FirstSub"], s[w], -1); pn, vn, dm = "Subhalo_Pos_", "Subhalo_Vel_", g("Subhalo_MassType_dm"); M2, M5, R2, R5 = (g("Group_" + q) for q in ("M_Crit200", "M_Crit500", "R_Crit200", "R_Crit500"))
    V = (L / 1e3 / h) ** 3; al = np.load(EXT + "/lhl1/um_cen.npz")["all_"]; o = np.argsort(-ms); lm = np.zeros(len(ms)); lm[o] = np.interp(np.arange(1, len(ms) + 1) * VU / V, np.arange(1, len(al) + 1), al, right=0.); ok = ~cen & (hh >= 0) & (lm >= 9.95) & (lm[hh] >= 10.6) & (M2 > 0) & (M5 > 0); i = np.flatnonzero(ok); j = hh[i]
    X = np.stack([g(pn + c) for c in "xyz"], 1); W = np.stack([g(vn + c) for c in "xyz"], 1); D = X[i] - X[j]; D -= L * np.round(D / L); D *= a / h; r = np.sqrt((D ** 2).sum(1)); H = 100 * h * math.sqrt(om / a ** 3 + 1 - om) / 1e3; v = W[i] - W[j] + H * D; M2, M5 = M2[i] * 1e10 / h, M5[i] * 1e10 / h; R, R5 = R2[i] * a / h, R5[i] * a / h; st = np.minimum(ms[j], .5 * M5)
    c = Z.inv(lambda c: m_(c * R5 / R) / m_(c), np.clip((M5 - st) / (M2 - st), .3, .95), .5, 60.); Vc2 = G * (st + (M2 - st) * m_(c * r / R) / m_(c)) / r; q = np.round((lm - 9.9) / .1).astype(int); k = cen & (lm > 9.85); med = np.array([np.median(dm[k & (q == b)]) if (k & (q == b)).sum() > 4 else np.nan for b in range(30)]); z = np.flatnonzero(~np.isnan(med)); med = np.interp(np.arange(30), z, med[z]); vv = (v ** 2).sum(1) / 3
    return dict(P=(X[i] % L) / L * 3, d=r, x=r / R, u2=vv / Vc2, vv=vv / (G * M2 / R), ls=lm[i], lh=lm[j], lM=np.log10(M2), dark=dm[i] / med[np.clip(q[i], 0, 29)], host=j), int((cen & (lm >= 10.6)).sum()), V
rooms = Z.rooms; se = lambda j: math.sqrt(26 / 27 * ((np.asarray(j) - np.mean(j)) ** 2).sum())
def fit(y, m, e, use, sk): w = 1 / e[use] ** 2; d = y[use, None] - m[use]; K = (w[:, None] * d).sum(0) / (w.sum() + 1 / sk ** 2); c = (w[:, None] * (d - K) ** 2).sum(0) + (K / sk) ** 2; j = int(np.argmin(c)); return float(TG[j]), float(K[j]), float(c[j])
def dat(S, k, w=None, add=None):
    y, n = Z.data(S, k, w)
    if add is not None: u, miss = add; y = .5 * np.log((n * np.exp(2 * y) + miss * n.sum() * u) / (n + miss * n.sum()))
    return y, n
def solve(S, U, c, q="main", use=slice(None), key=None, sk=.05, uw=None, add=None):
    if key: S, U = dict(S, u2=S[key]), dict(U, u2=U[key])
    ks, ku = kind(S, c), kind(U, c); uw = np.ones(len(U["d"])) if uw is None else uw; y, n = dat(S, ks, None, add); e = Z.berr(S, ks); m = Z.model(U, ku, q, uw); t, K, x2 = fit(y, m, e, use, sk); rm, ru = rooms(S["P"]), rooms(U["P"], 3, Z.UBOX); a = se([fit(dat(S, ks, (rm != r).astype(float), add)[0], m, e, use, sk)[0] for r in range(27)]); b = se([fit(y, Z.model(U, ku, q, uw * (ru != r)), e, use, sk)[0] for r in range(27)]); return dict(t=t, err=max(math.hypot(a, b), .05), eS=a, eU=b, K=K, chi2=x2, y=y.tolist(), e=e.tolist(), n=n.tolist(), m=m)
hc = lambda T: np.searchsorted(HM, T["lM"], "right")
def stripped(S, U, c="P", q="main"):
    """the TNG satellites with the least dark mass, as many in each bin and host class as UM has lost ones there"""
    ks, ku = kind(S, c), kind(U, c); wl = np.where(U["orp"], Z.QS[q](U["d"]), 1.); out = np.zeros(len(S["d"]), bool); bs, bu = np.digitize(S["x"], XB) - 1, np.digitize(U["x"], XB) - 1
    for b in range(4):
        for h in range(3): i = np.flatnonzero(ks & (bs == b) & (hc(S) == h)); k = ku & (bu == b) & (hc(U) == h); f = wl[k & U["orp"]].sum() / max(wl[k].sum(), 1e-9); out[i[np.argsort(S["dark"][i])[:int(round(f * len(i)))]]] = True
    return out
def direct(S, U, c="P", q="main", key="u2"):
    lost = stripped(S, U, c, q); ks, ku = kind(S, c), kind(U, c); b, bu = np.digitize(S["x"], XB) - 1, np.digitize(U["x"], XB) - 1; wl = np.where(U["orp"], Z.QS[q](U["d"]), 1.); f = Z.fac(U); mean = lambda T, k, b_, w: np.bincount(b_[k], w[k] * T[key][k], NB) / np.bincount(b_[k], w[k], NB)
    def y(w): return .5 * np.log(mean(S, ks & lost, b, w) / mean(S, ks & ~lost, b, w))
    def mod(w): o = U["orp"]; w = w * wl; n = np.bincount(bu[ku & o], w[ku & o], NB); q3 = np.stack([np.bincount(bu[ku & o], (w * U[key] * f ** j)[ku & o], NB) / n for j in range(3)], 1) @ np.stack([np.ones(len(TG)), 2 * TG, TG ** 2]); return .5 * np.log(q3 / mean(U, ku & ~o, bu, w)[:, None])
    one = np.ones(len(S["d"])); rm = rooms(S["P"]); Y = y(one); J = np.array([y((rm != r) * one) for r in range(27)]); e = np.array([se(J[:, i]) for i in range(4)]); M = mod(np.ones(len(U["d"]))); g = lambda a, m: float(TG[int(np.argmin((((a[:, None] - m) / e[:, None]) ** 2).sum(0)))]); t = g(Y, M); ru = rooms(U["P"], 3, Z.UBOX); er = math.hypot(se([g(j, M) for j in J]), se([g(Y, mod((ru != r).astype(float))) for r in range(27)])); s2 = mean(S, ks & lost, b, one)
    return dict(t=t, err=max(er, .05), ratio=np.exp(Y).tolist(), e=e.tolist(), um0=np.exp(M[:, 50]).tolist(), um1=np.exp(M[:, 150]).tolist(), chi2=float((((Y[:, None] - M) / e[:, None]) ** 2).sum(0).min()), s_lost=np.sqrt(s2).tolist(), s_others=np.sqrt(mean(S, ks & ~lost, b, one)).tolist(), n=np.bincount(b[ks & lost], minlength=4).tolist(), u2=s2)
def missing(S, U, nh, nu, q="main"):
    """what TNG lacks per centre against UM's number, as a share of TNG's own class by bin"""
    ks, ku = kind(S, "P"), kind(U, "P"); n = np.bincount(np.digitize(S["x"][ks], XB) - 1, minlength=4); w = np.where(U["orp"], Z.QS[q](U["d"]), 1.); u = np.bincount(np.digitize(U["x"][ku], XB) - 1, w[ku], 4) / nu * nh; return np.maximum(u - n, 0) / n.sum()
def hostw(S, U):
    """weights that give UM's hosts of class P TNG's host masses, 0.2 dex"""
    ks, ku = kind(S, "P"), kind(U, "P"); b = lambda T: np.clip(((T["lM"] - 11.5) / .2).astype(int), 0, 19); w = np.where(U["orp"], Z.QS["main"](U["d"]), 1.); a, c = np.bincount(b(S)[ks], minlength=20) / ks.sum(), np.bincount(b(U)[ku], w[ku], 20) / w[ku].sum(); return np.divide(a, c, out=np.zeros(20), where=c > 0)[b(U)]
def plant(a):
    """rooms of TNG300's size cut from UM, lost ones thinned by q and moved at t; swap: speeds dealt out anew over the bins"""
    tt, swap = a; U = Z.um(); L = 205000 / .6774 / 1e3 * Z.UH; o = np.linspace(0, Z.UBOX, 4)[:3]; rng = np.random.default_rng(1); kp = ~U["orp"] | (rng.random(len(U["d"])) < Z.QS["main"](U["d"])); u2 = U["u2"] * np.where(U["orp"], (1 + tt * Z.fac(U)) ** 2, 1.); M = {c: Z.model(U, kind(U, c), "main") for c in "PAF"}; R = {c: [] for c in "PAF"}
    for i in range(27):
        q = np.array([o[i % 3], o[i // 3 % 3], o[i // 9]]); X = (U["P"] - q) % Z.UBOX; k = kp & (X < L).all(1); S = dict(P=X[k] / L * 3, d=U["d"][k], x=U["x"][k], u2=u2[k], ls=U["ls"][k], lh=U["lh"][k])
        for c in R:
            ks = kind(S, c); T = dict(S)
            if swap: v = T["u2"].copy(); j = np.flatnonzero(ks); v[j] = v[rng.permutation(j)]; T["u2"] = v
            R[c].append(fit(dat(T, ks)[0], M[c], Z.berr(T, ks), slice(None), .05)[0])
    return {c: (float(np.mean(v)), float(np.std(v, ddof=1))) for c, v in R.items()}
def line(n, r): P(f"{n:46s} t {r['t']:5.2f} +- {r['err']:.2f} (rooms {r['eS']:.2f}, UM {r['eU']:.2f}); common factor {math.exp(r['K']):.3f}; chi-square {r['chi2']:.1f}; numbers {[int(x) for x in r['n']]}")
def job(a):
    """one reading: (name of the simulation file, class, options)"""
    nm, c, kw = a; U = Z.um(); S, nh, V = gas(nm, kw.pop("star", "in")); nu = len(np.load(EXT + "/lhl1/um_cen.npz")["lm"])
    if kw.pop("hosts", 0): kw["uw"] = hostw(S, U)
    if kw.pop("back", 0): kw["add"] = (direct(S, U)["u2"], missing(S, U, nh, nu))
    r = solve(S, U, c, **kw); r["m"] = r["m"].tolist(); return r
if __name__ == "__main__":
    md = sys.argv[1]; U = Z.um(); out = {}; EX = ProcessPoolExecutor(4)
    if md == "checks":
        S, nh, V = Z.simba(); a, b = [solve(S, U, c) for c in "PA"]; line("Simba, class P, by this program", a); line("Simba, class A", b); ck(abs(a["t"] - 1.56) < .02 and abs(b["t"] - .65) < .02, "(a) LHL1's 1.56 and 0.65 come back")
        r6, r0, r1, rs = EX.map(plant, [(.6, 0), (0., 0), (1., 0), (1., 1)]); [P(f"planted {t}: " + ", ".join(f"class {c} {v[0]:.3f} (scatter of 27 overlapping rooms {v[1]:.3f})" for c, v in r.items())) for t, r in ((.6, r6), (0., r0), (1., r1))]; ck(all(abs(r6[c][0] - .6) < .1 for c in r6), "(b) planted 0.6 comes back within 0.10 in every class"); ck(all(abs(rs[c][0] - 1) > .25 for c in "PA"), "(c) sabotage, speeds dealt out anew over the bins: planted 1 reads " + ", ".join(f"{c} {v[0]:.2f}" for c, v in rs.items())); out = dict(p6=r6, p0=r0, p1=r1, swap=rs)
    if md == "real":
        N = "TNG300-1_84"; ROWS = {"P": (N, "P", {}), "all lost galaxies kept": (N, "P", dict(q="one")), "half of the main number": (N, "P", dict(q="half")), "missing ones put back, slow": (N, "P", dict(back=1)), "over the halo's own speed": (N, "P", dict(key="vv")), "without the nearest bin": (N, "P", dict(use=slice(1, None))), "total star mass": (N, "P", dict(star="all")), "UM's hosts at TNG's masses": (N, "P", dict(hosts=1)), "common factor free to 15 per cent": (N, "P", dict(sk=.15)), "TNG300 at z = 0": ("TNG300-1_99", "P", {}), "A": (N, "A", {}), "F": (N, "F", {}), "beside: TNG300 at z = 0.3": ("TNG300-1_78", "P", {}), "beside: P in TNG100": ("TNG100-1_84", "P", {}), "beside: P in EAGLE": ("RefL0100N1504_26", "P", {}), "A in TNG100": ("TNG100-1_84", "A", {}), "A in EAGLE": ("RefL0100N1504_26", "A", {}), "A in TNG300 at z = 0": ("TNG300-1_99", "A", {}), "F in TNG100": ("TNG100-1_84", "F", {}), "F in TNG300 at z = 0": ("TNG300-1_99", "F", {})}
        R = dict(zip(ROWS, EX.map(job, ROWS.values()))); [line(n, r) for n, r in R.items()]; S, nh, V = gas(N); m = R["P"]; M = np.array(m["m"]); j = [50, 150, int(np.argmin(np.abs(TG - m["t"])))]; P("\nclass P, s by bin: TNG300 " + f2(np.exp(m["y"])) + " +- " + f2(np.exp(m["y"]) * np.array(m["e"])) + "; UM at t 0, 1, best: " + " | ".join(f2(np.exp(M[:, i])) for i in j)); ku = kind(U, "P"); P("   UM's own satellites that still have a halo: " + f2(np.exp(Z.data(U, ku & ~U["orp"])[0])) + "; its lost ones " + f2(np.exp(Z.data(U, ku & U["orp"])[0])))
        for c in "AF": r = R[c]; M_ = np.array(r["m"]); P(f"class {c}: TNG300 " + f2(np.exp(r["y"])) + " +- " + f2(np.exp(r["y"]) * np.array(r["e"])) + "; UM at t 0, 1: " + " | ".join(f2(np.exp(M_[:, i])) for i in (50, 150)))
        D = {}
        for nm, S_, c in (("P", S, "P"), ("P at z = 0", gas("TNG300-1_99")[0], "P"), ("A", S, "A"), ("F", S, "F")): r = direct(S_, U, c); r.pop("u2"); D[nm] = r; P(f"\nstripped ones, class {nm}: t_d {r['t']:.2f} +- {r['err']:.2f}, chi-square {r['chi2']:.1f}; numbers {r['n']}; s of the stripped " + f2(r["s_lost"]) + ", of the others " + f2(r["s_others"]) + "; ratio " + f2(r["ratio"]) + " +- " + f2(np.array(r["ratio"]) * r["e"]) + "; UM's lost over others at t 0 " + f2(r["um0"]) + ", at t 1 " + f2(r["um1"]))
        d = m["y"][3] - M[3, j[2]]; e3 = m["e"][3]; P(); ck(abs(d) < max(.07, 3 * e3), f"(d) outer bin, TNG300 over UM {math.exp(d):.3f} +- {e3:.3f}"); a, b = R["A"], R["A in TNG100"]; z = (b["t"] - a["t"]) / math.hypot(a["err"], b["err"]); res = abs(z) <= 2; ck(res, f"(e) class A, TNG100 {b['t']:.2f} +- {b['err']:.2f} against TNG300 {a['t']:.2f} +- {a['err']:.2f}: {z:+.1f} joint errors"); t, e = m["t"], m["err"]; n0, n1 = t / e, (t - 1) / e; w = "FAST" if n0 >= 3 and n1 > -3 else "BETWEEN" if n0 >= 3 else "SLOW" if n1 <= -3 else "CANNOT TELL"; w = "CANNOT TELL" if BAD[0] else w
        zF = (R["F"]["t"] + .11) / math.hypot(R["F"]["err"], .31); zH = (t - .49) / math.hypot(e, .28 if t > .49 else .23); zB = (t - .19) / math.hypot(e, .28 if t > .19 else .25); mark = max(zF, zH, zB) > 2; P(f"\nWORD A: {w}{'' if res else ' [RESOLUTION]'}{' [THE REAL SKY IS SLOWER]' if mark else ''}: t {t:.2f} +- {e:.2f}, n0 {n0:.1f}, n1 {n1:.1f}; faint ones less DESI's {zF:+.1f}, heavy ones less LHL2's {zH:+.1f}, blind {zB:+.1f} joint errors")
        [r.pop("m") for r in R.values()]; out = dict(rows=R, direct=D, A=w, mark=bool(mark), resolution=bool(res), z=[zF, zH, zB])
    P("TNG1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); P("ALL PASS" if not sum(BAD) else f"{sum(BAD)} FAIL"); json.dump(out, open(f"{HERE}/tng1_{md}.json", "w"), indent=0, default=float); open(f"{HERE}/tng1_{md}.out", "w").write("\n".join(LG) + "\n")
