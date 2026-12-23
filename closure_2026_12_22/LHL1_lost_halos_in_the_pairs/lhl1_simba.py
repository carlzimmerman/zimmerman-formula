"""LHL1 source S: how fast do satellites move in a simulation with gas and stars (Simba, no recipe for lost halos), against UniverseMachine with its lost galaxies' speeds raised by t and their number cut to q(d)? FROZEN_CRITERIA.md.
  python3 -W ignore -B lhl1_simba.py checks   planted truth in rooms of UM; numbers of satellites; nothing about Simba's speeds
  python3 -W ignore -B lhl1_simba.py real     t from Simba (once)
Simulation files are read only. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math; sys.dont_write_bytecode = True
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(v, "1")
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); REPO = os.path.dirname(UP); EXT = os.path.join(REPO, "_external_data"); os.makedirs(EXT + "/lhl1", exist_ok=True)
import numpy as np
G = 4.30091727e-6; XB = np.array([.08, .20, .35, .60, 1.]); NB = 4; TG = np.arange(-50, 201) / 100.; SK = .05; LG = []; BAD = []
UBOX, UA, UH, UOM = 250., .842842, .678, .307; HZ = 100 * UH * math.sqrt(UOM / UA ** 3 + 1 - UOM) / 1e3; K2 = 1e3 * UA / UH            # MGP1's units: km/s per physical kpc, physical kpc per box unit
RAT = np.array([[.73 / .46, .80 / .48, .74 / .63, .78 / 1.06, .93 / 1.22], [.84 / .49, .83 / .47, .74 / .54, .68 / .78, .69 / .92], [.91 / .49, .86 / .50, .74 / .49, .67 / .49, .62 / .66]])     # WFI15's table as OPR12 uses it
QD, QM = np.array([60., 100., 150., 250.]), np.array([.32, .55, .75, .92, 1.]); QS = {"main": lambda d: QM[np.searchsorted(QD, d, "right")], "one": lambda d: np.ones(len(d)), "half": lambda d: .5 * QM[np.searchsorted(QD, d, "right")]}
m_ = lambda x: np.log1p(x) - x / (1 + x); rhoc = lambda h, om, a: 3 * (h / 10) ** 2 * (om / a ** 3 + 1 - om) / (8 * math.pi * G)                        # Msun per physical kpc^3, h in units of 100
def P(s=""): print(s, flush=True); LG.append(s)
def ck(ok, s): P(("PASS " if ok else "FAIL ") + s); BAD.append(0 if ok else 1)
def inv(f, y, lo, hi, n=60):
    """root of a rising function, element by element"""
    lo, hi = np.full(len(y), lo), np.full(len(y), hi)
    for _ in range(n): c = np.sqrt(lo * hi); up = f(c) > y; hi = np.where(up, c, hi); lo = np.where(up, lo, c)
    return np.sqrt(lo * hi)
def um():
    """satellites of UM above log star mass 9.95 round centrals above 10.6: speed in one direction over the circular speed at their place, squared"""
    p = EXT + "/lhl1/um_sat.npz"
    if not os.path.exists(p):
        from scipy.spatial import cKDTree; z = np.load(EXT + "/ktp1/sc/simbase.npz"); g0 = {k: z[k] for k in z.files}
        DT = np.dtype([('id', 'i8'), ('descid', 'i8'), ('upid', 'i8'), ('flags', 'i4'), ('updist', 'f4'), ('pos', 'f4', 6), ('vmp', 'f4'), ('lvmp', 'f4'), ('mp', 'f4'), ('m', 'f4'), ('v', 'f4'), ('r', 'f4'), ('rank1', 'f4'), ('rank2', 'f4'), ('ra', 'f4'), ('rarank', 'f4'), ('A_UV', 'f4'), ('sm', 'f4'), ('icl', 'f4'), ('sfr', 'f4'), ('obs_sm', 'f4'), ('obs_sfr', 'f4'), ('obs_uv', 'f4'), ('empty', 'f4')])
        d = np.memmap(EXT + "/universemachine_dr1_bolshoip/sfr_catalog_0.842842.bin", DT, "r"); g = []
        for i in range(0, len(d), 2000000): x = d[i:i + 2000000]; g.append(np.array(x[(x["obs_sm"] > 10 ** 9.5) & ((x["flags"] & 16) == 0)]))
        g = np.concatenate(g); q, j = cKDTree(g["pos"][:, :3]).query(g0["P"], k=1); assert q.max() < 1e-6; g = g[j]; so = np.argsort(g["id"]); w = np.clip(np.searchsorted(g["id"][so], g["upid"]), 0, len(so) - 1); h = so[w]; ok = (g["upid"] != -1) & (g["id"][h] == g["upid"]) & g0["cen"][h] & (g0["lm"][h] >= 10.6)
        i = np.flatnonzero(ok); h = h[i]; D = g0["P"][i].astype(float) - g0["P"][h]; D -= UBOX * np.round(D / UBOX); r = np.sqrt((D ** 2).sum(1)) * K2; v = g0["V"][i].astype(float) - g0["V"][h] + HZ * K2 * D; M, Rv, Vm = g0["M"][h].astype(float), g0["Rv"][h].astype(float), g["v"][h].astype(float); Vv2 = G * M / Rv
        c = inv(lambda c: .21622 * c / m_(c), np.maximum(Vm ** 2 / Vv2, 1.0001), 2.17, 60.); rc = rhoc(UH, UOM, UA); f = lambda x: -(M * m_(c * x) / m_(c)) / (x * Rv) ** 3; R2 = inv(f, np.full(len(M), -200 * rc * 4 / 3 * math.pi), .1, 2.) * Rv; Vc2 = G * M * m_(c * r / Rv) / m_(c) / r
        np.savez(p + ".tmp.npz", P=g0["P"][i], d=r, x=r / R2, u2=(v ** 2).sum(1) / 3 / Vc2, orp=(g["flags"][i] & 8) > 0, ls=g0["lm"][i], lh=g0["lm"][h], lM=np.log10(M), xv=r / Rv, host=h, M2=M * m_(c * R2 / Rv) / m_(c), vv=(v ** 2).sum(1) / 3 / Vv2); os.replace(p + ".tmp.npz", p)
        hs = np.flatnonzero(g0["cen"] & (g0["lm"] >= 10.6)); np.savez(EXT + "/lhl1/um_cen.npz", P=g0["P"][hs], lm=g0["lm"][hs], all_=np.sort(g0["lm"])[::-1])
    z = np.load(p); return {k: z[k] for k in z.files}
def simba():
    """the same for Simba, star masses put on DESI's scale by equal number per volume"""
    import h5py; f = h5py.File(EXT + "/simba_m100n1024_s50_caesar/m100n1024_140.hdf5", "r"); g, hd, at = f["galaxy_data"], f["halo_data/dicts"], f["simulation_attributes"].attrs; a, bx = float(at["scale_factor"]), float(at["boxsize"]); H = 68 * float(at["E_z"]) / 1e3
    ms, pos, vel, p, cen = g["dicts/masses.stellar"][:], g["pos"][:], g["vel"][:], g["parent_halo_index"][:], g["central"][:].astype(bool); al = np.load(EXT + "/lhl1/um_cen.npz")["all_"]; o = np.argsort(-ms); lm = np.full(len(ms), 0.); k = (np.arange(1, len(ms) + 1)) * (UBOX / UH) ** 3 / (bx / 1e3) ** 3; lm[o] = np.interp(k, np.arange(1, len(al) + 1), al, right=0.)
    c = np.full(len(hd["masses.total"]), -1); q = np.flatnonzero(cen & (p >= 0)); c[p[q]] = q; h = np.where(p >= 0, c[np.maximum(p, 0)], -1); i = np.flatnonzero(~cen & (h >= 0) & (lm >= 9.95)); i = i[lm[h[i]] >= 10.6]; h = h[i]; D = pos[i] - pos[h]; D -= bx * np.round(D / bx); D *= a; r = np.sqrt((D ** 2).sum(1)); v = vel[i] - vel[h] + H * D; vq = lambda n: hd["virial_quantities." + n][:][p[h]]
    M2, M5, M25, R2, R25 = vq("m200c"), vq("m500c"), vq("m2500c"), vq("r200c") * a, vq("r2500c") * a; ok = (M2 > 0) & (M25 > 0); s = np.minimum(ms[h], .5 * M25); cc = inv(lambda c: m_(c * R25 / np.maximum(R2, 1e-9)) / m_(c), np.where(ok, (M25 - s) / np.maximum(M2 - s, 1.), .3), .5, 60.); Vc2 = G * (s + (M2 - s) * m_(cc * r / R2) / m_(cc)) / r; hs = np.flatnonzero(cen & (lm >= 10.6))
    return {k_: x[ok] for k_, x in dict(P=pos[i] / bx * 3, d=r, x=r / R2, u2=(v ** 2).sum(1) / 3 / Vc2, ls=lm[i], lh=lm[h], lM=np.log10(np.maximum(M2, 1.)), host=h, m5=M5, m5f=s + (M2 - s) * m_(cc * vq("r500c") * a / R2) / m_(cc), vv=(v ** 2).sum(1) / 3 / (G * M2 / R2)).items()}, len(hs), (bx / 1e3) ** 3
def cls(T, c): k = (T["d"] > 40) & (T["x"] >= XB[0]) & (T["x"] < XB[-1]); return k & (T["ls"] >= 10.6) & (np.abs(T["ls"] - T["lh"]) <= .5) if c == "P" else k
def fac(U): return RAT[np.clip(np.searchsorted((12, 12.7, 13.2, 14.), U["lM"]) - 1, 0, 2), np.clip(np.searchsorted([0, .15, .3, .5, .75, 1.], U["xv"]) - 1, 0, 4)] - 1
def model(U, k, q, w=None):
    """ln s of UM in the four bins for every t of the grid"""
    b = np.digitize(U["x"][k], XB) - 1; o = U["orp"][k]; w = np.ones(k.sum()) if w is None else w[k]; w = w * np.where(o, QS[q](U["d"][k]), 1.); u, f = U["u2"][k], np.where(o, fac(U)[k], 0.); n = np.bincount(b, w, NB)
    return .5 * np.log(np.stack([np.bincount(b, w * u * (f ** j), NB) / n for j in range(3)], 1) @ np.stack([np.ones(len(TG)), 2 * TG, TG ** 2]))                 # (1 + t f)^2 = 1 + 2 t f + t^2 f^2
def data(S, k, w=None): b = np.digitize(S["x"][k], XB) - 1; w = np.ones(k.sum()) if w is None else w[k]; n = np.bincount(b, w, NB); return .5 * np.log(np.bincount(b, w * S["u2"][k], NB) / np.maximum(n, 1e-9)), n
def fit(y, m, e, use=slice(None)):
    """least chi-square over a common factor (ln, 0 +- SK), for every t"""
    w = 1 / e[use] ** 2; d = y[use, None] - m[use]; K = (w[:, None] * d).sum(0) / (w.sum() + 1 / SK ** 2); c = (w[:, None] * (d - K) ** 2).sum(0) + (K / SK) ** 2; j = int(np.argmin(c)); return TG[j], float(K[j]), float(c[j])
def rooms(P, n=3, box=3.): i = np.minimum((P / box * n).astype(int), n - 1); return i @ np.array([1, n, n * n])
def berr(S, k):
    """error of ln s per bin: 27 rooms left out in turn, never below the plain count error"""
    rm = rooms(S["P"]); J = np.array([data(S, k, (rm != r).astype(float))[0] for r in range(27)]); n = data(S, k)[1]; e = np.sqrt(26 / 27 * ((J - J.mean(0)) ** 2).sum(0)); return np.maximum(e, 1 / np.sqrt(6 * np.maximum(n, 1)))
def solve(S, U, c, q, use=slice(None), key=None):
    if key: S, U = dict(S, u2=S["vv"]), dict(U, u2=U["vv"])
    ks, ku = cls(S, c), cls(U, c); y, n = data(S, ks); e = berr(S, ks); m = model(U, ku, q); t, K, x2 = fit(y, m, e, use); rm = rooms(S["P"]); J = np.array([fit(data(S, ks, (rm != r).astype(float))[0], m, e, use)[0] for r in range(27)]); ru = rooms(U["P"], 3, UBOX); JU = np.array([fit(y, model(U, ku, q, (ru != r).astype(float)), e, use)[0] for r in range(27)]); se = lambda j: math.sqrt(26 / 27 * ((j - j.mean()) ** 2).sum()); return dict(t=float(t), K=K, chi2=x2, eS=se(J), eU=se(JU), y=y, e=e, n=n, m=m)
def plant(U, tt=.6, q="main", seed=1):
    """rooms of Simba's size cut from UM (27, overlapping), lost galaxies thinned by q(d) and moved at t = tt, read against the whole of UM as if they were the gas simulation"""
    L = 147.058824 * UH; o = np.linspace(0, UBOX, 4)[:3]; rng = np.random.default_rng(seed); keep = ~U["orp"] | (rng.random(len(U["d"])) < QS[q](U["d"])); u2 = U["u2"] * np.where(U["orp"], (1 + tt * fac(U)) ** 2, 1.); R = {"P": [], "A": []}
    for i in range(27):
        a = np.array([o[i % 3], o[i // 3 % 3], o[i // 9]]); X = (U["P"] - a) % UBOX; k = keep & (X < L).all(1); S = dict(P=X[k] / L * 3, d=U["d"][k], x=U["x"][k], u2=u2[k], ls=U["ls"][k], lh=U["lh"][k])
        for c in R: ks = cls(S, c); y, n = data(S, ks); R[c].append((fit(y, model(U, cls(U, c), q), berr(S, ks))[0], *n))
    return {c: np.array(v) for c, v in R.items()}
f2 = lambda v, d=3: " ".join(f"{x:.{d}f}" for x in v)
if __name__ == "__main__":
    md = sys.argv[1]; U = um(); out = {}
    if md == "checks":
        for c in ("P", "A"): k = cls(U, c); b = np.digitize(U["x"][k], XB) - 1; o = U["orp"][k]; P(f"UM class {c}: satellites by bin, others {np.bincount(b[~o], minlength=4).tolist()}, lost {np.bincount(b[o], minlength=4).tolist()}; s others " + f2(np.exp(data(U, k & ~U['orp'])[0])) + ", lost " + f2(np.exp(data(U, k & U['orp'])[0])))
        for tt in (.6, 0., 1.):
            R = plant(U, tt)
            for c in R: v = R[c][:, 0]; P(f"planted t {tt:.1f}, class {c}: read back {v.mean():.3f}, scatter of 27 rooms {v.std(ddof=1):.3f} (satellites per room by bin " + f2(R[c][:, 1:].mean(0), 0) + ")"); out[f"{c}|{tt}"] = [float(v.mean()), float(v.std(ddof=1))]
        for c in ("P", "A"): ck(abs(out[f"{c}|0.6"][0] - .6) < .15, f"(b) class {c}: planted 0.6 comes back as {out[f'{c}|0.6'][0]:.3f}")
        S, nh, vs = simba(); nu = len(np.load(EXT + "/lhl1/um_cen.npz")["lm"]); vu = (UBOX / UH) ** 3; P(f"Simba: centrals above 10.6 {nh}, per volume {nh / vs / (nu / vu):.3f} of UM's; its mass at 500 times critical over the fitted profile's: median {np.median(S['m5'] / S['m5f']):.3f}")
        for c in ("P", "A"):
            k, ks = cls(U, c), cls(S, c); b, o = np.digitize(U["x"][k], XB) - 1, U["orp"][k]; n = lambda w: np.bincount(b[w], minlength=4) / nu; s = data(S, ks)[1] / nh; P(f"(d) class {c}, satellites per central by bin: Simba " + f2(s, 4) + "; UM others " + f2(n(~o), 4) + ", all " + f2(n(o | ~o), 4) + "; share of the lost ones Simba would want " + f2((s - n(~o)) / n(o), 2) + f"; numbers in Simba {data(S, ks)[1].astype(int).tolist()}; median log halo mass {np.median(S['lM'][ks]):.2f} and {np.median(U['lM'][k]):.2f}")
        json.dump(out, open(HERE + "/lhl1_simba_checks.json", "w"), indent=0)
    if md == "real":
        C = json.load(open(HERE + "/lhl1_simba_checks.json")); S, nh, vs = simba()
        for c in ("P", "A"):
            for q in QS:
                r = solve(S, U, c, q); er = max(math.hypot(r["eS"], r["eU"]), C[f"{c}|0.6"][1]); out[f"{c}|{q}"] = dict(t=r["t"], err=er, eS=r["eS"], eU=r["eU"], K=r["K"], chi2=r["chi2"]); P(f"class {c}, q {q}: t {r['t']:.2f} +- {er:.2f} (27 rooms {r['eS']:.2f}, UM {r['eU']:.2f}, planted rooms {C[f'{c}|0.6'][1]:.2f}); common factor {math.exp(r['K']):.3f}; chi-square {r['chi2']:.1f} for 3")
                if q == "main": j = [int(np.argmin(np.abs(TG - x))) for x in (0., 1., r["t"])]; P("   s by bin: Simba " + f2(np.exp(r["y"])) + " +- " + f2(np.exp(r["y"]) * r["e"]) + "; UM at t 0, 1, best: " + " | ".join(f2(np.exp(r["m"][:, i])) for i in j)); d = r["y"][3] - r["m"][3, j[2]]; ck(abs(d) < max(.07, 3 * r["e"][3]), f"(c) class {c}: outer bin, Simba over UM {math.exp(d):.3f} +- {r['e'][3]:.3f}")
            for nm, kw in (("without the nearest bin", dict(use=slice(1, None))), ("speeds over the halo's own speed, not that at their place", dict(key="vv"))): r = solve(S, U, c, "main", **kw); out[f"{c}|{nm}"] = dict(t=r["t"], eS=r["eS"]); P(f"   row, {nm}: t {r['t']:.2f} +- {r['eS']:.2f}")
        mc = "P" if out["P|main"]["err"] <= .35 else "A"; o_ = "A" if mc == "P" else "P"; z = abs(out["P|main"]["t"] - out["A|main"]["t"]) / math.hypot(out["P|main"]["err"], out["A|main"]["err"]); out["class"] = mc; P(f"main class: {mc} (error of P {out['P|main']['err']:.2f}, line 0.35); the two classes differ by {z:.1f} errors"); json.dump(out, open(HERE + "/lhl1_simba_real.json", "w"), indent=0)
    P("LHL1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); P("ALL PASS" if not sum(BAD) else f"{sum(BAD)} FAIL"); open(f"{HERE}/lhl1_simba_{md}.out", "w").write("\n".join(LG) + "\n")
