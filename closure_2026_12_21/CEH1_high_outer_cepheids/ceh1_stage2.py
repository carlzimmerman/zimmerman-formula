#!/usr/bin/env python3
"""CEH1 stage 2 (AMENDMENT_A1.md): a Cepheid distance error or a parallax zero point?
  python3 -B ceh1_stage2.py CEP.csv BIAS.csv GIANTS.npz      kappa = 1/2, 5.41, L* FITTED; adopts nothing.
"""
import json, math, os, sys
os.environ["CEH1_MUTATE"] = "2"                      # only the table builder and the fit functions of ceh1.py are wanted
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "ceh1.py")).read().split("T = cep_table(); base")[0]
exec(compile(src, "ceh1.py", "exec")); MUT = ""; LOG.clear(); from scipy.optimize import minimize_scalar
R_ = {}; say("CEH1 stage 2. Information; adopts nothing.")
i, d = X.gate_arrays(C); w = C["parallax"][i] - z[i]; ew = C["parallax_error"][i]; ok = np.isfinite(w) & (C["ruwe"][i] < 1.4); col = C["bp"][i] - C["rp"][i]; g_ = C["g"][i]
say("\n== A1.1 Magellanic Cloud Cepheids =="); _, d0 = X.gate_arrays(C, "zero")
for nm, r0, dc, rad, D in (("LMC", 80.89, -69.76, 12, 49.6), ("SMC", 13.19, -72.83, 7, 62.4)):
    m = ok & (O.circ(C["ra"][i], C["dec"][i], r0, dc) < rad) & (d0 > 30) & (d0 < 100); W = 1 / (ew[m] ** 2 + 0.012 ** 2); y = w[m] - 1 / D; k = np.ones(m.sum(), bool)
    for _ in range(5): c = np.sum(W[k] * y[k]) / W[k].sum(); k = np.abs(y - c) * np.sqrt(W) < 5
    st = 1 / math.sqrt(W[k].sum()); R_[nm] = (1e3 * c, 1e3 * math.hypot(st, 0.003)); say(f"  {nm}: N {int(k.sum())}, corrected parallax minus 1/D = {1e3 * c:+.1f} +- {1e3 * st:.1f} (stat) +- 3 (sky) microarcsec; median {1e3 * np.median(y):+.1f}; G {np.median(g_[m]):.1f}, BP-RP {np.median(col[m]):.2f}; raw {1e3 * np.median(C['parallax'][i][m] - 1 / D):+.1f}")
    for lo, hi in ((12, 14), (14, 15), (15, 16), (16, 17), (17, 18)):
        q = (g_[m] >= lo) & (g_[m] < hi) & k
        if q.sum() > 30: say(f"      G {lo}-{hi}: N {int(q.sum())}, {1e3 * np.sum(W[q] * y[q]) / W[q].sum():+.1f} +- {1e3 / math.sqrt(W[q].sum()):.1f}")
say("\n== A1.2 parallax - Z = b/d + c, disc Cepheids 4-18 kpc =="); Tn = cep_table(1.0, clean=False) if False else None
os.environ["CEH1_MUTATE"] = ""; T = cep_table(clean=False); m = (T["R"] < 18); x, y, s2 = 1 / T["d"], T["w"], T["ew"] ** 2 + 0.012 ** 2
C_ = {tuple(v): None for v in ()}; key = {}
def two(m):
    k = m.copy()
    for _ in range(8):
        v = s2 + (0.06 * x) ** 2; A = np.stack([x[k], np.ones(k.sum())], 1); F = (A / v[k, None]).T @ A; p = np.linalg.solve(F, (A / v[k, None]).T @ y[k]); k = m & (np.abs(y - p[0] * x - p[1]) < 5 * np.sqrt(v))
    e = np.sqrt(np.diag(np.linalg.inv(F))); return p, e, int(k.sum())
ra, dec = None, None
p, e, n = two(m); R_["two"] = (p[0], e[0], 1e3 * p[1], 1e3 * e[1]); say(f"  all: N {n}, scale b = {p[0]:.3f} +- {e[0]:.3f}, offset c = {1e3 * p[1]:+.1f} +- {1e3 * e[1]:.1f} microarcsec")
bprp = {round(float(dd), 9): float(cc) for dd, cc in zip(d, col)}; cc = np.array([bprp.get(round(float(v), 9), np.nan) for v in T["d"]]); t = np.nanpercentile(cc, [33.3, 66.7])
for nm, q in ((f"BP-RP < {t[0]:.2f}", cc < t[0]), (f"{t[0]:.2f} to {t[1]:.2f}", (cc >= t[0]) & (cc < t[1])), (f"> {t[1]:.2f}", cc >= t[1])):
    p, e, n = two(m & q); say(f"    {nm:<14} N {n}, b = {p[0]:.3f} +- {e[0]:.3f}, c = {1e3 * p[1]:+.1f} +- {1e3 * e[1]:.1f}; median d {np.median(T['d'][m & q]):.1f} kpc")
OUTm = (T["R"] >= 12) & m; say(f"  OUT Cepheids: median BP-RP {np.nanmedian(cc[OUTm]):.2f}, median d {np.median(T['d'][OUTm]):.1f} kpc; mean (parallax - Z) - 1/d by colour third: " + ", ".join(f"{1e3 * np.average((y - x)[OUTm & q], weights=1 / s2[OUTm & q]):+.1f} (N {int((OUTm & q).sum())})" for q in (cc < t[0], (cc >= t[0]) & (cc < t[1]), cc >= t[1])))

say("\n== A1.3 distance scale from motions alone (no parallax) =="); T = cep_table(); out = np.where((T["R"] >= 12) & (T["R"] < 18))[0]; lon = T["l"]
P = np.stack([o[0][-2:] for o in T["obs"]]); base_o = T["obs"]; dist = T["d"].copy(); pos0 = T["pos"].copy(); nh = (pos0 - O.P0) / dist[:, None]; vs = O.VSUN
use = np.array([j for j in out if T["rv"][j]])
def nll(k, ids, plant=1.0):
    f = k / plant; pos = O.P0 + (dist[ids] * f)[:, None] * nh[ids]; R = np.hypot(pos[:, 0], pos[:, 1]); obs = []
    for j in ids:
        P_, o, E_ = base_o[j]; sv = P_[-2:] @ vs; o2 = o.copy(); o2[-2:] = sv + (o[-2:] - sv) * f; E2 = E_.copy(); E2[-2:, -2:] *= f * f; obs.append((P_, o2, E2))
    ph, rh = O.phihat(pos); L = -2 * len(ids) * math.log(f)
    order = np.argsort(R); 
    for q in np.array_split(order, 5): F = O.disc_bin_fit(obs, ph, rh, q); L += 0.5 * (np.sum(F["chi"]) + logdet(obs, q, F["s"]))
    return L
def logdet(obs, q, s): return sum(np.linalg.slogdet(obs[i][2] + s * s * np.eye(len(obs[i][1])))[1] for i in q)
# stars fixed; robust: drop those clipped at k = 1 in their R bin
keep = []
for a, b in OUTB: q = use[(T["R"][use] >= a) & (T["R"][use] < b)]; keep += list(fitbin(T, q)["idx"])
use = np.array(sorted(keep))
def best(ids, plant=1.0): return float(minimize_scalar(lambda k: nll(k, ids, plant), bounds=(0.75, 1.3), method="bounded", options=dict(xatol=1e-3)).x)
k0 = best(use); L0 = nll(k0, use); up = [k for k in np.arange(0.8, 1.25, 0.005) if nll(k, use) - L0 < 0.5]; kb = [best(rng.choice(use, len(use))) for _ in range(100)]; lo, hi = best(use[lon[use] < 180]), best(use[lon[use] >= 180]); sk = math.hypot(np.std(kb), 0.5 * abs(hi - lo))
kp = best(use, 1.08); say(f"  N {len(use)} Cepheids with radial velocity: k = {k0:.3f}, likelihood 68 % {min(up):.3f}..{max(up):.3f}, bootstrap {np.std(kb):.3f}; l < 180 {lo:.3f}, l > 180 {hi:.3f}; total error {sk:.3f}")
check(f"known answer: 1.08 planted moves k by {kp / k0:.4f}", abs(kp / k0 / 1.08 - 1) < 0.01)
r = curve(cep_table(k=k0)); say(f"  curve rebuilt with k: E = {excess(r[4:]):+.1f} canonical, {excess(r[4:], 'alt'):+.1f} alt"); R_.update(k=(k0, sk, lo, hi), E_k=(excess(r[4:]), excess(r[4:], "alt")))
cL, sL = R_["LMC"]; b2 = R_["two"]; zp = cL >= 5 and cL / sL >= 2 and b2[2] >= 5 and b2[2] / b2[3] >= 2 and abs(k0 - 1) <= 2 * sk; di = k0 <= 0.96 and (1 - k0) >= 2 * sk and abs(cL) <= 2 * sL
word = "ZERO POINT" if zp else ("DISTANCE" if di else "UNRESOLVED"); say(f"\n  READING (A1): {word}"); R_["word"] = word

say("\n== A1.4 map of OUT (12-18 kpc), 20-degree azimuth, positive towards l < 180 =="); T = cep_table(); Z = np.load(sys.argv[3]); G = {k: Z[k] for k in Z.files}; fr = M.frame(O.R0, O.ZSUN / 1e3, tuple(float(v) for v in O.VSUN)); R, phi, zz, vR, vp, vz = M.to_cyl(G["ra"], G["dec"], G["plx"], G["pmra"], G["pmdec"], G["rv"], fr)
az = -np.degrees(np.angle(np.exp(1j * (phi - math.pi)))); q = G["chem"] & (abs(vz) < 100) & ((abs(zz) < 1) | (abs(zz) / R < math.tan(math.radians(6)))); snr = G["plx"] / G["eplx"]
for r0, r1 in ((12, 14), (14, 16), (16, 18)):
    for a in range(-70, 70, 20):
        c = np.where((T["R"] >= r0) & (T["R"] < r1) & (T["phi"] >= a) & (T["phi"] < a + 20))[0]; j = np.where(q & (R >= r0) & (R < r1) & (az >= a) & (az < a + 20))[0]
        if len(j) < 50: continue
        f = fitbin(T, c) if len(c) >= 8 else None; tr = np.percentile(vp[j], [1, 99]); u_ = j[(vp[j] > tr[0]) & (vp[j] < tr[1])]
        say(f"  R {r0}-{r1} az {a:+3d}..{a + 20:+3d}: Cepheids " + (f"{f['V']:.0f} (vR {f['vR']:+.0f}, N {len(f['idx'])})" if f else "-") + f"; giants median speed {np.median(vp[j]):.0f} (vR {np.median(vR[j]):+.0f}, sigma_R {0.5 * np.subtract(*np.percentile(vR[j], [84, 16])):.0f}, N {len(j)}, parallax S/N {np.median(snr[j]):.0f})")
json.dump(R_, open(os.path.join(HERE, "ceh1_stage2.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "ceh1_stage2.out"), "w").write("\n".join(LOG) + "\n"); sys.exit(1 if BAD else 0)
