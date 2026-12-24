"""CGS1: shown, no word: the companions' middle speeds by thirds of gas share, and their level beside the models. python3 -W ignore -B cgs1_after_level.py -> cgs1_after_level.out
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from cgs1 import *; import cgs1_simba as SB; from cgs1_simba import sky, load, level, nfw
s = Sky(); H = s.H; rg = np.random.default_rng(6); cut = np.percentile(s.x, (33.3, 66.7)); third = np.digitize(s.x, cut); step = np.clip(((s.mb - 9.7) / .4).astype(int), 0, 3)
def lev(k, w=None): X = np.ones((k.sum(), 1)); return fitx(s.dv[k], s.s0[k], X, s.ce[k], s.W, None if w is None else w[k])[0]
def withe(k): u, inv = np.unique(s.i[k], return_inverse=True); q = []; 
P("speed spread along the line of sight, km/s, at the companions' middle place; strangers taken off"); P("%-22s %28s %28s %28s | law, canonical" % ("ordinary mass", "gas-poor third", "middle third", "gas-rich third"))
W = [np.bincount(rg.integers(0, len(s.u), len(s.u)), minlength=len(s.u))[s.inv] + 1e-9 for _ in range(60)]
for q in range(5):
    m = (step == q) if q < 4 else np.ones(len(step), bool); o = []
    for t in range(3): k = m & (third == t); g = np.median(s.s0[m]); v = g * 10 ** lev(k); e = np.std([g * 10 ** lev(k, w) for w in W]); o.append("%5d comp. %4.0f +- %2.0f" % (k.sum(), v, e))
    P("%-22s %28s %28s %28s | %3.0f" % ("%.1f to %.1f" % (9.7 + .4 * q, 10.1 + .4 * q) if q < 4 else "all, at the law's scale", *o, np.median(s.s0[m])))
P("level against the law's own speed, all gas shares, by ordinary mass (read / law):"); z = load(); mt, gt = z["ms"], z["hi"] + HE; r0 = 70; real = np.sqrt(nfw(10 ** z["m200"])[:, r0] + G * (10 ** mt + 10 ** gt) / RR[r0]); K = kernel(); rows = {}
def simlev(plant):
    a, q = sky(z, plant=plant); i = q["i"]; s0 = sigma(v2("law", a["ms"][i], a["mg"][i]), np.arange(len(i)), q["R"], K); st = np.clip(((a["mb"][i] - 9.7) / .4).astype(int), 0, 3); ce = cells(dict(mb=a["mb"], x=level(a)), q); return [fitx(q["dv"][st == n], s0[st == n], np.ones(((st == n).sum(), 1)), ce[st == n], 1000.)[0] for n in range(4)]
for n in range(4): k = step == n; rows.setdefault("the sky", []).append(lev(k)); rows.setdefault("error", []).append(np.std([lev(k, w) for w in W]))
for name, mod, kw in (("law, canonical", "law", {}), ("lensing halos", "lensing", {}), ("moster halos", "moster", {}), ("behroozi halos", "behroozi", {}), ("calm-charge, eta 2, lam 0", "calm", dict(eta=2., lam=0.)), ("calm-charge, eta 7, lam 0", "calm", dict(eta=7., lam=0.))): rows[name + ", planted in Simba and read"] = simlev(np.sqrt(v2(mod, mt, gt, **kw)[:, r0]) / real)
rows["Simba's own halos, read"] = simlev(None)
for n, v in rows.items(): P("  %-52s %s" % (n, "  ".join("%.2f" % (10 ** q if n != "error" else 10 ** r * q * 2.303) for q, r in zip(v, rows["the sky"]))))
P("steps: 9.7 to 10.1, 10.1 to 10.5, 10.5 to 10.9, 10.9 to 11.3. The level leans on how companions are spread and on true strangers; Simba's sky is at redshift 0.19 and its companions heavier. No word."); save("cgs1_after_level")
