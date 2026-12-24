"""SNS1: the companions (K) with the winds' supply; CGS1's own chain, only the supply is new. python3 -W ignore -B sns1_k.py K FT | level
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; ARGS = sys.argv[1:]; from sns1_lib import *; import json, time; T0 = time.time(); sys.path.insert(0, os.path.join(D24, "CGS1_companions_by_gas_share")); sys.argv = ["cgs1.py", "none"]
import cgs1_lib as L, cgs1_models as MO, cgs1 as C; v0 = L.v2; ONE = {}
def v2(model, ms, mg, ft="canonical", eta=2., lam=0., am=.7, mm=None):
    """cgs1_lib.v2, with a supply of its own for every host where eta is the name of a loading law"""
    if model != "calm": return v0(model, ms, mg, ft)
    a, b = 10 ** ms, 10 ** mg; eta = (X(a, b, eta, ft) / 5.41 - 1) * (a + b) / a if isinstance(eta, str) else eta
    if mm is None: return v0(model, ms, mg, ft, eta, lam, am)
    L.calm(ft); t = L._f[ft]; k = 0 if mm[0] == 1e10 else 1
    try: L._f[ft] = (np.repeat(t[0][:, :, k:k + 1], 2, 2),) + tuple(t[1:]); return v0(model, ms, mg, ft, eta, lam, am)
    finally: L._f[ft] = t
MO.v2 = v2; C.v2 = v2
if ARGS[0] == "K":
    ft = ARGS[1]; s = C.Sky(); w = json.load(open(os.path.join(D24, "CGS1_companions_by_gas_share", "cgs1_word.json"))); b, e = w["b"], w["e"]; R = {n: dict(zip(("true", "read", "err"), w["F"][ft][n])) for n in ("law", "lensing", "moster")}; C.FT = (ft,)
    for n, eta, kw in ROWS:
        C.FC = [(n, "calm", dict(eta=eta, **{"lam": 0., **kw}))]
        if n in ("main", "check, eta 2", "nothing falls back"): t, r, er = C.forecasts(s)[ft][n]
        else: t, r, er = C.forecasts(s, errors={ft: {n: (0, 0, R["main"]["err"])}})[ft][n]
        R[n] = dict(true=t, read=r, err=er)
    for n in R: R[n]["z"] = (b - R[n]["read"]) / np.hypot(e, R[n]["err"])
    R["sky"] = dict(b=b, e=e, stored=w["F"][ft]["calm0"]); json.dump(R, open(os.path.join(STORE, "K_%s.json" % ft), "w"), default=float); print("K", ft, "%.0f s" % (time.time() - T0))
if ARGS[0] == "level":
    # shown, no word: cgs1_after_level.py's own planting in Simba, with the winds' supply
    fitx = C.fitx; from cgs1_lib import HE, RR, kernel, sigma, cells; from cgs1_simba import sky, load, level, nfw; z = load(); mt, gt = z["ms"], z["hi"] + HE; r0 = 70; real = np.sqrt(nfw(10 ** z["m200"])[:, r0] + L.G * (10 ** mt + 10 ** gt) / RR[r0]); K = kernel(); LG = []
    def simlev(plant): a, q = sky(z, plant=plant); i = q["i"]; s0 = sigma(v0("law", a["ms"][i], a["mg"][i]), np.arange(len(i)), q["R"], K); st = np.clip(((a["mb"][i] - 9.7) / .4).astype(int), 0, 3); ce = cells(dict(mb=a["mb"], x=level(a)), q); return [10 ** fitx(q["dv"][st == n], s0[st == n], np.ones(((st == n).sum(), 1)), ce[st == n], 1000.)[0] for n in range(4)]
    LG.append("companions' speed level over the law's, planted in Simba and read; steps of ordinary mass 9.7 to 10.1, 10.1 to 10.5, 10.5 to 10.9, 10.9 to 11.3. No word")
    LG.append("  the sky, stored by CGS1                  1.11  1.05  1.05  1.09 (errors 0.06 0.04 0.03 0.03)"); LG.append("  the law, stored by CGS1                  1.31  1.23  1.14  1.15"); LG.append("  lensing halos, stored by CGS1            0.79  0.85  0.91  1.25")
    for n, eta in (("eta 2 (CGS1: 0.54 0.69 0.87 1.05)", 2.), ("winds, main", "muratov"), ("winds, nothing falls back", "muratov:1.0"), ("winds, Pandya", "pandya"), ("winds, energy only", "energy")): LG.append("  %-40s %s" % (n, "  ".join("%.2f" % x for x in simlev(np.sqrt(v2("calm", mt, gt, eta=eta)[:, r0]) / real)))); print(LG[-1], flush=True)
    LG.append(END.replace("CGS1", "SNS1")); open(os.path.join(HERE, "sns1_level.out"), "w").write("\n".join(LG) + "\n"); print("%.0f s" % (time.time() - T0))
