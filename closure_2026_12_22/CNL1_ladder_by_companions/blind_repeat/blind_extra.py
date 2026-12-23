"""CNL1 blind, information beside the words (no word of its own): both arms taken together, the gas each rung would need, the law's speed per rung. Reads blind_sky_main.json and gas_input.json only. kappa = 1/2, 5.41 and L* are FITTED; footings never pooled.
python3 -W ignore -B blind_extra.py -> blind_extra.out"""
from blind_sky import *
OUT = []
def Q(s): print(s, flush=True); OUT.append(s)
J = json.load(open(os.path.join(HERE, "blind_sky_main.json")))["res"]; Q("gas: " + ("measured" if GAS["measured"] else "PLACEHOLDERS"))
for cl in (2, 1):
    for f in FT:
        y, e, H, G_ = [], [], [], []
        for arm in ("fresh", "catalogue"): r = J[arm][str(cl)]; n, er = pick(r, f); y.append(np.log(n / np.maximum(np.array(SIM[arm, cl][f]), 1))); e.append(er); h, g = holds(r["stars"], WSTAR[f, cl], GAS["best"][str(cl)], GAS["upper"][str(cl)]); H.append(h); G_.append(g)
        y, e, H, G_ = map(np.array, (y, e, H, G_)); w = 1 / e ** 2; m = (w * y).sum(0) / w.sum(0); s = w.sum(0) ** -.5; H, G_ = (w * H).sum(0) / w.sum(0), (w * G_).sum(0) / w.sum(0); M = np.array(J["fresh"][str(cl)]["mass"]); gb, gu = np.array(GAS["best"][str(cl)]), np.array(GAS["upper"][str(cl)]); lo = np.exp(m - 2 * s)
        Q(f"\nclass {cl}, {f} (rungs {'  '.join(RUNG)}); the two arms differ by {fm((y[0] - y[1]) / np.hypot(e[0], e[1]), 1)} errors"); Q("  both arms, need, ratio off " + fm(np.exp(m))); Q("  error in ln                " + fm(s)); Q("  holds H / at most G        " + fm(H) + "  /" + fm(G_)); Q("  need over H                " + fm(np.exp(m) / H)); Q("  need less 2 errors over G  " + fm(lo / G_)); Q("  gas that fills it (best)   " + fm(np.exp(m) - H + gb)); Q("  gas that lifts SHORT       " + fm(np.maximum(lo - G_ + gu, 0)) + "   (upper end needed so that G meets need less 2 errors)"); Q("  the law's flat speed, km/s " + fm((G * H * M * A0K[f]) ** .25, 0)); Q("  flat speed of the need     " + fm((G * np.exp(m) * M * A0K[f]) ** .25, 0))
        lh = np.log(np.array(SIM["catalogue", cl]["halos_" + f]) / np.maximum(np.array(SIM["catalogue", cl][f]), 1)); Q("  need over simulated halos' " + fm(np.exp(m - (w[0] * np.log(np.array(SIM["fresh", cl]["halos_" + f]) / np.maximum(np.array(SIM["fresh", cl][f]), 1)) + w[1] * lh) / w.sum(0))))
open(os.path.join(HERE, "blind_extra.out"), "w").write("\n".join(OUT) + "\n")
