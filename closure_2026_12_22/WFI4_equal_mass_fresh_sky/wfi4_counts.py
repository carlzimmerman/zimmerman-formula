"""WFI4 step 2, counts only: hosts and pairs of both skies and of the box, by shell and star mass; no speed is fitted or printed. kappa = 1/2, 5.41 and L* FITTED"""
import time; t0 = time.time()
from wfi4_lib import *
if __name__ == "__main__":
    out = []; say = lambda s: (print(s, flush=True), out.append(s)); o = BASE
    for nm in ("fresh", "old"):
        T, den = skypairs(nm, o); pickle.dump((T, den), open(os.path.join(XD, f"pairs_{nm}.pkl"), "wb"), 4)
        for s in SM: P = prep(T, s, o); h = [np.bincount(P["ib"][P["ok"] & c], minlength=3) for c in (T["red"], ~T["red"])]; q = [np.bincount(P["ib"][P["I"]][c[P["I"]]], minlength=3) for c in (T["red"], ~T["red"])]; say(f"{nm} {s}: lone hosts red {h[0]} blue {h[1]}; companions at 30 to 300 kpc and beyond 55 arcsec, within 1500 km/s: red {q[0]} blue {q[1]}, all {len(P['I'])}")
        say(f"{nm}: number per 1000 cubic Mpc above 10.0 / 10.5 / 11.0 / 11.5: " + " / ".join(f"{1e3 * np.interp(x, *den):.4f}" for x in (10., 10.5, 11., 11.5)) + f"  ({time.time() - t0:.0f} s)")
        if nm == "fresh":
            B, lim = simpairs(den, o, 1); say(f"box: simulated star mass that matches 9.6 on the sky's scale {lim:.2f} (floor 9.1)  ({time.time() - t0:.0f} s)"); r = np.random.default_rng(5)
            for s in SM: PP = [prep(T_, s, o, see(T_, s, o, r)) for T_ in B]; say(f"box {s}: lone hosts per line of sight {np.mean([np.bincount(P['ib'][P['ok']], minlength=3) for P in PP], 0).round()}, companions {np.mean([np.bincount(P['ib'][P['I']], minlength=3) for P in PP], 0).round()}  ({time.time() - t0:.0f} s)")
    open(os.path.join(HERE, "wfi4_counts.out"), "w").write("\n".join(x.split("  (")[0] for x in out) + "\n")
