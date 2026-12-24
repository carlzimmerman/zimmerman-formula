"""STO1, development looks after the first runs were read, no vote: only streams touch, with a stronger touch. K stays 500 cm^2/g (so breaking stays as it is), the share q of the motion that a touch takes goes up. Cases outside STO1's vote: 3e11 Msun at histories 7, 8, 11, 0; groups at histories 0.33 and 0.5; clusters at 0.33.
  python3 -W ignore -B sto1_dev.py run N q,q kinds      python3 -W ignore -B sto1_dev.py read
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import json, time, glob; from concurrent.futures import ProcessPoolExecutor, as_completed
from sto1_lib import *; D = BIG + "/dev"
def job(a):
    kind, f, x, i, q = a; p = D + "/%s_%s_%s_%s_q%g.json" % (kind, f, x if kind == "c" else "%g" % x, i, q); t = time.time()
    if not os.path.exists(p): z = galaxy(f, x, i, k=500 * q, graze=q) if kind == "g" else cluster(x, f, i, k=500 * q, graze=q); z["sec"] = time.time() - t; json.dump(z, open(p, "w"))
    return p
if __name__ == "__main__":
    if sys.argv[1] == "run":
        J = []
        for q in map(float, sys.argv[3].split(",")):
            for f in ("canonical", "alt"):
                for k in sys.argv[4].split(","): J += [("g", f, float(k.split(":")[0]), int(k.split(":")[1]), q)] if ":" in k else [("c", f, k.split("@")[0], float(k.split("@")[1]), q)]
        with ProcessPoolExecutor(int(sys.argv[2])) as ex:
            for z in as_completed([ex.submit(job, a) for a in J]): print(z.result().split("/")[-1], flush=True)
        sys.exit()
    import gwp14 as V
    for p in sorted(glob.glob(D + "/*.json")):
        z = json.load(open(p)); n = os.path.basename(p)[:-5]; k, f, x, i, q = n.split("_")
        if k == "g": print("%-34s %s worst %+.3f at %.0f of %.0f kpc; at R %+.3f; streaming %s; %.0f s" % (n, "on " if z["on"] else "OFF", z["worst"], z["at"], z["R"], z["d"][-1], " ".join("%.2f" % y for y in z["moving"]), z["sec"]))
        elif x.startswith("group"): print("%-34s measured over model %+.3f dex; broken inside 300 kpc %.2f; %.0f s" % (n, V.GG.miss(f, z["q"], 1 if x == "group1" else 2), z["free"][2], z["sec"]))
        else: print("%-34s K/law at 100, 200, 300, 500 kpc %s; %.0f s" % (n, " ".join("%.2f" % z["q"][j] for j in (1, 3, 4, 5)), z["sec"]))
