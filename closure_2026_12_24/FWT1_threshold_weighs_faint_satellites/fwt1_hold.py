"""FWT1, question 2 (FROZEN_CRITERIA.md section 3): do the satellites hold under the law of meetings with the theory's own weight, threshold and all, when the host's push is not on them?
SDR1's program, orbits and law, read only; only the body changes: the theory's own a0, charge at rest out to h half-light radii.
  python3 -B fwt1_hold.py run <set> [workers] [foot]  -> fwt1_runs_<foot>_<set>.jsonl      python3 -B fwt1_hold.py grade -> fwt1_hold.out / .json
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys, json, time; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); SDR = os.path.join(HERE, "..", "SDR1_satellites_under_the_drag"); sys.path.insert(0, SDR)
import tempfile; os.environ["SDR1_BIN"] = os.path.join(tempfile.gettempdir(), "fwt1_sim")
import numpy as np, sdr1_orbits as o, sdr1_body as b
from concurrent.futures import ProcessPoolExecutor, as_completed
FT = ("canonical", "alt"); SETS = dict(main=dict(h=3.), wide=dict(h=10.), heavy=dict(h=3., Mb=8e10), seed=dict(h=3., seed=2), control=dict(h=0.)); BODY = b.body
def path(f, s): return os.path.join(HERE, "fwt1_runs_%s_%s.jsonl" % (f, s))
def one(a):
    f, s, i = a; z = o.satellites()[i]; k = SETS[s]; H = o.Host(f, k.get("Mb", 6.6e10)); q = o.latest(z, H); t0 = time.time()
    if q is None: return a, dict(name=z["name"], kind="not touched", broken=False)
    tab, m, T, kind = q
    b.gift = lambda *x: o.A0[f]; b.body = lambda Ms, a_, a0s, h, X=12.5: BODY(Ms, a_, a0s, k["h"], X)      # the theory's own a0, nothing given
    r = b.run(z["Ms"], z["Rh"], z["sig"], tab, f, N=1000 if s == "control" else 2000, seed=k.get("seed", 1), light=s == "control"); r.update(name=z["name"], kind=kind, met=m, gyr=T, broken=bool(b.broken(r, r["start"])), sec=time.time() - t0)
    return a, {x: float("%.5g" % y) if isinstance(y, float) else y for x, y in r.items()}
def load(f, s): return {json.loads(l)["name"]: json.loads(l) for l in open(path(f, s))} if os.path.exists(path(f, s)) else {}
def word(q, n): c = sum(x["broken"] for x in q.values()); return "BREAK" if c >= 5 and c >= n / 4 else "STRAIN" if c >= 2 else "MILD"
if __name__ == "__main__":
    Z = o.satellites(); names = [z["name"] for z in Z]
    if sys.argv[1] == "run":
        if not os.path.exists(b.BIN): b.build()
        J = [(f, s, i) for s in sys.argv[2].split(",") for f in (sys.argv[4].split(",") if len(sys.argv) > 4 else FT) for i, n in enumerate(names) if n not in load(f, s)]; t = time.time()
        with ProcessPoolExecutor(int(sys.argv[3]) if len(sys.argv) > 3 else 6) as ex:
            for g in as_completed([ex.submit(one, j) for j in J]):
                (f, s, i), r = g.result()
                with open(path(f, s), "a") as w: w.write(json.dumps(r) + "\n")
        print("done %d runs in %.0f s" % (len(J), time.time() - t)); sys.exit()
    L, OUT = [], {}
    def P(s=""): print(s, flush=True); L.append(s)
    P("FWT1, question 2: the theory's own weight with its threshold, the host's push left out, SDR1's program")
    for f in FT:
        c, old = load(f, "control"), [json.loads(l) for l in open(os.path.join(SDR, "sdr1_runs_%s_h_light.jsonl" % f))]; m = load(f, "main"); nc, no = sum(x["broken"] for x in c.values()), sum(x["broken"] for x in old); ok = len(c) == len(Z) and abs(nc - no) <= 2; v = word(m, len(Z)); fr = []
        P("\n  %s: %d of %d run, broken %d: %s; %s" % (f, len(m), len(Z), sum(x["broken"] for x in m.values()), v, ", ".join(n for n in names if m.get(n, {}).get("broken")) or "none")); P("    %s  control, SDR1's own-weight body (no threshold beyond its edge) by this driver: broken %d, stored %d" % ("PASS" if ok else "FAIL", nc, no))
        P("    own charge left, middle %.2f, lowest %.2f; size of the stars now over the start, middle %.2f; same with SDR1's own-weight body: %.2f, %.2f, %.2f" % (*[fn([x["own"] for x in m.values() if "own" in x]) for fn in (np.median, min)], np.median([x["size"] for x in m.values() if "size" in x]), *[fn([x["own"] for x in c.values() if "own" in x]) for fn in (np.median, min)], np.median([x["size"] for x in c.values() if "size" in x])))
        for s, nm in (("wide", "charge out to 10 half-light radii"), ("heavy", "Galaxy of 8e10 Msun"), ("seed", "another seed")):
            q = load(f, s)
            if len(q) == len(Z): w = word(q, len(Z)); fr += [nm] * (w != v); P("    row %-34s broken %2d: %s%s; %s" % (nm, sum(x["broken"] for x in q.values()), w, "  <- TURNS" if w != v else "", ", ".join(n for n in names if q[n]["broken"]) or "none"))
            else: P("    row %-34s %d of %d run" % (nm, len(q), len(Z)))
        for n in names:
            if n in m and "size" in m[n]: x = m[n]; P("      %-17s size %.2f, spread %.2f of its start %.2f km/s, own charge left %.2f, met %.1f, frees at %.1f km/s %s" % (n, x["size"], x["sig"] / x["start"], x["start"], x["own"], x["met"], x["vesc"], "BROKEN" if x["broken"] else ""))
        P("  WORD Q2 %s: %s%s" % (f, v if ok else "NOT EVALUABLE", ", FRAGILE (%s)" % "; ".join(fr) if fr else "")); OUT[f] = dict(word=v if ok else "NOT EVALUABLE", broken=sum(x["broken"] for x in m.values()), fragile=fr)
    P("\nFWT1; information only; adopts nothing; no gate word moves; kappa = 1/2 and 5.41 FITTED; footings never pooled"); open(HERE + "/fwt1_hold.out", "w").write("\n".join(L) + "\n"); json.dump(OUT, open(HERE + "/fwt1_hold.json", "w"), indent=0)
