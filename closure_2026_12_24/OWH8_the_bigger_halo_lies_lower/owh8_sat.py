"""OWH8 part B: the satellites with the price gone. OWH2's addendum B program (read only), one change: in every touch that rule 2 allows between the Galaxy's own moving charge and a satellite's bit that moves in its own halo, the satellite's bit goes over.
  python3 -W ignore -B owh8_sat.py build | run N [all] | grade     all: known answer, no line of rest, Tucana 4 and Reticulum 2      Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import os, sys, json, subprocess; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE + "/../OWH2_halos_that_fall_together", HERE + "/../OWH1_each_halo_keeps_to_itself"]
import owh2_sat as w2; from concurrent.futures import ProcessPoolExecutor, as_completed
OLD = w2.E; E = HERE + "/../../_external_data/owh8"; BIN = E + "/sim"; FT = w2.FT
def build():
    s = open(OLD + "/owh2_sim.c").read(); a = "double ys=ysat(S),Y=Yh-ys; /* the shallower gets the warmth and may go over */\n    if(Y>=0){"
    assert s.count(a) == 1; s = s.replace(a, a.replace("    if(Y>=0){", "    if(PAIR){a->u+=du;b->u+=du;S->o=0;if(S->b)over++;else taken--;}else if(Y>=0){"))
    open(E + "/owh8_sim.c", "w").write(s); subprocess.run(["cc", "-O3", "-march=native", "-Wno-unused-result", "-o", BIN, E + "/owh8_sim.c", "-lm"], check=True)
def pth(f, s="joint"): return E + "/sat_%s%s.jsonl" % (f, "" if s == "joint" else "_" + s)
def load(f, s="joint"): return {json.loads(l)["name"]: json.loads(l) for l in open(pth(f, s))} if os.path.exists(pth(f, s)) else {}
def one(a): w2.NS["BB"] = BIN; return w2.one(a)
if __name__ == "__main__":
    Z = [z["name"] for z in w2.o.satellites()]
    if sys.argv[1] == "build": build()
    if sys.argv[1] == "run":
        slow = ("segue_1", "willman_1", "pegasus_4", "reticulum_2", "tucana_4"); S = sys.argv[3] if len(sys.argv) > 3 else "joint"; J = [(f, S, i) for f in FT for i, n in enumerate(Z) if n not in load(f, S) and (S == "joint" or n in ("tucana_4", "reticulum_2"))]; J.sort(key=lambda j: Z[j[2]] in slow)
        with ProcessPoolExecutor(int(sys.argv[2])) as ex:
            for x in as_completed([ex.submit(one, j) for j in J]): (f, s, i), r = x.result(); open(pth(f, s), "a").write(json.dumps(r) + "\n"); print(f, r["name"], r["broken"], flush=True)
    if sys.argv[1] == "grade":
        O = ["OWH8 part B: 26 satellites, every touch that rule 2 allows takes the bit to the Galaxy. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"]
        for f in FT:
            m, p, e, k = load(f), w2.load(f, "joint"), {**w2.w1.load(f, "empty1"), **w2.load(f, "empty1")}, load(f, "all"); al = [n for n in e if e[n]["broken"]]; B = [n for n in m if m[n]["broken"] and n not in al]
            w = "not all run" if len(m) < 26 else "BREAK" if len(B) >= 5 and len(B) >= len(m) / 4 else "STRAIN" if len(B) >= 2 else "ALLOW"
            O.append("%-9s %d of 26 run, broken: %s; broken with nothing around too, left out: %s; WORD %s. Own charge kept, least and middle: %.2f %.2f (with a price, OWH2: %.2f %.2f). Known answer, this program without the line of rest: %s. Satellites in which any bit went over between the halos or that differ from OWH2's run in any number: %s"
                % (f, len(m), ", ".join("%s (size %.2f, own %.2f)" % (n, m[n]["size"], m[n]["own"]) for n in B) or "none", ", ".join(al) or "none", w, *(lambda a, b: (a[0], a[len(a) // 2], b[0], b[len(b) // 2]))(sorted(r["own"] for r in m.values() if "own" in r) or [9], sorted(p[n]["own"] for n in m if "own" in p.get(n, {})) or [9]), ", ".join("%s %s" % (n, "broken" if k[n]["broken"] else "holds") for n in k) or "not run", ", ".join(n for n in m if any(m[n].get(q) != p[n].get(q) for q in m[n] if q != "sec")) or "none"))
        print("\n".join(O)); open(HERE + "/owh8_sat.out", "w").write("\n".join(O) + "\n")
