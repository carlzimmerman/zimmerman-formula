"""SYN17 B: the hosted rows' screened reading at 24 pc and at the new least L*. RB2's own program with only its screen length changed (its stored one is 21.68 / 22.85 pc). python3 -B syn17_dwarfs.py run <tag> <L canonical> <L alt> ; python3 -B syn17_dwarfs.py read
RB2 writes nothing into its own folder here: its outputs go to the scratch folder. Information only; kappa = 1/2 and L* FITTED; footings never pooled."""
import os, sys, json
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, *[".."] * 3)); RB = REPO + "/closure_2026_11_09/RB2_form_b_hosted_rows"; SC = os.environ["SYN17_SCRATCH"]
if sys.argv[1] == "run":
    tag, L = sys.argv[2], dict(canonical=float(sys.argv[3]), alt=float(sys.argv[4])); s = open(RB + "/rb2.py").read()
    a = 'LFLOOR = {"canonical": 21.68, "alt": 22.85}'; assert s.count(a) == 1
    m = 'Lam = LFLOOR[f] / r["rh"]; rs, gs, st = S.iso_1d(y0, Lam)'; c = 'S.iso_1d(y, LFLOOR[f] * PC_ / a)'; assert s.count(m) == 1 and s.count(c) == 1          # only the screened reading; the known answers keep D10's stored floor
    s = s.replace(m, m.replace("LFLOOR", "LNEW")).replace(c, c.replace("LFLOOR", "LNEW")).replace(a, a + f"; LNEW = {L!r}"); o1, o2 = 'open(os.path.join(HERE, TAG + ".json"), "w")', 'open(os.path.join(HERE, TAG + ".out"), "w")'; assert s.count(o1) == 1 and s.count(o2) == 1
    s = s.replace(o1, f'open({SC + "/rb2_" + tag + ".json"!r}, "w")').replace(o2, f'open({SC + "/rb2_" + tag + ".out"!r}, "w")'); sys.path.insert(0, RB); sys.argv = ["rb2.py"]; exec(compile(s, RB + "/rb2.py", "exec"), {"__file__": RB + "/rb2.py", "__name__": "__main__"}); sys.exit()
O = open(HERE + "/syn17_dwarfs.out", "w"); BAD = 0
def P(*x): print(*x, flush=True); print(*x, file=O, flush=True)
R0 = json.load(open(RB + "/rb2.json")); R = {t: json.load(open(f"{SC}/rb2_{t}.json")) for t in ("floor", "L24", "new", "L90")}
get = lambda r, f, c, k: (r["footings"][f]["coma"]["post"][k]["main"]["post"] if c == "Coma UDGs" else r["footings"][f]["classes"][c]["stats"][k])
lab = lambda st: "B CONSISTENT" if st["ci95"][0] <= 0 <= st["ci95"][1] else "B FAILS HIGH" if st["ci95"][0] > 0 else "B FAILS LOW"
C = ("MW ultra-faint", "bright M31", "Coma UDGs", "MW classical", "M31 others", "LG field"); d = max(abs(get(R["floor"], f, c, k)["median"] - get(R0, f, c, k)["median"]) for f in ("canonical", "alt") for c in C for k in ("prim", "screened")); ok = d < 1e-6; BAD += not ok; P(("PASS" if ok else "FAIL") + f" RB2's stored medians come back at its own length: largest difference {d:.1e}")
for f in ("canonical", "alt"):
    P(f"\n{f}: measured minus forecast, log10 of the dynamical over the baryon pull at half light [95 per cent], no outside pull in the law, tides cut the halo")
    for c in C:
        u = get(R["floor"], f, c, "prim"); w = {t: get(R[t], f, c, "screened") for t in ("L24", "new", "L90")}; P(f"   {c:15s} no screen {u['median']:+.3f} {lab(u)} | " + " | ".join(f"{n} {w[t]['median']:+.3f} [{w[t]['ci95'][0]:+.3f}, {w[t]['ci95'][1]:+.3f}] {lab(w[t])}" for t, n in (("L24", "24 pc"), ("new", "new L*"), ("L90", "90 pc"))) + ("   COST: a class that was consistent now fails" if lab(w["L24"]) == "B CONSISTENT" and lab(w["new"]) == "B FAILS HIGH" else ""))
P("ALL PASS" if not BAD else f"{BAD} FAIL"); sys.exit(BAD > 0)
