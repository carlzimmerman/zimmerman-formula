"""Reads sdr1_empty_*.jsonl beside the vote -> sdr1_empty.out. Exit 1 if a satellite is missing. Information only; adopts nothing."""
import json, glob, os, sys
H = os.path.dirname(os.path.abspath(__file__)); L = []; bad = 0
def say(s): print(s); L.append(s)
for f in ("canonical", "alt"):
    E = {r["name"]: r for p in sorted(glob.glob(H + "/sdr1_empty_%s_*.jsonl" % f)) for r in map(json.loads, open(p))}; M = {r["name"]: r for r in map(json.loads, open(H + "/sdr1_runs_%s_main.jsonl" % f))}
    bad |= set(E) != set(M); say("%s: %d of %d run with nothing around them (vote body, vote times)" % (f, len(E), len(M)))
    say("  name                size, spread over start, run-off km/s, broken | in the vote: size, broken")
    for n in sorted(E):
        e, m = E[n], M[n]
        if "size" not in e: say("  %-18s %s" % (n, e.get("kind"))); continue
        say("  %-18s %5.2f %5.2f %6.1f  %-6s | %5.2f %s" % (n, e["size"], e["sig"] / e["start"], e["dv"], "BROKEN" if e["broken"] else "", m.get("size", 0), "BROKEN" if m["broken"] else ""))
    B = {n for n in E if E[n].get("broken")}; V = {n for n in M if M[n]["broken"]}; S = {n for n in E if E[n].get("size", 1) > 1.15 or E[n].get("dv", 0) > 3}
    say("  broken with nothing around: %s. Broken in the vote: %d; of these %d also break alone, %d are unsteady alone (size over 1.15 or run-off over 3 km/s): %s. Left: %s" % (sorted(B), len(V), len(V & B), len(V & S), sorted(V & S), sorted(V - B - S)))
say("SDR1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled"); open(H + "/sdr1_empty.out", "w").write("\n".join(L) + "\n"); sys.exit(1 if bad else 0)
