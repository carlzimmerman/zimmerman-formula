"""SDR1 counted again without the four satellites that do not hold still by themselves (sdr1_empty.out). Page's line: BREAK 5 or more and at least a quarter; STRAIN 2 to 4, or fewer than a quarter. -> sdr1_recount.out. Information only; adopts nothing."""
import json, glob, os
H = os.path.dirname(os.path.abspath(__file__)); OUT = {"fornax_1", "leo_1", "leo_2", "sculptor_1"}; L = []
def say(s): print(s); L.append(s)
def word(b, n): return "BREAK" if b >= 5 and 4 * b >= n else "STRAIN" if b >= 2 else "ALLOW or STRAIN (early arrivals decide)"
for f in ("canonical", "alt"):
    for p in ["main"] + sorted(os.path.basename(x)[len("sdr1_runs_%s_" % f):-6] for x in glob.glob(H + "/sdr1_runs_%s_[a-jx]_*.jsonl" % f)):
        R = [json.loads(l) for l in open(H + "/sdr1_runs_%s_%s.jsonl" % (f, p))]; K = [r for r in R if r["name"] not in OUT]; a, b = sum(r["broken"] for r in R), sum(r["broken"] for r in K)
        say("%-9s %-10s all %2d of %d %-6s | without the four %2d of %d %s" % (f, p, a, len(R), word(a, len(R)), b, len(K), word(b, len(K))))
    for p in ("push", "push_K0"):
        R = [json.loads(l) for l in open(H + "/sdr1_runs_%s_%s.jsonl" % (f, p))]; K = [r for r in R if r["name"] not in OUT]
        say("%-9s %-10s host's push: all %d of %d | without the four %d of %d (measured weight), %d (theory's own); longest halving time %.2f Gyr" % (f, p, sum(r["H_broken"] for r in R), len(R), sum(r["H_broken"] for r in K), len(K), sum(r["L_broken"] for r in K), max(r["H_thalf"] for r in K)))
say("SDR1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled"); open(H + "/sdr1_recount.out", "w").write("\n".join(L) + "\n")
