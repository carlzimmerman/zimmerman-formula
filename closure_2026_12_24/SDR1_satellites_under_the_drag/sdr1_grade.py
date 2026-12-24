"""SDR1: the word per footing by FROZEN_CRITERIA.md section 5, its rows, and the tables. python3 -B sdr1_grade.py -> sdr1_grade.out. Information only; adopts nothing."""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__)); L = []; NAMES = [l.split()[0] for l in open(HERE + "/sdr1_list.out")]
CL = {l.split()[0]: l.split()[1] for l in open(HERE + "/sdr1_list.out")}
def say(s): print(s); L.append(s)
def load(f, r):
    p = HERE + "/sdr1_runs_%s_%s.jsonl" % (f, r); return {json.loads(l)["name"]: json.loads(l) for l in open(p)} if os.path.exists(p) else {}
def word(q):
    n = sum(x["broken"] for x in q.values())
    return "BREAK" if n >= 5 and n >= len(NAMES) / 4 else "STRAIN" if n >= 2 else "STRAIN or ALLOW (early arrivals decide)"
for f in ("canonical", "alt"):
    m = load(f, "main"); say("%s: %d of %d run; broken %d; SATELLITES %s IT" % (f, len(m), len(NAMES), sum(x["broken"] for x in m.values()), word(m)))
    for c in ("classical", "faint"):
        say("  %s: size now/measured, spread now/measured, charge inside the half-light radius now/start, own charge left, met per charge, change of speed per touch at arrival speed over the speed that frees, Gyr since entry" % c)
        for n in NAMES:
            if CL[n] == c and n in m: x = m[n]; say("    %-17s %.2f %.2f %.2f %.2f  %.1f  %.1f  %.2f  %s" % (n, x["size"], x["sig"] / x["start"], x["Min"], x["own"], x["met"], .075 * x["vin"] / x["vesc"], x["gyr"], "BROKEN" if x["broken"] else ""))
    for r in "a_Mb5 b_Mb8 c_LMC d_half e_K333 f_deep g_compact h_light i_sigma j_fine x_K167".split():
        q = load(f, r)
        e = load(f, "early_" + r); ne = sum(x.get("broken", False) for x in e.values())
        if e: say("  row %-10s early arrivals: %d of %d run, broken %d of %d with an early date" % (r, len(e), len(NAMES), ne, sum("broken" in x for x in e.values())))
        if q: say("  row %-10s %d of %d run, broken %d: %s%s; %s" % (r, len(q), len(NAMES), sum(x["broken"] for x in q.values()), word(q), "" if word(q) == word(m) else "  (not all run)" if len(q) < len(NAMES) else "  <- TURNS", ", ".join(n for n in q if q[n]["broken"])))
    for t in ("push", "push_K0"):
        q = load(f, t)
        if q:
            say("  host's push%s: %d inside the edge; broken H %d, L %d" % (" (nothing meets)" if "K0" in t else "", len(q), sum(x["H_broken"] for x in q.values()), sum(x["L_broken"] for x in q.values())))
            say("    name, host's pull, pull of its own charge at the half-light radius over it (H, L), Gyr inside, Gyr until the charge there is halved (H, L), size now or when stopped (H, L), own charge left (H, L)")
            for n, x in q.items(): say("    %-17s %4.0f  %.2f %.2f  %.2f  %s %s  %.1f %.1f  %.2f %.2f %s %s" % (n, x["g_host"], x["H_hold"], x["L_hold"], x["gyr"], *("never" if x[k + "_thalf"] < 0 else "%.3f" % (x[k + "_thalf"] * .978) for k in "HL"), x["H_size"], x["L_size"], x["H_own"], x["L_own"], "BROKEN" if x["H_broken"] else "holds", "BROKEN" if x["L_broken"] else "holds"))
say("SDR1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled"); open(HERE + "/sdr1_grade.out", "w").write("\n".join(L) + "\n")
