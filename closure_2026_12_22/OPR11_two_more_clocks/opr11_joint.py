"""OPR11: the words. T2 as frozen (light borrowed from FCP1, step at R1 + R2), then A1 [OWN HALO, AFTER THE FACT] (this clock's halo, its solved two-body push), with the price from SPARC; the slow clock's window. Reads the lane's json files and FCP1's committed light and cluster counts.
python3 -B opr11_joint.py -> opr11_joint.out/.json. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, os, math
H = os.path.dirname(os.path.abspath(__file__)); J = lambda n, d=H: json.load(open(os.path.join(d, n))); F1 = os.path.join(H, "..", "FCP1_fixed_cost_push"); L = []; FT = ("canonical", "alt"); out = {}
def P(s=""): print(s); L.append(s)
word = lambda t: "OPEN" if t < 3 else "ONLY STRAINED" if t < 5 else "SHUT"; hy = math.hypot
fl = J("fcp1_light_real.json", F1)["light"]; rest = J("fcp1_rest.json", F1); thr, own, far, li, di, ea = (J(f"opr11_{n}.json") for n in ("pairs_thr", "pairs_own", "pairs_far", "light_real", "discs", "early")); CL = {"canonical": 2.94, "alt": 2.41}     # FCP1's printed cluster score of the law alone (fcp1_rest.out)
P("T2 AS FROZEN: light = FCP1's at the same y0, pairs = push 1 up to R1 + R2")
for f in FT:
    r = [(y, fl[f][f"{y:g}"], thr[f"{f}|{y}"]) for y in (.02, .03, .05, .08, .13, .185)]; t = min(hy(a, b) for _, a, b in r); P(f"{f}: y0 light pairs together: " + "; ".join(f"{y:g} {a:.2f} {b:.2f} {hy(a, b):.2f}" for y, a, b in r) + f" -> {word(t)} (least {t:.2f})"); out[f"T2|{f}"] = t
P("\nA1 [OWN HALO, AFTER THE FACT]: light and push of this clock itself. * = more than 5 per cent of SPARC beyond the rim, or 0.05 dex off there")
for f in FT:
    r = []
    for y in (.05, .08, .10, .13, .16, .185):
        a, am = li["light"][f][f"{y:g}"][0], li["rows"]["main"][f]["y"][f"{y:g}"]["S"]; b, c = own[f"{f}|{y}"], far[f"{f}|{y}"]; d = di[f"{f}|{y}"]; bad = d[0] > .05 or (len(d) > 1 and abs(d[2]) > .05); r.append((y, a, am, b, c, d, bad))
        P(f"{f} y0 {y:g}: light {a:.2f} (main row {am:.2f}), pairs {b:.2f} (R 15 per cent larger {c:.2f}); together {hy(a, b):.2f}, light's main row {hy(am, b):.2f}, larger R {hy(a, c):.2f}; with clusters {hy(hy(a, b), CL[f]):.2f}; SPARC beyond the rim {100 * d[0]:.1f} per cent" + (f", filled {d[2]:+.3f} dex" if len(d) > 1 else "") + (" *" if bad else ""))
    ok = [x for x in r if not x[6]]; t = min(hy(x[1], x[3]) for x in ok); tm, tf = min(hy(x[2], x[3]) for x in ok), min(hy(x[1], x[4]) for x in ok); tc = min(hy(hy(x[1], x[3]), CL[f]) for x in ok); fr = [n for n, v in (("light's main row", tm), ("R 15 per cent larger", tf)) if word(v) != word(t)]
    P(f"WORD {f}, price paid: galaxies {word(t)} (least {t:.2f}){', FRAGILE (' + ', '.join(fr) + ')' if fr else ''}; larger R {tf:.2f}; with clusters {word(tc)} ({tc:.2f})"); out[f"A1|{f}"] = dict(T=t, main=tm, far=tf, clusters=tc)
P("\nSLOW: least c_s for discs (S1), largest for the forest (S3), pairs there (S2)")
for T0 in (1, 3):
    s1 = di[f"S1|{T0}"]; s3 = ea["lim"]; s3 = s3 if isinstance(s3, (int, float)) else s3[0]; q = J(f"opr11_pairs_slow{T0}.json"); m = max(q.values()); P(f"T0 {T0} Gyr: discs at least {s1:.1f} km/s, forest at most {s3:.2f}; they miss each other by {s1 / s3:.2f}; pairs at 3 to 20 km/s score {min(q.values()):.2f} to {m:.2f}, so allow all of it -> {'NO WINDOW' if s1 > s3 else 'WINDOW'}{', FRAGILE' if max(s1 / s3, s3 / s1) < 1.5 else ''}")
P("Termination line: OPR11; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(H + "/opr11_joint.out", "w").write("\n".join(L) + "\n"); json.dump(out, open(H + "/opr11_joint.json", "w"), indent=0)
