"""SNS1: the word. python3 -W ignore -B sns1_word.py -> sns1_word.out / .json
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from sns1_lib import *; import json; LG = []; OUT = {}
def P(s=""): print(s, flush=True); LG.append(s)
ld = lambda p, ft: json.load(open(os.path.join(STORE, "%s_%s.json" % (p, ft)))); r18 = lambda p, ft: json.load(open(os.path.join(REPO, "_external_data", "gwp18", "read_%s_%s_0.json" % (p, ft))))["2 0"]
P("FROZEN criteria; plant: sns1_plant.out. z = miss in errors; Q = sum of five z squared; share = part of the law's own trend taken away")
for ft in FT:
    A, B, C, K = (ld(p, ft) for p in "ABCK"); a, b, c = (r18(p, ft) for p in "ABC"); n = "check, eta 2"; ok = [abs(A[n]["beta"] - a["all"]["beta"]) < .002, abs(B[n]["beta"] - b["beta"]) < .002, abs(C[n]["zs"] - c["zs"]) < .1, abs(C[n]["zh"] - c["zh"]) < .1, abs(K[n]["true"] - K["sky"]["stored"][0]) < .002]
    P("\n%s\n  check 1, eta 2 given back: A %+.4f (%+.4f), B %+.4f (%+.4f), S %+.2f (%+.2f), H %+.2f (%+.2f), K %+.4f (%+.4f): %s" % (ft, A[n]["beta"], a["all"]["beta"], B[n]["beta"], b["beta"], C[n]["zs"], c["zs"], C[n]["zh"], c["zh"], K[n]["true"], K["sky"]["stored"][0], "PASS" if all(ok) else "FAIL"))
    sky = K["sky"]["b"]
    def row(n):
        z = [A[n]["z"], B[n]["z"], K[n]["z"], C[n]["zs"], C[n]["zh"]]; lk = K["law"]["read"]; s = [1 - A[n]["beta"] / A["law"]["beta"], 1 - B[n]["beta"] / B["law"]["beta"], (lk - K[n]["read"]) / (lk - sky)]; es = [(1 - s[0]) * A["law"]["err"] / abs(A["law"]["beta"]), (1 - s[1]) * B["law"]["err"] / abs(B["law"]["beta"]), s[2] * K["sky"]["e"] / abs(lk - sky)]; es = [abs(s[i]) * abs(e_) for i, e_ in enumerate((A["law"]["err"] / A["law"]["beta"], B["law"]["err"] / B["law"]["beta"], K["sky"]["e"] / (lk - sky)))]
        return z, float(np.sum(np.square(z))), s, es
    qL = row("law")[1]
    def word(n):
        z, q, s, _ = row(n)
        return "CANNOT TELL" if max(abs(z[3]), abs(z[4])) > 3 else "WINDS CARRY IT" if max(map(abs, z)) <= 2 else "CARRY A PART" if qL - q >= 6 and np.mean(s) >= .2 else "TOO LITTLE"
    P("  %-24s %-15s %-15s %-15s %6s %6s | %6s | shares A, B, K; mean" % ("", "A widths  z", "B rings  z", "K read  z", "S z", "H z", "Q"))
    W = {}
    for n in ["law", "lensing", "moster"] + [r[0] for r in ROWS]:
        z, q, s, es = row(n); W[n] = word(n); P("  %-24s %+.3f %+5.1f    %+.3f %+5.1f    %+.3f %+5.1f    %+5.1f  %+5.1f | %6.1f | %s; %+.2f  %s" % (n, A[n]["beta"], z[0], B[n]["beta"], z[1], K[n]["read"], z[2], z[3], z[4], q, " ".join("%+.2f(%.2f)" % x for x in zip(s, es)), np.mean(s), W[n] if n not in ("law", "lensing", "moster") else ""))
    z, q, s, es = row("main"); fr = [r[0] for r in ROWS[1:9] if W[r[0]] != W["main"]]; P("  THE WORD BY THE NUMBERS [%s]: %s%s; Q %.1f, law %.1f; sabotage by gas Q %.1f: %s; line widths by mass, law %s, winds %s" % (ft, W["main"], ", FRAGILE (%s)" % "; ".join(fr) if fr else ", no row changes it", q, qL, row("sabotage, by gas")[1], "PASS" if row("sabotage, by gas")[1] >= q else "FAIL", *[" ".join("%s: %+.3f" % x for x in A[k]["by_mass"].items()) for k in ("law", "main")]))
    P("  sky light near %.2f +- %.2f of the law's; winds bend %.2f, lensing halos %.2f, Moster %.2f; X of the lone lenses 16, 50, 84 per cent %s" % (C["sky"]["near"], C["sky"]["en"], C["main"]["height"], C["lensing"]["height"], C["moster"]["height"], " ".join("%.0f" % x for x in C["sky"]["X"])))
    OUT[ft] = dict(word=W["main"], fragile=fr, Q=q, Qlaw=qL, Qlensing=row("lensing")[1], Qmoster=row("moster")[1], z=z, shares=s, eshares=es)
sys.path.insert(0, os.path.join(D24, "CGS1_companions_by_gas_share")); import cgs1_lib as L; h = L.recipes(); P("\nX by star mass at the middle, gas-poor (x -0.3) and gas-rich (x +0.3) share of gas, canonical; beside: cold over ordinary for halos by star mass (all their cold mass over stars + gas)")
P("  log stars |   gas/stars | Muratov, main | nothing back | Pandya | energy | halo lensing | halo Moster")
for m in (8.5, 9., 9.5, 10., 10.5, 11.):
    r = 10 ** float(L.MID_OF(m)); o = []
    for q in (r * 10 ** -.3, r, r * 10 ** .3): M = 10 ** m * (1 + q); o.append([X(10 ** m, q * 10 ** m, k, "canonical") for k in ("muratov", "muratov:1.0", "pandya", "energy")] + [L.X5 / (1 + L.X5) * 10 ** np.interp(m, *h["TAB"][k]) / M for k in ("lensing", "moster")])
    P("  %5.1f     | %5.2f       | %s" % (m, r, " | ".join("%4.0f %4.0f %4.0f" % tuple(x) for x in np.array(o).T)))
P("\n" + END); open(os.path.join(HERE, "sns1_word.out"), "w").write("\n".join(LG) + "\n"); json.dump(OUT, open(os.path.join(HERE, "sns1_word.json"), "w"), indent=1, default=float)
