"""FTC1 after the blind reader (DEPARTURES.md, D6 to D8): G13a with the error sizes that two later lanes measured for this very row, and G12 with two overlapping older curves as one vote.
  python3 -W ignore -B ftc1_after_blind.py | MUTATE   -> ftc1_after_blind.out / .json (MUTATE: the older, larger shear error put back; exit 1)
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, math, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); CLD = REPO + "/closure_2026_12_21/CLD_ten_cluster_doors"; MUT = "MUTATE" in sys.argv; LG = []
def P(s=""): print(s); LG.append(s)
card = json.load(open(HERE + "/ftc1_card.json")); S6, S7 = (json.load(open(CLD + "/" + d + "/shifts.json")) for d in ("CLD06_which_shear_scale", "CLD07_gas_in_light_clusters")); ROW = "KiDS outer, heavy"
word = lambda z: "PASSES WITH THE ERRORS COUNTED" if z <= 2 else "STRAINED" if z < 3 else "FAILS EVEN SO"
HV, HALO = {"0.672": (.101, .034), "0.686": (.127, .042)}, {"0.672": .069 - .095, "0.686": .086 - .107}   # the same numbers as ftc1_card.py
def heavy(h, model, tau, tel=0., cen=0.):
    v, s = HV[h]; g, k = S7[model][ROW][h], S6[model][ROW][h]; m = v + (HALO[h] if model == "lcdm" else 0) + g[0] + k[0] + cen; e = math.sqrt(s * s + g[1] ** 2 + k[1] ** 2 + tau ** 2 + tel ** 2); return m, e, m / e
tau = .059 if MUT else S6["terms"]["tau"][0]; cen = S6["terms"]["cen"][0]
P("== G13a with the sizes CLD06 and CLD07 measured: shear scale %.3f dex (the page had 0.059), gas of this row, sources hidden behind cluster galaxies ==" % tau); OUT = {}
for m, n in (("formb", "form B, against the floor of its rule 5"), ("lcdm", "ordinary halos")):
    a = [heavy(h, m, tau) for h in HV]; b = [heavy(h, m, tau, 1.15 * .020) for h in HV]; c = [heavy(h, m, tau, 1.15 * .020, cen) for h in HV]; w = word(max(x[2] for x in b)); OUT[m] = dict(z=[x[2] for x in a], z_tel=[x[2] for x in b], z_cen=[x[2] for x in c], word=w)
    P("  %s: %s errors; with the pointed telescopes' own 0.020 as well %s; with KiDS's own centre too %s -> %s" % (n, " / ".join("%+.3f +- %.3f, %.2f" % x for x in a), " / ".join("%.2f" % x[2] for x in b), " / ".join("%.2f" % x[2] for x in c), w))
k = [x * 1.0 for x in card["gates"]["G13a"]["canonical"]["z"]]; P("  the page's own sizes gave %.2f / %.2f" % tuple(k))
sys.path.insert(0, CLD); import cld_combine as CC
for m, n in (("formb", "form B"), ("lcdm", "ordinary halos")): r = [CC.run(m, "canonical", float(h)) for h in HV]; OUT[m]["p18"] = [x["p"] for x in r]; P("  all cluster rows together, every supported correction (CLD's headline), %s: chi-square %s, p %s" % (n, " / ".join("%.1f" % x["chi2"] for x in r), " / ".join("%.2f" % x["p"] for x in r)))
P("  By Carl's decision of 21 December the cold part is 5.41 times the gas and stars that FELL IN; the number above is the floor of that rule. A reading above the floor is allowed, and can never be a pass, because the gas that left is not measured.")
def pm(v):
    """Paule and Mandel: scatter s so that chi-square = n - 1"""
    f = lambda s: (lambda w: (sum(a * x[0] for a, x in zip(w, v)) / sum(w), 1 / math.sqrt(sum(w)), w))([1 / (x[1] ** 2 + s * s) for x in v]); q = lambda s: sum(a * (x[0] - f(s)[0]) ** 2 for a, x in zip(f(s)[2], v)); lo, hi = 0., 60.
    if q(0) > len(v) - 1:
        for _ in range(60): s = (lo + hi) / 2; lo, hi = (s, hi) if q(s) > len(v) - 1 else (lo, s)
    return f(hi if q(0) > len(v) - 1 else 0)[:2]
r = math.hypot; V = dict(Monari=(217.9, r(2.8, 3)), Dillamore=(214.9, 3.5), Eilers=(200.8, r(2.8, 7)), Ou=(204.3, r(1.7, 6.1))); TOP = dict(canonical=204.8, alt=212.0)
P("\n== G12 at 20 kpc: who votes =="); old = ((V["Eilers"][0] + V["Ou"][0]) / 2, r(2., 6.6))
for n, v in (("the page: four votes", list(V.values())), ("Eilers and Ou (one method, shared authors, both APOGEE giants) as one vote", [V["Monari"], V["Dillamore"], old]), ("only the newer of the two, Ou", [V["Monari"], V["Dillamore"], V["Ou"]]), ("Gaia DR4 teams alone", [V["Monari"], V["Dillamore"]])):
    a, e = pm(v); z = {f: max(0, a - TOP[f]) / e for f in TOP}; OUT["G12 " + n] = z; P("  %-75s %.1f +- %.1f: %.2f / %.2f errors above the band -> %s / %s" % (n, a, e, z["canonical"], z["alt"], word(z["canonical"]), word(z["alt"])))
P("  At 50 kpc the DR4 teams alone (DESI) fail form B on alt by 4.77 errors (ftc1_card.out), so with DR4 alone G12 fails on both footings.")
ok = OUT["formb"]["word"] == "STRAINED" and abs(OUT["G12 the page: four votes"]["canonical"] - card["gates"]["G12"]["canonical"]["z"]) < .02 and abs(OUT["formb"]["p18"][0] - .39) < .01
final = {f: {g: (x["word"] if isinstance(x, dict) else x) for g, x in ((g, card["gates"][g][f]) for g in card["gates"])} for f in TOP}
for f in TOP: final[f]["G13a"] = OUT["formb"]["word"]
P("\n== The card after the blind reader =="); 
for f in TOP:
    A = [g for g, w in final[f].items() if w.startswith("PASSES AS WRITTEN")]; B = [g for g, w in final[f].items() if w.startswith("PASSES WITH")]; C = [g for g, w in final[f].items() if not w.startswith("PASSES")]; P("  %s: as written %d; with the errors counted %d (%s); left %s" % (f, len(A), len(B), ", ".join(B), ", ".join("%s %s" % (g, final[f][g]) for g in C)))
P("  known answers and the word: %s" % ("PASS" if ok else "FAIL" + (" (the larger shear error was put back: caught)" if MUT else ""))); OUT["final"] = final
open(HERE + "/ftc1_after_blind%s.out" % ("_MUTATE" if MUT else ""), "w").write("\n".join(LG) + "\n")
if not MUT: json.dump(OUT, open(HERE + "/ftc1_after_blind.json", "w"), indent=1)
sys.exit(0 if ok else 1)
