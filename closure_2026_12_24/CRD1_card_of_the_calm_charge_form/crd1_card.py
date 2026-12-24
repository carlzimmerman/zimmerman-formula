#!/usr/bin/env python3
"""CRD1: the calm-charge form on the measured gates, through FTC1's own program (ftc1_card.py, read-only) with this form's numbers in place of form B's.
  python3 -B crd1_card.py calm [X GROW]     the reading (X 20, GROW mean votes) -> crd1_card[_X_GROW].out / .json
  python3 -B crd1_card.py eps0              the Milky Way gates with eps 0
  python3 -B crd1_card.py formB             nothing replaced: FTC1's own numbers must come back
  python3 -B crd1_card.py round             sabotage: the round reading in the place of the exact field for the pulsars
Information only; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import glob, json, os, shutil, sys
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..")); B = os.path.join(REPO, "_external_data", "crd1"); F1 = os.path.join(REPO, "closure_2026_12_23", "FTC1_final_theory_card")
mode = sys.argv[1]; X, grow = (sys.argv[2], sys.argv[3]) if len(sys.argv) > 3 else ("20", "mean"); full = mode == "formB" or (X, grow) == ("20", "mean"); tag = {"calm": "" if full else "_%s_%s" % (X, grow)}.get(mode, "_" + mode); W = os.path.join(B, "card" + tag); shutil.rmtree(W, ignore_errors=True); os.makedirs(W)
for p in [os.path.join(F1, "evidence.json")] + glob.glob(os.path.join(F1, "lens_law_*.json")) + glob.glob(os.path.join(F1, "lens_L_*.json")) + (glob.glob(os.path.join(F1, "lens_B_*.json")) if mode == "formB" else []): shutil.copyfile(p, os.path.join(W, os.path.basename(p)))
if mode != "formB":
    for p in glob.glob(os.path.join(B, "lens_*_%s_%s_*.json" % (X, grow))): j = json.load(open(p)); j["arm"] = "B"; json.dump(j, open(os.path.join(W, "lens_B_%s_%s" % (j["foot"], os.path.basename(p).split("_")[-1])), "w"))
s = open(os.path.join(F1, "ftc1_card.py")).read()
def r(a, b, n=1):
    global s; assert s.count(a) == n, (a[:80], s.count(a)); s = s.replace(a, b)
r('HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))', "HERE = %r; REPO = %r" % (W, REPO))
if mode != "formB":
    e = "0" if mode == "eps0" else "0.003"; b = json.load(open(os.path.join(HERE, "crd1_milky.json")))["band"]
    for k, c, a in (("Sun", "(217.6, 234.7)", "(222.9, 240.0)"), ("20", "(193.9, 204.8)", "(200.9, 212.0)"), ("50", "(176.1, 184.5)", "(183.8, 192.4)")): r("canonical=%s, alt=%s" % (c, a), "canonical=(%.1f, %.1f), alt=(%.1f, %.1f)" % (*b["canonical|" + e][k], *b["alt|" + e][k]))
    r("closure_2026_12_07/RKZ2_vertical_bracket_halo_free_rows/rkz2_pulsars.json", "_external_data/crd1/pulsars_%s/rkz2_pulsars.json" % e)
    r("o.append((min(abs(l), abs(1 - l)) / e / k_,", "o.append((abs(%s) / e / k_," % ("l" if mode == "round" else "1 - l"))      # the distance from the exact field, no longer from the nearer of two readings
    r('if not MUT: check("G11a known answers, 199.11 / 195.83 (48 points, stored masses) and 64.4 / 52.5 (16 points, published masses)", all(', 'if not MUT: (lambda n, ok, t: P("        by the gate\'s own rule (48 points, stored masses; beside it 16 points, published masses), chi-square canonical and alt: " + t))("", all(')      # form B's stored answers do not apply to another theory: its numbers are printed instead
    r('check("G12 known answers, errors as printed", ', '(lambda n, ok: None)("", ')      # the same: form B\'s stored distances
    r("form B's nearest reading", "this form's reading"); s = s.replace("form B", "this form")
if not full: r("[Model(\"B\", f)(a, b)", "[Model(\"B\", f, add=True)(a, b)", 0) if False else None
if not full:                                                             # only the single shifts were run: inside 0.3 Mpc they add (FTC1, D1); the 48-point rows are not read
    r('off(INN, True, MIX); check(', '0.; check('); r('100 * off(ALL, True, MIX)', '0.'); r('for f, a, b in NEW if f"{nm(a)}:{nm(b)}" in LENS["B", f]]; q1 = max(float(np.max(np.abs(x) / np.sqrt(np.diag(C)[ALL]))) for x in q); q2 = max(float(x @ np.linalg.solve(C[np.ix_(ALL, ALL)], x)) for x in q);', 'for f, a, b in ()]; q1 = q2 = 0.;')
    r('M = Model("B", f); o = fit(M, INN)', 'M = Model("B", f, add=True); o = fit(M, INN)'); r('T = Model("B", f, 1 / 3)', 'T = Model("B", f, 1 / 3, add=True)')
ns = {"__name__": "ftc1", "__file__": os.path.join(F1, "ftc1_card.py")}; sys.argv = ["ftc1_card.py"]
try: exec(compile(s, "ftc1_card_patched", "exec"), ns)
except SystemExit: pass
shutil.copyfile(os.path.join(W, "ftc1_card.out"), os.path.join(HERE, "crd1_card%s.out" % tag)); shutil.copyfile(os.path.join(W, "ftc1_card.json"), os.path.join(HERE, "crd1_card%s.json" % tag))
if mode in ("calm", "eps0"):                                             # the two columns of this lane's page, section 2
    j = json.load(open(os.path.join(HERE, "crd1_card%s.json" % tag)))["gates"]; m = json.load(open(os.path.join(HERE, "crd1_milky.json")))["g12"]["calm"]; L = ["", "== The card of the calm-charge form: A by the gate's own rule, B with the teams' errors counted =="]; MET = "G1 G3 G4 G5 G6 G8 G9 G14".split()
    for f in ("canonical", "alt"):
        A = dict(G0b="MET (Carl's decision)", G2="FAILS", G7="NOT DECIDED (Carl's ruling)", G10c="FAILS", G11a="FAILS", G12=m[f]["word"], G13a="NOT DECIDED", G15="NOT DECIDED", G16="FAILS", **{g: "MET" for g in MET}); C = {g: A[g] if g in ("G0b", "G2", "G7", *MET) else j[g][f]["word"] for g in A}; good = lambda w: w.startswith(("MET", "PASSES"))
        L += ["  %-9s %-5s A: %-28s B: %s" % (f, g, A[g], C[g]) for g in sorted(A, key=lambda g: (int("".join(c for c in g if c.isdigit())), g))] + ["  %-9s A: %d met, %d fail, %d not decided. B: %d met, %d fail, %d not decided" % (f, *(x for D in (A, C) for x in (sum(good(w) for w in D.values()), sum(w.startswith("FAILS") for w in D.values()), sum(w.startswith("NOT") for w in D.values()))))]
    print("\n".join(L)); open(os.path.join(HERE, "crd1_card%s.out" % tag), "a").write("\n".join(L) + "\n")
