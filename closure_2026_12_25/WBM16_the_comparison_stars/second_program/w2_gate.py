"""WBM16 second program, step 3: gates G1, G2, G3. Ends with an error (and so stops the chain) if G1 or G2 fails.   -> gates.json (large folder)
In the dry run also: my D on WBM15's stars against the older second program's."""
from w2_lib import *
from w2_world import *
Q = Sample(); S, T, C = Q.S, Q.T, Q.C; J = {}; f = Q.f
say("field stars read %d (%d on no list), teachers %d, our pairs with both stars %d" % (len(f), len(Q.nol), len(Q.t), len(Q.i))); say("field stars left out (under 20 visits or none):", int((~Q.have).sum()))
pm = T["base|pm"]; d = np.abs(np.r_[(pm[f, 0] - C["pmra"][f]) / C["pmra_error"][f], (pm[f, 1] - C["pmdec"][f]) / C["pmdec_error"][f]]); J["G1"] = bool(np.nanmedian(d) < .5); say("G1 middle difference from Gaia's own motions, in errors: %.3f (line 0.5) %s" % (np.nanmedian(d), "PASS" if J["G1"] else "FAIL"))
k = Q.k["base"][0]; J["G2"] = bool(k.min() > .8 and k.max() < 3); say("G2 noise factors in ten bins:", np.round(k, 3), "PASS" if J["G2"] else "FAIL"); say("   pair stars, own bins:", np.round(Q.k["base"][1], 3)); say("   halves, field:", np.round(Q.kh["base"][0], 3))
D = T["base|Dn"]; a = Q.t[Q.tk == 1]; s = (D[a] > LINE).mean(); J["G3"] = bool(s >= .7); say("G3 of %d teachers with an acceleration bend: %.3f (line 0.70) %s" % (len(a), s, "PASS" if J["G3"] else "FAIL, no word in part 3"))
json.dump(J, open(os.path.join(OUT, "gates.json"), "w"))
if MODE == "dry":
    old = D_old(S.ids); q = Q.p; o, n = old[q], D[q]; h = (o > LINE), (n > LINE); say("\nmy D against the older second program's, %d stars: correlation of the logarithms above 4: %.4f; middle ratio %.3f; bend here %d, there %d, both %d" % (len(q), np.corrcoef(np.log(o[o > 4]), np.log(np.maximum(n[o > 4], .1)))[0, 1], np.median(n[o > 4] / o[o > 4]), h[1].sum(), h[0].sum(), (h[0] & h[1]).sum()))
    say("  steps of D, here / there", np.histogram(n, STEPS)[0], np.histogram(o, STEPS)[0]); r = T["base|firmn"][q]; say("  firm bends here", int(((n > LINE) & (r > FIRM)).sum())); bad = np.abs(np.log(n / o)) > .4; bad &= np.maximum(n, o) > LINE; say("  stars over the line in one of them and more than a factor 1.5 apart:", int(bad.sum()))
if not (J["G1"] and J["G2"]): say("STOP: G1 or G2 fails, there is no word at all"); sys.exit(3)
