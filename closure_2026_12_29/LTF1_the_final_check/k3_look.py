"""LTF1: why known answer K3 is not met. Both programs without meetings at other settings; no run of the vote is read.   python3 -W ignore -B k3_look.py first|second GAL ORB DRAW NAME key=value ...   (first: L=6; second: lm, nth, ns, dt)
python3 -W ignore -B k3_look.py show"""
import os, sys, json, math, glob; sys.dont_write_bytecode = True; ME = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(ME)); X = ROOT + "/_external_data/ltf1"
def inner(z): return [math.log10(e["all"][0] if "all" in e else sum(e[k][0] for k in ("stars", "g", "c", "b"))) for e in z["out"]]
if sys.argv[1] == "show":
    T = {}
    for p in glob.glob(X + "/k3/*.json") + glob.glob(X + "/first/*.json") + glob.glob(X + "/runs/*_nomeet.json"):
        z = json.load(open(p)); n = z.get("name") or ("first, l 4 (K3)" if "/first/" in p else "second, l 6 (K3)"); T.setdefault((z["gal"], n), {})[z["orb"], z["draw"]] = inner(z)
    print("Inner mass without meetings, in the cluster less alone with the same draw, mean of the last five outputs, dex; draw by draw. In brackets the galaxy alone against its start")
    for (g, n), D in sorted(T.items()):
        m = lambda k: sum(D[k][-5:]) / 5; o = {}
        for (b, d) in sorted(D):
            if b != "alone" and ("alone", d) in D: o.setdefault(b, []).append(m((b, d)) - m(("alone", d)))
        print("  %s %-26s %s  (%s)" % (g, n, "; ".join("%s %s" % (b, " ".join("%+.3f" % q for q in v)) for b, v in o.items()), " ".join("%+.3f" % (m(k) - D[k][0]) for k in sorted(D) if k[0] == "alone")))
else:
    w, g, o, d, name = *sys.argv[1:4], int(sys.argv[4]), sys.argv[5]; k = {a.split("=")[0]: float(a.split("=")[1]) if "." in a else int(a.split("=")[1]) for a in sys.argv[6:]}; p = "%s/k3/%s_%s_%s_d%d_%s.json" % (X, w, g, o, d, name)
    if not os.path.exists(p):
        if w == "first":
            sys.path.insert(0, ROOT + "/closure_2026_12_29/LTS3_a_bit_belongs_to_the_halo_that_holds_it"); import lts3; n = lts3.load(False, "first"); n["BOX"] = X + "/k3/raw"; os.makedirs(n["BOX"], exist_ok=True); z = n["one"]("P", g, o, 80000, tag="_%s_d%d" % (name, d), draw=d, meets=False, **k)
        else:
            import second; q = {a: k.pop(a) for a in ("lm", "nth", "ns") if a in k}; z = second.run("P", g, o, 80000, d, nomeet=True, say=False, grid=q, **k)
        z = dict(z, name="%s, %s" % (w, name)); json.dump(z, open(p + ".part", "w")); os.replace(p + ".part", p); print(os.path.basename(p), "%.0f s" % z["sec"], flush=True)
