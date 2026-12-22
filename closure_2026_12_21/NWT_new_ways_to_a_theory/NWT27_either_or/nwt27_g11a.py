#!/usr/bin/env python3
"""NWT27 step 1, row G11a: KRR B2_ISO1 (line 73.68; law alone 127.03 / 95.08) with the step at v_c applied to every body the harness builds
(lenses by histogram bin, neighbours, hosts). NWT7's nwt7_g11a.py is exec'd read-only up to its mode line (FREECOLD's harness inside).
    nice -n 10 python3 -B nwt27_g11a.py          -> nwt27_g11a.json / .out     (exit 0 iff the controls pass)
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math
HERE = os.path.dirname(os.path.abspath(__file__)); N7 = os.path.join(HERE, "..", "NWT7_capped_cold"); S7 = os.path.join(N7, "nwt7_g11a.py"); t = open(S7).read()
exec(compile(t[:t.index("mode = sys.argv[1]")].replace("HERE = os.path.dirname(os.path.abspath(__file__))", f"HERE = {N7!r}"), S7, "exec"), globals())
HERE = os.path.dirname(os.path.abspath(sys.argv[0])); VC = {"canonical": (250, 300, 353, 425, 500), "alt": (250, 300, 372, 425, 500)}; COLD = ("none", "core30", "core100", "core300")
vf = lambda Mb, a0: (G * Mb * MSUN * a0) ** 0.25 / 1e3
def M3_step(vc, cold, swap=False):
    LAW, DB = M3_arm("LAW" if cold == "none" else cold), M3_arm("DB")
    def M3(f_, Mb, z, *a, **k):
        a0 = A0[f_]
        if (vf(Mb, a0) < vc) != swap: return LAW(f_, Mb, z, *a, **k)
        full = DB(f_, Mb, z, *a, **k); return lambda r: full(r) - law(Mb, np.asarray(r, float), a0) + Mb          # Newton plus the share
    return M3
if __name__ == "__main__":
    i0 = len(NS0["OUT"]); RES = dict(arms={}); REF = {"canonical": 199.11175882823207, "alt": 195.8266541520}; ST = json.load(open(os.path.join(N7, "nwt7_g11a.json")))["arms"]
    BI, LM = NS["BINS"], NS["HC"]; P("NWT27 G11a. Information only; footings never pooled.")
    for f in FOOTS:
        a0 = A0[f]; P(f"[{f}] law speeds: " + "; ".join(f"bin {i+1}: median lens {vf(10**(b['lmG_med']+.095), a0):.0f}, share of lenses above 250 / 212 km/s {sum(b['h'][t_][0][vf(10**(LM+.095+(.15 if t_ else 0)), a0)>=250].sum() for t_ in (0,1)):.4f} / {sum(b['h'][t_][0][vf(10**(LM+.095+(.15 if t_ else 0)), a0)>=212.5].sum() for t_ in (0,1)):.3f}, host {vf(3*10**(b['lmG_med']+.095+b['fe']*.15), a0):.0f}" for i, b in enumerate(BI)) + f"; heaviest neighbour bin {vf(NS['MJ'].max()*10**.17, a0):.0f}")
    def run(tag, M3s):
        for f in FOOTS:
            vec_ = vec(build(f, M3s[f])); g = g_krr(vec_); gr = g_raw(vec_); RES["arms"].setdefault(tag, {})[f] = dict(krr=float(g["chi2"]), raw=float(gr["chi2"]), logA={q: float(g[q]["logA"]) for q in GROUPS}, nsig={q: float(g[q]["nsig"]) for q in GROUPS})
            P(f"  {tag:14s} [{f:9s}] KRR {g['chi2']:8.2f} raw {gr['chi2']:7.2f} | " + " ".join(f"{q} {g[q]['logA']:+.3f}({g[q]['nsig']:+.1f})" for q in GROUPS))
    for c in COLD:
        s = "LAW" if c == "none" else c; run(f"inf|{c}", {f: M3_step(1e9, c) for f in FOOTS})
        for f in FOOTS: v = RES["arms"][f"inf|{c}"][f]; check(f"vc_inf_{c}|{f}", abs(v["krr"] / ST[s][f]["krr"] - 1) < 1e-9, f"{v['krr']:.4f} vs NWT7 {ST[s][f]['krr']:.4f}", "rel 1e-9")
        for i in range(5): run(f"{i}|{c}", {f: M3_step(VC[f][i], c) for f in FOOTS})
    run("zero|none", {f: M3_step(0, "none") for f in FOOTS}); run("212|none", {f: M3_step(212, "none") for f in FOOTS}); run("212|core100", {f: M3_step(212, "core100") for f in FOOTS})
    for c in ("none", "core100"): run(f"swap2|{c}", {f: M3_step(VC[f][2], c, swap=True) for f in FOOTS})
    ok = all(v["pass_"] for k, v in NS0["CHECKS"].items() if k.startswith("vc_inf")); RES["controls_ok"] = ok; RES["VC"] = VC
    json.dump(RES, open(os.path.join(HERE, "nwt27_g11a.json"), "w"), indent=0, default=float); open(os.path.join(HERE, "nwt27_g11a.out"), "w").write("\n".join(NS0["OUT"][i0:]) + "\n"); sys.exit(0 if ok else 1)
