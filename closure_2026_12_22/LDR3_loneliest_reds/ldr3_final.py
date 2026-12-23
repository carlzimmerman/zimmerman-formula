#!/usr/bin/env python3
"""LDR3 the final look by the rule of A2 to A4: the law (b = 0, one level) must be ahead by 9 of EVERY one of thirteen halo relations, whose level carries an error of 0.40. python3 -B ldr3_final.py <BCD (test) | BCDE> -> ldr3_final_<names>.out/.json. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing"""
import sys; import ldr3_judge as J, ldr3_fair as F; from ldr3_fc3 import *; SL = .40; T = lambda r: "_" + r.replace(" ", "_"); R = lambda n, t: json.load(open(os.path.join(T3, f"line_real_{n}{t}.json")))
if __name__ == "__main__":
    NM = tuple(sys.argv[1]); NEW = [n for n in NM if n in "DE"]; O = []; P = lambda s="": (print(s, flush=True), O.append(s)); K = json.load(open(os.path.join(T3, "ka.json"))); KW, mem = {}, {}
    def sl(n, f, no="0"): k = (n, f, no, str(KW)); return mem.setdefault(k, J.simline("D" if n == "E" else n, f, no, **KW))
    F.simline = sl; alln = lambda t: {n: t for n in NM}; sim = lambda r: (r, alln(T(r)), dict(tag=T(r)), {})
    ROWS = [("main", alln(""), {}, {})] + [sim(r) for r in ("each pair once", "30 to 200 kpc", "75 to 300 kpc", "no hot gas", "gas as measured 0.45", "gas rising 0.3 to 1.5", "from 10.6 up")] + [(r, {n: T(r) if n in NEW else "" for n in NM}, {}, {}) for r in ("redshift errors 10", "redshift errors 35")] + [(f"new ones: hosts of {x} only", {n: f"_hosts_of_{x}" if n in NEW else "" for n in NM}, {}, {}) for x in "AB"] + [(r, alln(T(r)), {}, {}) for r in ("nearer hosts", "farther hosts")] + [("masses with drift", {n: "" if n == "C" else "_masses_with_drift" for n in NM}, {}, {})] + [("halos at 3,000 square degrees", alln(""), dict(ar="3000"), {}), ("halos quenched below -10.8", alln(""), dict(cut="-10.8"), {}), ("halos quenched below -11.3", alln(""), dict(cut="-11.3"), {}), ("halos at 0 dex only", alln(""), {}, dict(no=("0",))), ("halos at 0.1 dex only", alln(""), {}, dict(no=("0.1",))), ("halos with 0.2 dex more noise too", alln(""), {}, dict(no=("0", "0.1", "0.2")))]
    def get(names, f):
        y, C, inf = {}, {}, []
        for n in NM: q = np.array(R(n, "")[f]); inf.append(np.array(K[n])[1, 1] / q[1:, 1].var())
        for n, t in names.items(): q = np.array(R(n, t)[f]); B = np.cov(q[1:].T); y[n] = q[0]; C[n] = np.array(K[n]) * max(1., B[1, 1] / np.array(K[n])[1, 1]) if n in K and not t else B * max(1., np.mean(inf))
        return y, C
    def judge13(y, C, f, sl_=SL, no=("0", "0.1")):
        r = {s: fair(y, C, f, sh=0., sl=sl_, line=l, no=no) for s, l in SRC.items()}      # 0.2 dex takes the shift of the 0.1 dex column
        D = {s: j["D"] for s, j in r.items()}; w = min(D, key=D.get); pl = r[w]["pl"]; ph = max(j["ph"] for j in r.values()); word = "NEITHER" if pl < .01 and ph < .01 else "ONE CURVE OF THE LAW" if D[w] >= 9 and pl > .01 else "ORDINARY HALOS' LINE" if any(j["D"] <= -9 and j["ph"] > .01 for j in r.values()) else "CANNOT TELL"
        return dict(word=word, least=D[w], against=w, law=r[w]["law"], pl=pl, level=r[w]["level"], ph=ph, UM=D["UniverseMachine"], beat=sum(d >= 9 for d in D.values()), ahead=sum(d > 0 for d in D.values()), all=D)
    P(__doc__.split("python3")[0]); out = {}
    for f in FT:
        P(f"[{f}]"); y, C = get(alln(""), f)
        for n in NM: r = R(n, ""); P(f"  sample {n}: hosts {r['hosts']:,}, pairs {r['pairs']:,}: level {np.exp(y[n][0]):.2f} (+- {C[n][0, 0] ** .5:.2f} in ln), slope {y[n][1]:+.2f} +- {C[n][1, 1] ** .5:.2f}; by star mass " + "  ".join(f"{q:.2f} ({e:.2f}) {i[1]}" for (q, e), i in zip(r["bins " + f], r["info"])))
        W = np.array([1 / C[n][1, 1] for n in NM]); P(f"  slope of all: {np.dot(W, [y[n][1] for n in NM]) / W.sum():+.2f} +- {W.sum() ** -.5:.2f}; simulated halos " + ", ".join(f"{n} {sl(n, f, '0')[0][1]:+.2f} / {sl(n, f, '0.1')[0][1]:+.2f}" for n in NM)); base = None; fr = []
        for lab, names, kw, jk in ROWS:
            try: y, C = get(names, f); KW.clear(); KW.update(kw); j = judge13(y, C, f, **jk)
            except FileNotFoundError as e: P(f"  {lab:34s} not run ({os.path.basename(e.filename)})"); KW.clear(); continue
            KW.clear(); base = base or j["word"]; out[f"{f}|{lab}"] = j; fr += [lab] if j["word"] != base else []; W = [1 / C[n][1, 1] for n in names]; P(f"  {lab:34s} {j['word']:22s} least lead {j['least']:+6.1f} ({j['against']}, best halo p {j['ph']:.3f})  over UniverseMachine {j['UM']:+6.1f}  beats {j['beat']:2d}, ahead of {j['ahead']:2d}; law {j['law']:5.1f} (p {j['pl']:.3f}) at {j['level']:.2f}; slope {np.dot(W, [y[n][1] for n in names]) / sum(W):+.2f}")
        P(f"  WORD [{f}]: {base}" + (f"  [FRAGILE: {', '.join(fr)}]" if fr else "  [no row changes it]")); P("  leads: " + ", ".join(f"{s} {d:+.1f}" for s, d in out[f"{f}|main"]["all"].items()))
        for lab, nn in [(f"{n} alone", (n,)) for n in NM] + ([("new ones, D and E", ("D", "E"))] if "E" in NM else []): y, C = get({n: "" for n in nn}, f); j = judge13(y, C, f); P(f"  beside: {lab:26s} {j['word']:22s} least lead {j['least']:+6.1f} ({j['against']}), over UniverseMachine {j['UM']:+6.1f}; law p {j['pl']:.3f} at {j['level']:.2f}")
        y, C = get(alln(""), f); j = judge13(y, C, f, .15); u = fair(y, C, f, cut=0., sh=0., sl=SA); P(f"  beside: level error 0.15 (A2) {j['word']} least {j['least']:+.1f}; frozen rule, one simulation: {u['word']} {u['D']:+.1f}")
    open(os.path.join(H3, f"ldr3_final_{''.join(NM)}.out"), "w").write("\n".join(O) + "\n"); json.dump(out, open(os.path.join(H3, f"ldr3_final_{''.join(NM)}.json"), "w"))
