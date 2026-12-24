"""OWH1: the satellites when calm charge pushes and touches only charge of its own halo (FROZEN_CRITERIA.md section 4). OBY1's addendum A with one change: the wind is the Galaxy's unattached charge only. HOP1's mended program, read only.
  python3 -W ignore -B owh1.py run <set,set> N [foot,foot] -> _external_data/owh1/<foot>_<set>.jsonl      python3 -W ignore -B owh1.py grade -> owh1.out / .json
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys, json, time, re, math; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE, os.path.join(HERE, "..", "OBY1_each_halo_is_one_body")]
import oby1_again as g; import numpy as np; from concurrent.futures import ProcessPoolExecutor, as_completed
h, b, o, y1, FT = g.h, g.b, g.o, g.y1, g.FT; ROOT = os.path.join(HERE, "..", "..", "_external_data"); E = os.path.join(ROOT, "owh1"); os.makedirs(E, exist_ok=True)
SETS = dict(empty1=dict(alone=1), empty2=dict(alone=1, seed=2), main={}, d_seed=dict(seed=2), a_gift=dict(gift=1), t_ten=dict(times=5.), h_eight=dict(T=8., N=1000)); NAME = dict(t_ten="ten times the unattached charge of the runs", d_seed="another seed", a_gift="the measured weight as a gift", h_eight="inside for 8 billion years")
def share(f, _c={}):
    """HOP1's voting runs at 1e11 Msun: unattached over cold charge inside R/2 and from R/2 to R; the largest of twelve histories"""
    if f not in _c:
        def Mc(r): gn = 6.6743e-11 * 1e11 * 1.98847e30 / (r * 3.0857e19) ** 2; return ((gn * gn + 4 * gn * h_A0[f]) ** .5 - gn) / 2 / gn
        h_A0 = dict(canonical=9.3603e-11, alt=1.1312e-10); O = []
        for l in open(ROOT + "/hop1/gal_vote.txt"):
            t, ff, m, i, s = l.rstrip().split("|", 4)
            if ff == f and m == "1e11" and "loose=" in s: q = lambda k: float(re.search(r"\b%s=([-+.\de]+)" % k, s).group(1)); R = q("R"); O.append((q("looseh") / Mc(R / 2), (q("loose") - q("looseh")) / (Mc(R) - Mc(R / 2)), R))
        assert len(O) == 12; _c[f] = max(x[0] for x in O), max(x[1] for x in O), O[0][2]
    return _c[f]
def pth(f, s): return E + "/%s_%s.jsonl" % (f, s)
def load(f, s): return {json.loads(l)["name"]: json.loads(l) for l in open(pth(f, s))} if os.path.exists(pth(f, s)) else {}
def one(a):
    f, s, i = a; z = o.satellites()[i]; k = SETS[s]; H = o.Host(f); t0 = time.time(); s1, s2, R = share(f); Rh = R * (6.6e10 / 1e11) ** .5; w = 2. * k.get("times", 1.); r0 = H.r; d0 = H.rho * np.minimum(1., w * np.where(H.r < Rh / 2, s1, s2)); H.rho = d0.copy(); rho = lambda r, age: np.interp(r, r0, d0, right=0.)
    q = y1.path(z, H, rho, k.get("T"))
    if q is None: return a, dict(name=z["name"], broken=False, kind="not touched")
    tab, m, T, kind, near = q; hh = np.linalg.norm(tab[:, 8:11], axis=1); I = (H.r > 10) & (H.gc > 0); r = np.where(hh > 0, np.interp(-hh, -H.gc[I], H.r[I]), H.edge); y = np.concatenate([np.cumsum((.5 * (H.gc[1:] + H.gc[:-1]) * np.diff(H.r))[::-1])[::-1], [0]]); t = np.c_[tab, np.interp(r, H.r, y)]
    if k.get("alone"): t[:, 1] = 0; t[:, 5:] = 0      # DEPARTURES D1: nothing around it, for the time that this page's orbit has been inside
    b.gift = g.GIFT if k.get("gift") else (lambda *x: h.A0[f]); d = h.body(z["Ms"], z["Rh"], z["sig"], t, f, N=k.get("N", 2000), seed=k.get("seed", 1), keep=1., uh=1.1 * np.sqrt(h.G * 6.6e10 * h.A0[f]))
    d.update(name=z["name"], kind=kind, met=m, gyr=T, near=near, sec=time.time() - t0, broken=bool(b.broken(d, d["start"]))); return a, {x: float("%.5g" % v) if isinstance(v, float) else v for x, v in d.items()}
if __name__ == "__main__":
    Z = [z["name"] for z in o.satellites()]
    if sys.argv[1] == "run":
        J = [(f, s, i) for s in sys.argv[2].split(",") for f in (sys.argv[4].split(",") if len(sys.argv) > 4 else FT) for i, n in enumerate(Z) if n not in load(f, s)]; t = time.time()
        with ProcessPoolExecutor(int(sys.argv[3])) as ex:
            for x in as_completed([ex.submit(one, j) for j in J]):
                (f, s, i), r = x.result()
                with open(pth(f, s), "a") as w: w.write(json.dumps(r) + "\n")
        print("done %d runs in %.0f s" % (len(J), time.time() - t)); sys.exit()
    L, OUT = [], {}
    def P(s=""): print(s, flush=True); L.append(s)
    P("OWH1: calm charge pushes and touches only charge of its own halo. The satellites; HOP1's mended program; wind: the Galaxy's unattached charge")
    for f in FT:
        e1, e2, sb, m, e8 = load(f, "empty1"), load(f, "empty2"), g.load(f, "sabotage"), load(f, "main"), load(f, "h_eight"); out = [n for n in Z if e1.get(n, {}).get("broken") or e2.get(n, {}).get("broken")]; C = [n for n in Z if n not in out]; cnt = lambda q: [n for n in C if q.get(n, {}).get("broken")]; fat = lambda q: [n for n in C if "sig" in q.get(n, {}) and not q[n]["broken"] and q[n]["sig"] > q[n]["start"] / .6]
        def word(q): c = len(cnt(q)); return "BREAK" if c >= 5 and c >= len(C) / 4 else "STRAIN" if c >= 2 or len(cnt(e8)) >= len(C) / 2 else "ALLOW"
        ok = len(e1) == len(e2) == len(sb) == len(Z) and len(out) <= 4 and word(sb) != "ALLOW"
        P("\n%s: unattached over cold charge, largest of twelve, inside R/2 %.3f, outside %.3f (doubled in the vote); left out, broken with nothing around them (%d and %d run): %s; counted %d" % ((f,) + share(f)[:2] + (len(e1), len(e2), ", ".join(out) or "none", len(C))))
        P("  %s  sabotage of OBY1's addendum A, all of the host's charge touches and may take it over (%d run): broken %d, %s" % ("PASS" if ok else "NOT ALL RUN or FAIL", len(sb), len(cnt(sb)), word(sb))); v = word(m); fr = []
        P("  main (%d run): broken %d of %d (%s): %s; too heavy, spread over 1.67 of the start: %s" % (len(m), len(cnt(m)), len(C), ", ".join(cnt(m)) or "none", v, ", ".join(fat(m)) or "none"))
        for s, nm in NAME.items():
            q = load(f, s)
            if len(q) < len(Z): P("  %-46s %d of %d run" % (nm, len(q), len(Z))); continue
            x = word(q) if s != "h_eight" else "counts in the word"; t = s != "h_eight" and x != v; fr += [nm] * t; P("  %-46s broken %d (%s): %s%s; too heavy: %s" % (nm, len(cnt(q)), ", ".join(cnt(q)) or "none", x, ", TURNS IT" if t else "", ", ".join(fat(q)) or "none"))
        W = {"ALLOW": "ONE RULE EASES ALL THREE", "STRAIN": "EASES TWO", "BREAK": "NO BETTER"}[v] if ok and len(m) == len(e8) == len(Z) else "NOT EVALUABLE or not all run"; P("  WORD %s: %s (satellites %s)%s, one program" % (f, W, v, ", FRAGILE (%s)" % "; ".join(fr) if fr else "")); P("  but the page's section 6 shuts the rule: HOP3 addendum B, two halos that merge under it do not become one")
        a = [m[n] for n in C if "size" in m.get(n, {})]; P("  size over start %.2f to %.2f, middle %.2f; spread over start %.2f to %.2f; own charge kept %.2f to %.2f" % (min(x["size"] for x in a), max(x["size"] for x in a), np.median([x["size"] for x in a]), min(x["sig"] / x["start"] for x in a), max(x["sig"] / x["start"] for x in a), min(x["own"] for x in a), max(x["own"] for x in a))); OUT[f] = dict(word=W, satellites=v, fragile=fr, broken=cnt(m), heavy=fat(m), left_out=out)
    P("\nOWH1; information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled"); open(HERE + "/owh1.out", "w").write("\n".join(L) + "\n"); json.dump(OUT, open(HERE + "/owh1.json", "w"), indent=0)
