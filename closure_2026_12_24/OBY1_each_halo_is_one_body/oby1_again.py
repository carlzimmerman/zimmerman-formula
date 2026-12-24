"""OBY1, addendum A: question 1 again in HOP1's mended satellite program (hop1_sim.c after its D7, read only). Own push; the satellite's charge meets the host's loose charge only; inside its own push none goes over.
  python3 -W ignore -B oby1_again.py run <set,set> N [foot,foot] -> _external_data/oby1/again_<foot>_<set>.jsonl      python3 -W ignore -B oby1_again.py grade -> oby1_again.out / .json
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys, json, time, subprocess; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); HOP = os.path.join(HERE, "..", "HOP1_each_halo_its_own_push"); sys.path[:0] = [HERE, HOP]
import oby1_hold as y1; import hop1_sat as h; import numpy as np; from concurrent.futures import ProcessPoolExecutor, as_completed
b, o = h.b, h.o; b.body = y1.BODY; GIFT = y1.GIFT; E = os.path.join(HERE, "..", "..", "_external_data", "oby1"); os.makedirs(E, exist_ok=True); h.BIN = E + "/sim_d7"; FT = ("canonical", "alt")
SETS = dict(empty1=dict(host="none"), empty2=dict(host="none", seed=2), main={}, sabotage=dict(host="all", keep=0.), a_gift=dict(gift=1), d_seed=dict(seed=2), e_twice=dict(times=2.), i_over=dict(keep=0.), h_eight=dict(T=8., N=1000), b_all_keep=dict(host="all"))
NAME = dict(a_gift="(a) the measured weight as a gift", d_seed="(d) another seed", e_twice="(e) twice the loose charge", i_over="(i) going over allowed inside its own push", h_eight="(h) inside for 8 billion years", b_all_keep="beside: all of the host's charge touches, none goes over from inside")
def pth(f, s): return E + "/again_%s_%s.jsonl" % (f, s)
def load(f, s): return {json.loads(l)["name"]: json.loads(l) for l in open(pth(f, s))} if os.path.exists(pth(f, s)) else {}
def one(a):
    f, s, i = a; z = o.satellites()[i]; k = SETS[s]; H = o.Host(f); w = k.get("host", "loose"); t0 = time.time(); r0, d0 = H.r, H.rho.copy()
    if w == "loose": A = y1.loose(f) * k.get("times", 1.); rho = lambda r, age: y1.dens(A, r, age); H.rho = np.mean([rho(H.r, q) for q in np.arange(0, 6.01, .25)], 0)
    else: rho = lambda r, age: np.interp(r, r0, d0, right=0.)
    q = y1.path(z, H, rho, k.get("T"))
    if q is None: return a, dict(name=z["name"], broken=False, kind="not touched")
    tab, m, T, kind, near = q; hh = np.linalg.norm(tab[:, 8:11], axis=1); I = (H.r > 10) & (H.gc > 0); r = np.where(hh > 0, np.interp(-hh, -H.gc[I], H.r[I]), H.edge); y = np.concatenate([np.cumsum((.5 * (H.gc[1:] + H.gc[:-1]) * np.diff(H.r))[::-1])[::-1], [0]]); t = np.c_[tab, np.interp(r, H.r, y)]
    if w == "none": t[:, 1] = 0; t[:, 5:] = 0
    b.gift = GIFT if k.get("gift") else (lambda *x: h.A0[f]); d = h.body(z["Ms"], z["Rh"], z["sig"], t, f, N=k.get("N", 2000), seed=k.get("seed", 1), keep=k.get("keep", 1.), uh=1.1 * np.sqrt(h.G * 6.6e10 * h.A0[f]))
    d.update(name=z["name"], kind=kind, met=m, gyr=T, near=near, sec=time.time() - t0, broken=bool(b.broken(d, d["start"]))); return a, {x: float("%.5g" % v) if isinstance(v, float) else v for x, v in d.items()}
if __name__ == "__main__":
    Z = [z["name"] for z in o.satellites()]
    if sys.argv[1] == "run":
        if not os.path.exists(h.BIN): subprocess.run(["cc", "-O3", "-march=native", "-Wno-unused-result", "-o", h.BIN, HOP + "/hop1_sim.c", "-lm"], check=True)
        J = [(f, s, i) for s in sys.argv[2].split(",") for f in (sys.argv[4].split(",") if len(sys.argv) > 4 else FT) for i, n in enumerate(Z) if n not in load(f, s)]; t = time.time()
        with ProcessPoolExecutor(int(sys.argv[3])) as ex:
            for g in as_completed([ex.submit(one, j) for j in J]):
                (f, s, i), r = g.result()
                with open(pth(f, s), "a") as w: w.write(json.dumps(r) + "\n")
        print("done %d runs in %.0f s" % (len(J), time.time() - t)); sys.exit()
    L, OUT = [], {}
    def P(s=""): print(s, flush=True); L.append(s)
    P("OBY1, addendum A: a settled halo is one body. HOP1's mended program; the satellite's charge meets the host's loose charge only")
    for f in FT:
        e1, e2, m, sb, e8 = (load(f, s) for s in ("empty1", "empty2", "main", "sabotage", "h_eight")); out = [n for n in Z if e1.get(n, {}).get("broken") or e2.get(n, {}).get("broken")]; C = [n for n in Z if n not in out]
        cnt = lambda q: [n for n in C if q.get(n, {}).get("broken")]
        def word(q, early=None): c = len(cnt(q)); return "BREAK" if c >= 5 and c >= len(C) / 4 else "STRAIN" if c >= 2 or (early and len(cnt(early)) >= len(C) / 2) else "ALLOW"
        P("\n%s: alone, broken with seed 1 (%d run) or 2 (%d run), left out: %s; counted %d" % (f, len(e1), len(e2), ", ".join(out) or "none", len(C)))
        ok = len(e1) == len(e2) == len(sb) == len(Z) and len(out) <= 4 and word(sb) != "ALLOW"; P("  %s  sabotage, all of the host's charge touches and may go over (%d run): broken %d, %s" % ("PASS" if ok else "FAIL or not all run", len(sb), len(cnt(sb)), word(sb)))
        P("  main (%d run): broken %d of %d: %s; inside for 8 billion years (%d run): %d (%s)" % (len(m), len(cnt(m)), len(C), ", ".join(cnt(m)) or "none", len(e8), len(cnt(e8)), ", ".join(cnt(e8)) or "none"))
        v = word(m, e8 if len(e8) == len(Z) else None); fr = []
        for s, nm in NAME.items():
            q = load(f, s)
            if len(q) < len(Z): P("  %-66s %d of %d run" % (nm, len(q), len(Z))); continue
            x = word(q, e8 if s != "h_eight" else None) if s != "h_eight" else "%d of %d" % (len(cnt(q)), len(C)); t = s[0] in "adei" and x != v; fr += [nm] * t; P("  %-66s broken %d: %s%s; %s" % (nm, len(cnt(q)), x, ", TURNS IT" if t else "", ", ".join(cnt(q)) or "none"))
        w = v if ok and len(m) == len(Z) else "NOT EVALUABLE or not all run"; P("  WORD, the satellites, %s: %s%s, one program" % (f, w, ", FRAGILE (%s)" % "; ".join(fr) if fr else ""))
        P("  size over start / spread over start / own charge kept: " + "; ".join("%s %.2f %.2f %.2f" % (n, m[n]["size"], m[n]["sig"] / m[n]["start"], m[n]["own"]) for n in Z if "size" in m.get(n, {}))); OUT[f] = dict(word=w, fragile=fr, broken=cnt(m), left_out=out, counted=len(C))
    P("\nOBY1 addendum A; information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled"); open(HERE + "/oby1_again.out", "w").write("\n".join(L) + "\n"); json.dump(OUT, open(HERE + "/oby1_again.json", "w"), indent=0)
