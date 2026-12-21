#!/usr/bin/env python3
"""GDL1 V1-V3 (criteria section 4): the giants' speeds and the Cepheid gap with the measured h_nu.
  python3 -B gdl1_v.py CEP.csv BIAS.csv CEH1_GIANTS.npz      reads gdl1_data.json; ceh1.py is executed unedited. Adopts nothing. Footings never pooled."""
import json, math, os, sys
os.environ["CEH1_MUTATE"] = "PH"; here = os.path.dirname(os.path.abspath(__file__)); C1 = os.path.join(here, "..", "CEH1_high_outer_cepheids")
src = open(os.path.join(C1, "ceh1.py")).read(); a = src.split("\nT = cep_table(); base")[0]; b = src.split("# ---------------------------------------------------------------- giants\n")[1].split("    Gp, vr, det = gap(g, T, detail=True)")[0]; __file__ = os.path.join(C1, "ceh1.py")
exec(compile(a, "ceh1.py", "exec")); T = cep_table(); exec(compile(b, "ceh1.py", "exec")); LOG.clear(); BAD.clear(); from scipy.stats import chi2 as X2
J = json.load(open(os.path.join(here, "gdl1_data.json"))); K = json.load(open(os.path.join(C1, "ceh1.json"))); inv, ei = J["inv"], math.hypot(J["stat"], J["syst"]); H0 = h; R_ = {}; I3 = 1 / 3
say(f"GDL1 V. Information; adopts nothing. 1/h_nu = {inv:.3f} +- {ei:.3f} per kpc (h = {1 / inv:.2f} kpc); sigma_R scale {H0:.1f} kpc as in CEH1; Cepheids keep h_nu 3")
def gv(q, i, hs=None, tilt=1.0): return math.sqrt(max(q["vp2"] - q["vR2"] * (1 - q["R"] * i - q["R"] / (hs or H0)) - tilt * (q["vR2"] - q["vz2"]), 0))
W = lambda gg, a_, b_, extra=True: np.where((gg["R"] >= a_) & (gg["R"] < b_) & (abs(gg["az"]) < 30) & extra)[0]
def wed(gg, boot=False):
    o = []
    for key, (i, j) in cells(gg, T).items():
        if not (12 <= key[0] < 18 and -30 <= key[1] < 30): continue
        if boot: i, j = rng.choice(i, len(i)), rng.choice(j, len(j))
        f = fitbin(T, i, not boot); o.append((len(i), cvc(f, float(np.mean(T["R"][i]))), mom(gg, j)))
    return o
def G_(o, i, **k): n = sum(x[0] for x in o); return sum(x[0] * (x[1] - gv(x[2], i, **k)) for x in o) / n
o = wed(g); o9 = wed(GT[.94]); bs = [wed(g, True) for _ in range(100)]; q_ = [mom(g, W(g, a_, b_)) for a_, b_ in OUTB]; q9 = [mom(GT[.94], W(GT[.94], a_, b_)) for a_, b_ in OUTB]; sl = np.polyfit([q["R"] for q in q_], np.log([q["vR2"] for q in q_]), 1)[0]; hs = -1 / sl if abs(sl) > 1e-6 else 1e9
say(f"\n== V1 the wedge gap, 12-18 kpc, within 30 degrees ({len(o)} cells, {sum(x[0] for x in o)} Cepheids) =="); g3 = G_(o, I3); check(f"KA2 h_nu 3 returns CEH1's G ({g3:.3f} against 10.021)", abs(g3 - 10.0209) < .01); old = json.load(open(os.path.join(C1, "ceh1_posthoc2.json")))["hnu 1.5"][0]; check(f"KA2b both tracers at 1.5 return CEH1's scan ({sum(x[0] * (x[1] ** 2 + 0 - 0) ** .5 for x in o) / sum(x[0] for x in o) - sum(x[0] * gv(x[2], 1 / 1.5) for x in o) / sum(x[0] for x in o):.2f} here with Cepheids at 3, {old:.2f} there)", abs(G_(o, 1 / 1.5) - old) < 1.5)
def with_sys(fun, st): 
    c = fun(o_i=inv); d = dict(h=.5 * abs(fun(o_i=inv + ei) - fun(o_i=inv - ei)), dist=abs(fun(o_i=inv, d9=True) - c), tilt=abs(fun(o_i=inv, tilt=0.) - c), sigR=abs(fun(o_i=inv, hs=hs) - c)); return c, st, math.sqrt(sum(v * v for v in d.values())), d
fG = lambda o_i, d9=False, **k: G_(o9 if d9 else o, o_i, **k); c, st, sy, d = with_sys(fG, float(np.std([G_(x, inv) for x in bs]))); s = math.hypot(st, sy)
word = "CLOSED" if abs(c) < 5 and abs(c) < 2 * s else ("OPEN" if c >= 5 and c >= 3 * s else ("REVERSED" if c <= -5 and -c >= 3 * s else "PARTLY"))
say(f"  h_nu 3: G = {g3:+.1f}.  Measured h_nu: G = {c:+.1f} +- {st:.1f} (stat) +- {sy:.1f} (syst: " + ", ".join(f"{k} {v:.1f}" for k, v in d.items()) + f"); at 1/h -+ 1 error {G_(o, inv - ei):+.1f} / {G_(o, inv + ei):+.1f}; local sigma_R scale {hs:.0f} kpc"); say(f"  GAP: {word}"); R_.update(G3=g3, G=c, G_stat=st, G_syst=sy, G_parts=d, gap=word)
say("\n  the giants' curve (within 30 degrees), h_nu 3 -> measured; Cepheids (CEH1, drift added); form B s = 1 canonical / alt")
cep = [cvc(r, r["R"]) for r in K["base"][4:]]
for q, v, r in zip(q_, cep, K["base"][4:]): say(f"    R {q['R']:5.2f}: {gv(q, I3):.1f} -> {gv(q, inv):.1f} (sigma_R {math.sqrt(q['vR2']):.0f}); Cepheids {v:.1f} at {r['R']:.1f}; form B {fb('canonical', q['R']):.1f} / {fb('alt', q['R']):.1f}")
R_["curve"] = [(q["R"], gv(q, I3), gv(q, inv)) for q in q_]
say("\n== V2 four metallicity groups must give one speed (no Cepheids) =="); lab = ("-0.6..-0.4", "-0.4..-0.2", "-0.2..0.0", " 0.0..+0.4"); FE = ((-.6, -.4), (-.4, -.2), (-.2, 0.), (0., .4)); Gall = G; v3, vm, er = [], [], []
for i, (a_, b_) in enumerate(FE):
    m = (Gall["z_feh"] >= a_) & (Gall["z_feh"] < b_); G = {k: v[m] for k, v in Gall.items()}; gg = giants(); qs = [mom(gg, W(gg, *e)) for e in OUTB]; N = sum(len(W(gg, *e)) for e in OUTB); iv, si = J["Q"][f"g{i}"]["inv"], J["Q"][f"g{i}"]["stat"]; f3, fm = np.mean([gv(q, I3) for q in qs]), np.mean([gv(q, iv) for q in qs]); bb = np.std([np.mean([gv(mom(gg, rng.choice(j, len(j))), iv) for j in (W(gg, *e) for e in OUTB)]) for _ in range(30)]); e = math.hypot(bb, .5 * (np.mean([gv(q, iv + si) for q in qs]) - np.mean([gv(q, iv - si) for q in qs])))
    raw = np.mean([gg["vp"][W(gg, *x)].mean() for x in OUTB]); say(f"  [Fe/H] {lab[i]}: N {N:5d}, h {1 / iv:.2f} kpc; mean rotation {raw:.1f}, sigma_R {math.sqrt(np.mean([q['vR2'] for q in qs])):.0f}; V_c with h_nu 3 {f3:.1f}, with its own h_nu {fm:.1f} +- {e:.1f}"); v3.append(f3); vm.append(fm); er.append(e)
G = Gall; w = 1 / np.array(er) ** 2; mu = np.sum(w * vm) / w.sum(); ch = float(np.sum(w * (np.array(vm) - mu) ** 2)); p = float(X2.sf(ch, 3)); sp, s3 = max(vm) - min(vm), max(v3) - min(v3); gate = sp <= 6 or p > .01
say(f"  spread (largest minus smallest): {s3:.1f} km/s with h_nu 3, {sp:.1f} with each group's own; chi2 {ch:.1f} for 3, p {p:.2g}. V2 GATE: {'PASSES' if gate else 'FAILS'}"); R_.update(v2_h3=v3, v2_own=vm, v2_err=er, spread3=s3, spread=sp, p=p, gate=bool(gate))
say("\n== V3 form B against both tracers, 12-18 kpc =="); zpt = .5 * abs(K["T1"]["b + zero point"] - K["T1"]["b - zero point"])
for f in ("canonical", "alt"):
    for nm, k in (("s = 1", 2), ("top of the s band", 4)):
        E = lambda o_i, d9=False, **kw: float(np.mean([gv(q, o_i, **kw) - fb(f, q["R"], k) for q in (q9 if d9 else q_)])); c, _, sy, d = with_sys(E, 0); ec = float(np.mean([v - fb(f, r["R"], k) for v, r in zip(cep, K["base"][4:])])); say(f"  [{f}] over {nm}: giants {E(I3):+.1f} (h_nu 3) -> {c:+.1f} +- {sy:.1f} ({c / sy:+.1f} sigma); Cepheids {ec:+.1f} +- {zpt:.1f} ({ec / zpt:+.1f} sigma)")
    low = c >= 2 * sy and ec >= 2 * zpt; R_[f"V3_{f}"] = dict(giants=c, giants_sys=sy, ceph=ec, ceph_sys=zpt, low=bool(low)); say(f"  [{f}] FORM B LOW: {'YES' if low else 'no'}" + ("" if low else (" (only the Cepheids are above by 2 sigma)" if ec >= 2 * zpt else (" (only the giants are above by 2 sigma)" if c >= 2 * sy else ""))))
say(f"\nchecks failed: {len(BAD)}; {time.time() - t0:.0f} s"); json.dump(R_, open(os.path.join(here, "gdl1_v.json"), "w"), indent=1, default=float); open(os.path.join(here, "gdl1_v.out"), "w").write("\n".join(LOG) + "\n"); sys.exit(1 if BAD else 0)
