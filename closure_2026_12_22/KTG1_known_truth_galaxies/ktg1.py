"""KTG1 main run: tests 1 and 2 of FROZEN_CRITERIA.md on h277 and m12i.   python3 -B ktg1.py DATA 1|2 (the two tests are run apart only to save time)        kappa = 1/2, 5.41, L* FITTED; footings never pooled; adopts nothing."""
import json, math, sys, warnings
import numpy as np
import ktg1_core as C
warnings.simplefilter("ignore"); D, PART = sys.argv[1:3]; O, LOG = {}, []; TH = list(range(0, 360, 30)); rms = lambda x: float(np.sqrt(np.mean(np.square(x)))); FT = ("canonical", "alt")
def say(s=""): print(s, flush=True); LOG.append(s)
MWS = dict(young=dict(canonical=(11.1, 1.5), alt=(10.2, 1.5), u=9.0), red=dict(canonical=(10.8, 2.7), alt=(10.4, 2.7), u=4.4)); P0 = C.Pull(D + "/m12i_pull"); NAME = dict(young="young", red="old")
say("KTG1. Two Milky Way readings on galaxies with known pulls. Information only; adopts nothing; no gate word moves.\nm12i against its true round pull, h277 against its own average over all directions.")
S = {g: C.load(D, g) for g in ("h277", "m12i")}
if PART == "1":
    say("\n== Test 1, the step beyond 12 kpc (km/s) ==")
    for g in S:
        for kind in ("young", "red"):
            P = C.pick(S[g], kind); Rm, V = C.speeds(P); own = lambda R, a=Rm, b=V: np.interp(R, a, b); true = P0.vc if g == "m12i" else own; w = [C.take(P, C.near(P, t, 30)) for t in TH]; st = np.array([C.step(x, true) for x in w]); e = np.array([C.boot(lambda q: C.step(x, true, q), len(x["R"])) for x in w]); wd = np.array([C.step(C.take(P, C.near(P, t, 60)), true) for t in TH])
            u = C.restless(P); s = C.spread(st, e); r = dict(n=len(P["R"]), ring_V=V.tolist(), ring_R=Rm.tolist(), steps=st.tolist(), e=e.tolist(), wide=wd.tolist(), s=float(s), u=float(u), s_scaled=float(s * MWS[kind]["u"] / u), s_about_ring=float(C.spread([C.step(x, own) for x in w], e)), ring_minus_true=float(C.step(P, true))); O[f"{g} {kind}"] = r
            say(f"  {g} {NAME[kind]:<5} {r['n']:>7} stars; whole-ring V 7..17 " + " ".join(f"{v:.0f}" for v in V) + (("; true " + " ".join(f"{v:.0f}" for v in P0.vc(Rm))) if g == "m12i" else "") + f"\n     steps by direction " + " ".join(f"{x:+.0f}" for x in st) + f" (noise {rms(e):.1f})\n     s = {s:.1f}" + (f" (about its own ring average {r['s_about_ring']:.1f}; the whole ring itself reads {r['ring_minus_true']:+.1f})" if g == "m12i" else "") + f"; restlessness {u:.1f} (Milky Way {MWS[kind]['u']}); s scaled to it {r['s_scaled']:.1f}\n     120-degree windows: " + " ".join(f"{x:+.0f}" for x in wd) + f", rms {rms(wd):.1f}")
            for f in FT:
                d, sg = MWS[kind][f]; z = [d / math.hypot(sg, x) for x in (s, r["s_scaled"])]; r[f] = dict(Z=z, reach=int((st >= d).sum()), reach_wide=int((wd >= d).sum())); say(f"     [{f}] measured {d} +- {sg}: Z {z[0]:.1f} with s, {z[1]:.1f} scaled; directions reaching it {r[f]['reach']} of 12 (wide {r[f]['reach_wide']})")
        a, b = np.array(O[f"{g} young"]["steps"]), np.array(O[f"{g} red"]["steps"]); big = np.abs(a) > 8; O[f"{g} agree"] = [int((np.abs(a - b)[big] < 3).sum()), int(big.sum()), float(np.corrcoef(a, b)[0, 1])]; say(f"  {g}: young and old steps agree to 3 km/s in {O[f'{g} agree'][0]} of the {O[f'{g} agree'][1]} directions where the young step exceeds 8; correlation {O[f'{g} agree'][2]:+.2f}")
    for f in FT:
        z = [x for g in S for x in O[f"{g} young"][f]["Z"]]; O[f"word1 {f}"] = "STRUCTURE DOES NOT MAKE THE STEP" if min(z) >= 3 else ("STRUCTURE CAN MAKE THE STEP" if max(z) < 2 else "DEPENDS ON THE GALAXY"); say(f"  WORD [{f}]: {O[f'word1 {f}']}   (Z " + ", ".join(f"{x:.1f}" for x in z) + ")")
else:
    say("\n== Test 2, the pull toward the disc at 8.2 kpc, 1.1 kpc up (K_z / 2 pi G, Msun/pc^2) ==")
    for g in S:
        A = C.take(S[g], S[g]["old"]); ts = C.tiltslope(A)
        for nm, dr, hw in (("main", 1., 15), ("wide", 2., 30)):
            al = C.take(A, np.abs(A["R"] - 8.2) < dr); k0 = C.kz(al, ts); w = [C.take(A, (np.abs(A["R"] - 8.2) < dr) & C.near(A, t, hw)) for t in TH]; K = np.array([C.kz(x, ts) for x in w]); T = P0.kz(8.2)[0] if g == "m12i" else k0; e = np.array([C.boot(lambda q: C.kz(x, ts, q), len(x["R"]), 20) for x in w]); s = C.spread(K / T - 1, e / T); O[f"{g} kz {nm}"] = dict(ring=float(k0), truth=float(T), places=K.tolist(), e=e.tolist(), s=float(s), s_about_ring=float(C.spread(K / k0 - 1, e / k0)), n=len(w[0]["R"]), sides=[C.kz(x, ts, parts=True)[0].tolist() for x in w], z0=[float(C.kz(x, ts, parts=True)[1]) for x in w])
            say(f"  {g} {nm}: {'true' if g == 'm12i' else 'ring average'} {T:.1f}" + (f" (whole ring reads {k0:.1f})" if g == "m12i" else "") + "; places " + " ".join(f"{x:.0f}" for x in K) + f" (noise {rms(e / T):.1%}); s_K = {s:.1%}" + (f", about its own ring average {O[f'{g} kz {nm}']['s_about_ring']:.1%}" if g == "m12i" else ""))
    X = {"SYN18's action": (80.8, 86.4), "BLW's plain windows": (85.1, 91.4), "form B, exact field": (70.8, 75.0)}; O["word2"] = {}
    for n, x in X.items():
        for i, f in enumerate(FT):
            d = {g: (x[i] - 66.4) / math.hypot(2.2, 66.4 * O[f"{g} kz main"]["s"]) for g in S}; old = (x[i] - 66.4) / 2.2; wd = "STILL FAILS" if min(d.values()) >= 3 else ("NO LONGER FAILS" if max(d.values()) < 3 else "DEPENDS ON THE GALAXY"); wd = wd if old >= 3 else "DID NOT FAIL BEFORE"; O["word2"][f"{n} {f}"] = dict(x=x[i], before=old, after=d, word=wd); say(f"  {n:<20} [{f}] {x[i]}: {old:.1f} errors before, now {d['h277']:.1f} (h277) / {d['m12i']:.1f} (m12i): {wd}")
json.dump(O, open(f"ktg1_test{PART}.json", "w"), indent=1); open(f"ktg1_test{PART}.out", "w").write("\n".join(LOG) + "\n")
