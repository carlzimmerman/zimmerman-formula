"""WFI14 step 2, the fit: WFI10's and WFI13's joint fit, unchanged, on the box with the measured errors. python3 -W ignore -B wfi14_fit.py check | real -> wfi14_fit_<mode>.out
kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; adopts nothing; "cold" means cold dark energy, never a particle."""
import os, sys; sys.dont_write_bytecode = True; HERE14 = os.path.dirname(os.path.abspath(__file__)); S14 = os.environ["WFI14_STORE"]; sys.path.insert(0, os.path.join(os.path.dirname(HERE14), "WFI13_noisy_star_masses"))
from wfi13 import *; import wfi7_grade as G7
def sim(tag):
    """the box's lone hosts and their light: this lane's, or WFI7's for tag None"""
    if tag is None: return Sim()
    o = G7.STORE; G7.STORE = S14
    try: return Sim(tag)
    finally: G7.STORE = o
def bt(tag, nm, draws=(1, 2)):
    if tag is None: B = boxes(nm, 0., (1, 2)); B["fix"] = np.ones(9); return B
    z = [np.load(os.path.join(S14, tag, f"box_{nm}_0.0_{d}.npz")) for d in draws]; B = {k: np.mean([q[k] for q in z], 0) for k in z[0].files}; B["fix"] = B["N"][k0, -1] / boxes(nm, 0., (1, 2))["N"][k0, -1]; return B
state = lambda pd, pf, s: "E" if min(pd, pf) >= .05 else "P" if s >= .25 else "N"
word14 = lambda a, b: "STAR MASS ERRORS EXPLAIN IT" if a == b == "E" else "DO NOT EXPLAIN IT" if a == b == "N" else "CANNOT TELL" if "E" in (a, b) else "A PART"
ONE = lambda v, q: v[q][k0, -1]
if __name__ == "__main__":
    np.seterr(all="ignore"); OUT = []; mode = sys.argv[1]; T0 = time.time()
    def P_(s): print(s, flush=True); OUT.append(s)
    sky = Sky("kids"); SM = {}; LK = {}
    def lt(tag, s=sky, nm="kids", **kw):
        if tag not in SM: SM[tag] = sim(tag)
        k = (tag, nm, str(kw))
        if k not in LK: LK[k] = light(s, SM[tag], **kw)
        return LK[k]
    if mode == "check":
        a, b = lt(None)["a"], lt("chk")["a"]; d = np.log(b / a); W = [("light", d)]
        for nm in ("desi", "fresh"): u, v = sp(nm, bt(None, nm)), sp(nm, bt("chk", nm)); W += [(f"{nm} pull", ONE(v, "P") - ONE(u, "P")), (f"{nm} numbers", ONE(v, "M") - ONE(u, "M"))]
        for t, x in W: P_(f"(b) {'PASS' if np.abs(x).max() < .03 else 'FAIL'} {t}: this program's box with 0.082 dex against WFI10's, ln, by class {f(x, 3)}")
        for tag in ("LOW", "MID", "HIGH"):
            B0 = bt(None, "desi"); Z = bt(tag, "desi", (1,)); J = Joint(dict(lt(None), a=lt(None)["a"] / lt(tag)["a"]), speeds("desi", B0, sky=dict(y=Z["Y"][0][k0, -1], n=Z["N"][k0, -1]))); q = J.best(); P_(f"(c) box with {tag} errors taken as the sky, fitted without them: chi-square {q[0]:.1f} for 5; D {f(q[1])}, orphans kept {q[2]:.2f}")
    else:
        TG = dict(LOW=("LOW", "LOW", "FLOW"), HIGH=("HIGH", "HIGH", "FHIGH")); new = Sky("new"); base = lt(None); L0 = dict(kids=base["a"], new=lt(None, new, "new")["a"])
        P_("light over the simulation's | KiDS: " + "; ".join(f"{t or 'as it is'} {f(lt(t)['a'])}" for t in (None, "LOW", "MID", "HIGH")) + " | DECADE: " + "; ".join(f"{t or 'as it is'} {f(lt(t, new, 'new')['a'])}" for t in (None, "LOW", "MID", "HIGH")))
        for t in ("LOW", "MID", "HIGH"): P_(f"{t}: factor on light over the simulation's, KiDS {f(lt(t)['a'] / L0['kids'], 3)}, DECADE {f(lt(t, new, 'new')['a'] / L0['new'], 3)}")
        V = {}
        for nm in ("desi", "fresh"):
            V[nm, None] = sp(nm, bt(None, nm)); P_(f"[{nm}] as it is: pull of the sky over the box's {f(np.exp(ONE(V[nm, None], 'P')))}, companions {f(np.exp(ONE(V[nm, None], 'M')))}")
            for t in ("LOW", "MID", "HIGH") if nm == "desi" else ("FLOW", "FMID", "FHIGH", "LOW", "HIGH"):
                v = V[nm, t] = sp(nm, bt(t, nm)); e = [np.abs(ONE(sp(nm, bt(t, nm, (1,))), q) - ONE(sp(nm, bt(t, nm, (2,))), q)) / 2 for q in "PM"]; P_(f"[{nm}] {t}: pull of the sky over the box's {f(np.exp(ONE(v, 'P')))}, companions {f(np.exp(ONE(v, 'M')))}; factor on pull {f(np.exp(ONE(v, 'P') - ONE(V[nm, None], 'P')), 3)} (draws +- {f(e[0], 3)}), on companions {f(np.exp(ONE(v, 'M') - ONE(V[nm, None], 'M')), 3)} (+- {f(e[1], 3)})")
        WD = {}
        for base_ in (None, "chk"):
          R = {}; P_("---- without extra error = " + ("WFI10's box" if base_ is None else "this lane's box with 0.082 dex drawn anew (amendment A3)"))
          rows = {"as graded": {}, "light from DECADE": dict(s=new, nm="new"), "light without 60 to 95 kpc": dict(rings=slice(2, IN)), "speeds within 1000 km/s": dict(cut="slow"), "common errors halved": dict(half=.5), "Gaussian errors of equal rms": dict(low="LOWG"), "N for B": dict(low="LOWN"), "DESI's error on both skies": dict(same=True)}
          for r, k in rows.items():
              lk = {q: k[q] for q in ("s", "nm", "rings") if q in k}; cut, hf = k.get("cut", "all"), k.get("half", 1.); X = {}
              for nm in ("desi", "fresh"):
                  for br in (None, "LOW", "MID", "HIGH") if r == "as graded" else (None, "LOW", "HIGH"):
                      if br is None: tl, tb = base_, base_
                      else: tl = k.get("low", br) if br == "LOW" else br; tb = tl if nm == "desi" else (br if k.get("same") else "F" + br)
                      J = Joint(lt(tl, **lk), sp(nm, bt(tb, nm), cut), half=hf); q = J.best(); X[nm, br] = q[0]; c = J.chi(q[1], q[2], parts=True)
                      if r == "as graded": m, e, *_ = J.slip(); P_(f"[{nm}] {br or 'as it is'}: chi-square {q[0]:.1f} for 5 (chance {chi2.sf(q[0], 5):.2g}); D {f(q[1])}, orphans kept {q[2]:.2f}; parts " + " ".join(f"{a} {b:.1f}" for a, b in c.items()) + f"; light over what matter feels {m:.2f} +- {e:.2f}")
              if r == "as graded": P_("MID, shown only: share explained DESI {:.2f}, fresh {:.2f}, state {}".format(*[(X[nm, None] - X[nm, "MID"]) / (X[nm, None] - 5) for nm in ("desi", "fresh")], state(chi2.sf(X["desi", "MID"], 5), chi2.sf(X["fresh", "MID"], 5), (X["desi", None] - X["desi", "MID"]) / (X["desi", None] - 5))))
              sh = lambda nm, br: (X[nm, None] - X[nm, br]) / (X[nm, None] - 5); s_ = {br: state(chi2.sf(X["desi", br], 5), chi2.sf(X["fresh", br], 5), sh("desi", br)) for br in ("LOW", "HIGH")}; R[r] = word14(s_["LOW"], s_["HIGH"]); P_(f"{r}: chi-square DESI {X['desi', None]:.1f} / {X['desi', 'LOW']:.1f} / {X['desi', 'HIGH']:.1f}, fresh {X['fresh', None]:.1f} / {X['fresh', 'LOW']:.1f} / {X['fresh', 'HIGH']:.1f} (as it is / LOW / HIGH); share explained DESI {sh('desi', 'LOW'):.2f} to {sh('desi', 'HIGH'):.2f}, fresh {sh('fresh', 'LOW'):.2f} to {sh('fresh', 'HIGH'):.2f}; LOW {s_['LOW']}, HIGH {s_['HIGH']}: {R[r]}")
          ch = [r for r in rows if R[r] != R["as graded"]]; WD[base_] = R['as graded']; P_(f"WORD from this box: {R['as graded']}{' [FRAGILE: ' + ', '.join(ch) + ']' if ch else f', no row of {len(rows) - 1} changes it'}")
        P_("WORD: " + (WD[None] if WD[None] == WD["chk"] else "CANNOT TELL (the two boxes differ)"))
    print(f"{time.time() - T0:.0f} s"); open(os.path.join(HERE14, f"wfi14_fit_{mode}.out"), "w").write("\n".join(OUT) + "\n")
