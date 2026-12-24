"""LWT1, after both programs: the first program run again with its one wrong step taken out (it stretched the spread of star masses edge-on to that at 45 to 60 degrees; lwt1_spread.out shows the narrower spread is real).  The frozen words are not changed by this.
python3 -B lwt1_right.py canonical|alt|moster     Information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, inspect, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "second_program"))
import numpy as np, lwt1_lib as L
src = inspect.getsource(L.level); assert src.count("* s0 / F[q][1]") == 1; exec(compile(src.replace("* s0 / F[q][1]", ""), "level", "exec"), L.__dict__)
import lwt1 as Z, lwt1b_lib as B
L10 = np.log10; m = sys.argv[1]; R = {}; out = []; (t, slp), = Z.tables(); d = L.donors("SPARC"); par = Z.PAR(m)
def say(s): print(s, flush=True); out.append(s)
say(f"  [{m}] first program without the stretch; record's way, then lines built by GSH1's reader (Huber) and by the second program's (biweight)")
for g in "EOL":
    e = Z.group(t, g); w = L.logw(e, par, slp, d, L.pick(d, e["mb"], e["x"], K=3)); y = L10(e["W"]) - w; s = L10(e["W"]) - L10(2 * np.sin(np.radians(e["inc"]))); old = Z.old_way(e, slp, par); old = old[0] if isinstance(old, tuple) else old
    v = dict(n=len(y), built=L.beta(y, e["x"], e["mb"]), chance=float(Z.boot(y, e, np.random.default_rng(1), 60)), biweight=B.slope(y, e["x"], e["mb"]), seen=L.beta(s, e["x"], e["mb"]), seen_biweight=B.slope(s, e["x"], e["mb"]), old=float(old) if np.ndim(old) == 0 else None); R[g] = v
    say(f"    {g} n {v['n']}: record's way {v['old'] if v['old'] is None else format(v['old'], '+.4f')}; lines built {v['built']:+.4f} +- {v['chance']:.4f} (chance), biweight {v['biweight']:+.4f}; width itself {v['seen']:+.4f}, biweight {v['seen_biweight']:+.4f}")
if m != "moster":
    e = L.cut(t, t["comp"] == 0); y = L10(e["W"]) - L.logw(e, par, slp, d, L.pick(d, e["mb"], e["x"], K=2)); s = L10(e["W"]) - L10(2 * np.sin(np.radians(e["inc"]))); q = []
    for lo, hi in ((30, 45), (45, 60), (60, 70), (70, 80), (80, 91)): k = (e["inc"] >= lo) & (e["inc"] < hi); q.append((lo, L.beta(y[k], e["x"][k], e["mb"][k]), B.slope(y[k], e["x"][k], e["mb"][k]), L.beta(s[k], e["x"][k], e["mb"][k])))
    R["tilt"] = q; say("    by tilt from " + "; ".join(f"{lo}: built {a:+.3f}, biweight {b:+.3f}, width itself {c:+.3f}" for lo, a, b, c in q))
json.dump(R, open(f"lwt1_right_{m}.json", "w"), indent=1, default=float); open(f"lwt1_right_{m}.out", "w").write("\n".join(out) + "\nLWT1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.\n")
