"""WFI21 step 5 (Q5): the new DECADE light in WFI20's fit and in WFI19's sum by WFI20's graft. python3 -W ignore -B wfi21_later.py shapes | strictlight | fit <tag> | sum <A|S2>
The programs are WFI20's, run as they stand; only the places they write to are changed. Which light is read is set by WFI7_STORE (this lane's store, or WFI7's own for the check that the old numbers come back) and WFI20_STORE (a folder of links to WFI20's tables, with this lane's own files for the new sky). kappa = 1/2, 5.41 and L* are FITTED; adopts nothing."""
import os, sys; sys.dont_write_bytecode = True; H = os.path.dirname(os.path.abspath(__file__)); W20 = os.path.join(os.path.dirname(H), "WFI20_one_halo_hosts_found_again"); sys.path[:0] = [W20, os.path.join(os.path.dirname(H), "WFI7_equal_mass_by_light")]; E20 = os.environ["WFI20_STORE"]; mode = sys.argv[1]
def run(name, argv, edits):
    s = open(os.path.join(W20, name)).read()
    for a, b in edits: assert s.count(a) == 1, (s.count(a), a); s = s.replace(a, b)
    sys.argv = [os.path.join(W20, name)] + argv; exec(compile(s, name, "exec"), {"__name__": "__main__", "__file__": os.path.join(W20, name)})
if mode == "shapes": from wfi20_fit import shapes; shapes("new")
if mode == "strictlight":       # wfi20_strict.py light, its second half alone: the simulated hosts are the same, the sky's lenses are new
    import pickle, numpy as np, wfi7_grade as G7; from wfi7_lib import NC; W7 = G7.STORE; Z = pickle.load(open(os.path.join(E20, "shapes_strict_wfi20.pkl"), "rb")); sky = G7.Sky("new"); G7.STORE = E20
    for u in (.10, .20, .30, .42, .55):
        s = G7.Sim(f"S0.0_{u:+.2f}")
        for i in range(NC): k = np.flatnonzero(sky.kl == i); v = s.weights(i, sky.lm[k], sky.W[k]); ce = s.C[i]["sat"] == 0; Z["new", u, i] = dict(y=np.average(np.log10(s.C[i]["M"][ce]), weights=v[ce]), B=s.halo(i, v, "B", 1.), N=s.halo(i, v, "N", 9.))
    pickle.dump(Z, open(os.path.join(E20, "shapes_strict.pkl"), "wb"))
if mode == "fit":
    from wfi20_fit import *; np.seterr(all="ignore"); OUT = []; tag = sys.argv[2]
    def P_(s): print(s, flush=True); OUT.append(s)
    for nm in ("desi", "fresh"):
        for way in "AC":
            for hl in ((1., .5) if way == "A" else (1.,)):
                l, v = light20("new", way=way), speeds20(nm, way=way); J = Joint(l, v, half=hl); b = J.best(); w, p = word(b[0], 5); m, e, n, *_ = J.slip(); P_(f"[{nm}] DECADE's light, way {way}{', common errors halved' if hl < 1 else ''}: a {fm(l['a'])} +- {fm(l['s'])}; chi-square {b[0]:.1f} for 5 (chance {p:.2g}) {w}; D {fm(b[1])}, orphans kept {b[2]:.2f}; light over what matter feels {m:.2f} +- {e:.2f}, {n:.1f} errors: {sword(m, n)}")
                if way == "A" and hl == 1: J.use = ("light",); DL = J.best(qs=[1.])[1]; [P_(f"     light's halo (D {fm(DL)}), orphans kept {q:g}: companions on the sky over its forecast {fm(need(J, DL, q)[0])}; pull {fm(need(J, DL, q)[1])}") for q in (0., .5, 1.)]
    open(os.path.join(H, f"wfi21_later_fit{tag}.out"), "w").write("\n".join(OUT) + "\n")
if mode == "strict": run("wfi20_strict.py", ["fit"], [('open(os.path.join(H, "wfi20_strict_fit.out"), "w")', f'open({os.path.join(H, "wfi21_later_strict.out")!r}, "w")')])
if mode == "tables": run("wfi20_sum.py", ["tables"], [])
if mode == "sum": w = sys.argv[2]; run("wfi20_sum.py", ["real", w], [('open(os.path.join(H, f"wfi20_sum_real_{way}.out"), "w")', f'open({os.path.join(H, "wfi21_later_sum_" + w + ".out")!r}, "w")')])
