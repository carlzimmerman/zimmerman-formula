"""WFI20 part 2: WFI19's sum with this lane's response to a lighter halo grafted on WFI14's boxes. WFI19's program, causes, lines and rows are used as they are. python3 -W ignore -B wfi20_sum.py tables | test | real [A|C|S2] (S2: wfi20_strict.py, post hoc)
kappa = 1/2, 5.41 and L* are FITTED; adopts nothing; "cold" means cold dark energy, never a particle."""
import os, sys, pickle, io, contextlib; sys.dont_write_bytecode = True; H = os.path.dirname(os.path.abspath(__file__)); E20 = os.environ["WFI20_STORE"]; mode = sys.argv[1]; FT_ = os.path.join(E20, "tables.pkl")
def graft(l, v, l1, v1, k0, u0=2):
    """l, v: a box with WFI10's weights, of which only the untouched row k0 is kept; l1, v1: this lane's tables, of which only the changes from raise 0 (row u0) are used"""
    return dict(l, G=l["G"][k0] * l1["G"] / l1["G"][u0], D=l1["D"], ess=l1["ess"]), dict(v, P=v["P"][k0] + v1["P"] - v1["P"][u0], M=v["M"][k0] + v1["M"] - v1["M"][u0], D=v1["D"], ess=v1["ess"])
if mode in ("tables", "test"):
    sys.path.insert(0, H); from wfi20_fit import *; np.seterr(all="ignore"); out = []
    if mode == "tables": pickle.dump(dict(l={(sk, w): light20(sk, way=w) for sk in ("kids", "new") for w in "AC"}, v={(nm, w): speeds20(nm, way=w) for nm in ("desi", "fresh") for w in "AC"}), open(FT_, "wb"))
    else:
        l0, l1 = light20("kids"), light20("kids", .1); bad = 0
        for nm in ("desi", "fresh"): v0, v1 = speeds20(nm), speeds20(nm, n=.1); a = Joint(l1, v1).best(); b = Joint(*graft(l1, v1, l0, v0, i0)).best(); ok = abs(a[0] - b[0]) < 1.5; bad += not ok; out.append(f"{'PASS' if ok else 'FAIL'} [{nm}] box with 0.1 dex more scatter: chi-square built in full {a[0]:.2f} (D {fm(a[1])}, q {a[2]:.2f}), by graft {b[0]:.2f} (D {fm(b[1])}, q {b[2]:.2f})"); print(out[-1], flush=True)
        open(os.path.join(H, "wfi20_sum_test.out"), "w").write("\n".join(out + ["graft usable" if not bad else "part 2 NOT EVALUABLE by graft"]) + "\n")
if mode == "real":
    way = sys.argv[2] if len(sys.argv) > 2 else "A"; U = os.path.join(os.path.dirname(H), "WFI19_five_causes_added_up"); sys.path.insert(0, U); sys.argv = ["wfi19_sum.py", "real"]; import wfi19_sum as S; T = pickle.load(open(FT_ if way in "AC" else os.path.join(E20, "tables_strict.pkl"), "rb")); lt0, sv0 = S.lt, S.sv; k0 = S.k0; CC = {}
    def lt(tag, k):
        if ("l", tag, k) not in CC: l = lt0(tag, k); l1 = T["l"][k, way]; CC["l", tag, k] = dict(l, G=l["G"][k0] * l1["G"] / l1["G"][2], D=l1["D"], ess=l1["ess"])
        return CC["l", tag, k]
    def sv(tag, nm):
        if ("v", tag, nm) not in CC: v = sv0(tag, nm); v1 = T["v"][nm, way]; CC["v", tag, nm] = dict(v, P=v["P"][k0] + v1["P"] - v1["P"][2], M=v["M"][k0] + v1["M"] - v1["M"][2], D=v1["D"], ess=v1["ess"])
        return CC["v", tag, nm]
    S.lt, S.sv = lt, sv; src = open(os.path.join(U, "wfi19_sum.py")).read(); main = src[src.index('if __name__ == "__main__":'):]; main = main.replace('if __name__ == "__main__":', "if True:", 1); main = main[:main.rindex("    print(f\"{time.time()")]; S.BASE = np_base = S.np.array([S.joint(k, nm, None, c17="none", move=False, ranges=False).best()[0] for k, nm in S.PAIRS]); print("nothing put in, way", way, S.f(np_base, 1), flush=True)      # the rule's 'half of the excess' counts from this method's own starting point
    ns = dict(S.__dict__); ns["mode"] = "real"; exec(compile(main, "wfi19_sum.py main, unchanged", "exec"), ns); open(os.path.join(H, f"wfi20_sum_real_{way}.out"), "w").write("\n".join(ns["OUT"]) + "\n")
