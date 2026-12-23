"""FCP1: a few plain numbers about the pairs, for the result page. No score. python3 -B fcp1_facts.py -> fcp1_facts.out"""
import sys, os; ME_ = os.path.dirname(os.path.abspath(__file__)); sys.argv = ["x"]; sys.path.insert(0, ME_); import fcp1_pairs as F; from fcp1_pairs import *; LG = []
def P(s=""): print(s, flush=True); LG.append(s)
if __name__ == "__main__":
    T = ML.truepairs(); l = np.r_[T["l1"], T["l2"]]; d = np.sqrt((T["r"] ** 2).sum(1)); P(f"{len(d)} pairs; log star mass, middle {np.median(l):.2f} (16 to 84 per cent {np.percentile(l, 16):.2f} to {np.percentile(l, 84):.2f}); distance at the start, middle {np.median(d):.0f} kpc")
    for f in FT:
        for y in (.05, .08, .10, .13):
            R, C = zone(T["M1"], T["Rv1"], 1.3 * 10 ** T["l1"], y, f); R2, C2 = zone(T["M2"], T["Rv2"], 1.3 * 10 ** T["l2"], y, f); P(f"{f}, y0 {y:g}: zone of the simulated halos, middle {np.median(np.r_[R, R2]):.0f} kpc, cold mass inside {np.median(np.r_[C, C2]):.1e} Msun; zones joined at the start in {100 * (d < 1.04 * (R + R2)).mean():.0f} per cent of the pairs")
    J = json.load(open(ME_ + "/fcp1_joint.json")); P("SPARC galaxies beyond the rim, of 153: " + ", ".join(f"{f} {J[f]['MAIN']['beyond'] * 153:.0f}" for f in FT))
    P("Termination line: FCP1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(ME_ + "/fcp1_facts.out", "w").write("\n".join(LG) + "\n")
