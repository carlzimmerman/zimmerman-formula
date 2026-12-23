"""FCP1 beside the blind second program: my own main row alone, at the blind program's three y0. Reads saved runs only. python3 -B fcp1_compare.py -> fcp1_compare.out"""
import sys, os; ME_ = os.path.dirname(os.path.abspath(__file__)); sys.argv = ["x"]; sys.path.insert(0, ME_); import fcp1_pairs as F; from fcp1_pairs import *; LG = []; YB = (.03, .05, .08)
def P(s=""): print(s, flush=True); LG.append(s)
if __name__ == "__main__":
    J = [("canonical", "main", None, al, 0, False) for _, al, _e in ALPHA] + [(f, n, y, 1., "main", False) for y in Y0 for f in FT for n in WS.FR] + [(f, "main", y, al, "main", False) for y in Y0 for _, al, _e in ALPHA for f in FT]; R = {j: jobF(j) for j in J}; L = json.load(open(ME_ + "/fcp1_light_real.json"))["rows"]["main"]; Z = np.load(os.path.join(KP.EXT, "wgh1", "score.npz")); D, p0 = Z["D"], np.log(Z["p"]); al_, er_ = ALPHA[0][1:]; k0 = WS.SD[0]
    def one(f, y): e = (.5 * math.log(al_), .5 * er_ / al_); lp = np.log(R[f, "main", y, 1., "main", False][k0]) - p0[FT.index(f), 0, 0, k0]; return math.sqrt(max(WS.score(D[0, k0, 0], D[0, k0, 1], lp, *e) ** 2 - WS.score(D[0, k0, 0], D[0, k0, 1], np.zeros(4), *e) ** 2, 0))
    for f in FT: P(f"main row alone, published draw and weight, {f}, y0 " + " ".join(f"{y:g}" for y in Y0) + ": " + " ".join(f"{one(f, y):.2f}" for y in Y0) + "; with light, main row: " + " ".join(f"{math.hypot(one(f, y), L[f]['y'][f'{y:g}']['S']):.2f}" for y in Y0))
    BL, BP = {}, {}
    for f in FT:
        s = open(ME_ + "/../FCP1B_blind_fixed_cost/fcp1b_light.out").read().split("\n" + f + ": no cap")[1] if f == "alt" else open(ME_ + "/../FCP1B_blind_fixed_cost/fcp1b_light.out").read().split("canonical: no cap")[1].split("alt: no cap")[0]
        BL[f] = {float(q.split()[1]): float(q.split(", S")[1].split()[0]) for q in s.splitlines() if q.strip().startswith("y0 ")}
        BP[f] = {float(q.split(":")[1]): float(q.split("EXCESS")[1].split(";")[0]) for n in ("main", "extra") for q in open(ME_ + f"/../FCP1B_blind_fixed_cost/fcp1b_pairs_{n}.out") if q.startswith(f + ":")}
        for q in open(ME_ + "/../FCP1B_blind_fixed_cost/fcp1b_pairs_checks.out"):
            if q.startswith(f + ":0.065:"): BP[f][.065] = float(q.split("EXCESS")[1].split(";")[0])
        ys = sorted(BP[f]); P(f"blind program, {f}, y0 " + " ".join(f"{y:g}" for y in ys) + ": pairs " + " ".join(f"{BP[f][y]:.2f}" for y in ys) + "; light " + " ".join(f"{BL[f][y]:.2f}" for y in ys) + "; together " + " ".join(f"{math.hypot(BP[f][y], BL[f][y]):.2f}" for y in ys)); P(f"    mine at the same y0: pairs " + " ".join(f"{one(f, y):.2f}" for y in ys) + "; light " + " ".join(f"{L[f]['y'][f'{y:g}']['S']:.2f}" for y in ys) + "; together " + " ".join(f"{math.hypot(one(f, y), L[f]['y'][f'{y:g}']['S']):.2f}" for y in ys))
    P("all counts of the pairs, each y0, as grade() gives them (number, what it is):")
    for f in FT:
        for y in YB: P(f"  {f} {y:g}: " + "; ".join(str(c) for c in grade(R, f, y, "main", False)[1])[:600] + f" | light, main row {L[f]['y'][f'{y:g}']['S']:.2f}, chi-square {L[f]['y'][f'{y:g}']['chi2']:.1f}")
    P("Termination line: FCP1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(ME_ + "/fcp1_compare.out", "w").write("\n".join(LG) + "\n")
