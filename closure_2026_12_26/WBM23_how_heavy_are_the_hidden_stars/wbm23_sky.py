"""WBM23 step 2: made-up skies with hidden stars by the measured law, read with the old law, the heavy row and the measured law (WBM21 A1's fit and cuts). No real motion of a wide pair is read here.
argv: kick SET VARIANT FOOT | sky FOOT NSKY SEED | sum       VARIANT: pic (measured law), pic- and pic+ (its slope one error lower and higher)
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys; sys.dont_write_bytecode = True; os.environ["WBM21_ANG"] = "4"
from pathlib import Path
A_ = sys.argv[1:]; H23 = Path(__file__).resolve().parent; sys.path.insert(0, str(H23.parents[1] / "closure_2026_12_25" / "WBM21_hidden_share_by_sign"))
from wbm21_lib import *
import wbm20_pop as PP, json
O23 = O20.parent / "wbm23"; LAW = json.load(open(O23 / "law.json"))
for n, (g, t) in LAW["variants"].items(): q = P0.copy(); q[5], q[6] = g, t; PP.VAR[n] = dict(p=q, keep=K0)
READS = ("main", "heavy", "pic", "pic-", "pic+")

if __name__ == "__main__":
    t0 = time.time()
    if A_[0] == "kick": tables(*A_[1:4]); print("kick", *A_[1:4], "%.0f s" % (time.time() - t0), flush=True)
    if A_[0] == "sky":
        foot, n, s0 = A_[1], int(A_[2]), int(A_[3]); N = counts(); R = {}
        for r in READS: Ds, J, T, B, NL = together(SETS, foot, r); R[r] = T
        cl = kinds(Ds, J); fs = np.load(OUT21 / ("shares_%s.npz" % foot))["phi"]; pops = {}; i0 = 0
        for k, D in Ds.items(): m = len(D["s"]); pops[k] = Pop(D, k, "pic"); pops[k].F = share(fs[i0:i0 + m], pops[k].F); i0 += m
        for tr in (0, 1):
            Q = []
            for i in range(n):
                y, u = (np.concatenate(x) for x in zip(*[y_of(D, sky20(D, foot, tr, np.random.default_rng([23, 31, s0 + i, tr, len(k)]), pops[k])[0], N) for k, D in Ds.items()])); Q.append([fit21(J, cl, y, u, B, R[r], NL)[0][0] for r in READS])
            Q = np.array(Q); np.savez(O23 / ("sky_%s_%d_%d.npz" % (foot, tr, s0)), Q=Q); print(foot, "truth", tr, "seed", s0, "|", "  ".join("%s %.3f" % z for z in zip(READS, Q.mean(0))), "| scatter %.3f | %.0f s" % (Q[:, 0].std(ddof=1), time.time() - t0), flush=True)
    if A_[0] == "sum":
        import re; T_ = (H23.parents[1] / "closure_2026_12_25/WBM21_hidden_share_by_sign/a1_read.out").read_text(); row = lambda t: [float(x) for x in re.search(re.escape(t) + r"\s+[A-Z ]+?\s+(-?[\d.]+) / (-?[\d.]+)", T_).groups()]; W_ = []
        for f, foot in enumerate(("can", "alt")):
            b, e = (float(x) for x in re.search(r"^%s share of the boost (-?[\d.]+) \+- ([\d.]+)" % foot, T_, re.M).groups()); piece = float(re.search(r"^%s share.*?'ratios': ([\d.]+)" % foot, T_, re.M)[1]); hv = row("hidden stars heavy")[f]
            Q = [np.concatenate([np.load(p)["Q"] for p in sorted(O23.glob("sky_%s_%d_*.npz" % (foot, tr)))]) for tr in (0, 1)]; rng = np.random.default_rng(1)

            def way(Q, k=2):
                m = [q.mean(0) for q in Q]; x = np.mean([(a[k] - a[0]) / (a[1] - a[0]) for a in m]) if k else 0; return x, b + x * (hv - b), (b - m[0][0]) / (m[1][0] - m[0][0]), m
            x, w1, w2, m = way(Q); bs = np.array([way([q[rng.integers(0, len(q), len(q))] for q in Q])[:3] for _ in range(500)]).std(0); law1 = abs(way(Q, 4)[1] - way(Q, 3)[1]) / 2; law2 = np.mean([abs(a[4] - a[3]) / 2 for a in m]); sl = m[1][0] - m[0][0]
            E1, E2 = np.sqrt(e ** 2 - piece ** 2 + law1 ** 2 + bs[1] ** 2), np.sqrt((e ** 2 - piece ** 2) / sl ** 2 + law2 ** 2 + bs[2] ** 2); W_.append(((w1, E1, x), (w2, E2, x)))
            print("%s: %d skies a truth | read with old law, heavy, measured: Newton %.3f %.3f %.3f, the law %.3f %.3f %.3f | x = %.2f +- %.2f" % (foot, len(Q[0]), *m[0][:3], *m[1][:3], x, bs[0])); print("   A1 %.2f +- %.2f (of it for mass ratios %.3f), heavy row %.2f | way 1: %.2f +- %.2f, %.1f errors from Newton, %.1f from the law | way 2: %.2f +- %.2f, %.1f from Newton, %.1f from the law | the law's own error %.3f / %.3f, skies %.3f / %.3f" % (b, e, piece, hv, w1, E1, abs(w1) / E1, abs(1 - w1) / E1, w2, E2, abs(w2) / E2, abs(1 - w2) / E2, law1, law2, bs[1], bs[2]))
        many, main = row("hidden stars many"), [float(x) for x in re.findall(r"share of the boost (-?[\d.]+) \+-", T_)[:2]]      # WBM24: the share that slips through lies past the row for 0.40, so that row is the limit; its old error piece stays in
        for f, foot in enumerate(("can", "alt")): v, e = W_[f][0][0] + many[f] - main[f], W_[f][0][1]; print("%s with WBM24's step (+%.2f): %.2f +- %.2f, %.1f errors from Newton, %.1f from the law" % (foot, many[f] - main[f], v, e, abs(v) / e, abs(1 - v) / e)); W_[f] += ((v, e, W_[f][0][2]),)
        for w in (0, 1, 2):
            n0, n1 = zip(*[(abs(W_[f][w][0]) / W_[f][w][1], abs(1 - W_[f][w][0]) / W_[f][w][1]) for f in (0, 1)]); use = w or all(-.2 <= W_[f][w][2] <= 1.2 for f in (0, 1))
            print("%s: %s" % (("way 1", "way 2", "way 1 with WBM24")[w], "not used, x out of range" if not use else "FAVOURS NEWTON" if max(n0) < 2 and min(n1) >= 3 else "LEANS NEWTON" if max(n0) < 2 and min(n1) >= 2 else "FAVOURS THE BOOST" if max(n1) < 2 and min(n0) >= 3 else "LEANS TO THE BOOST" if max(n1) < 2 and min(n0) >= 2 else "CANNOT TELL"))
