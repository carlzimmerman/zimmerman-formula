"""WBM27 step 5 (section 6 of the rules): made-up skies with hidden stars by a law in three zones of orbit size: under 30 au WBM23's row, 30 to 100 and over 100 au this lane's fits; read with the old law, the heavy row and the zone law (WBM21 A1's fit and cuts). No real motion of a wide pair is read here.
argv: law | kick SET VARIANT FOOT | sky FOOT NSKY SEED | sum        VARIANT: zone, zone- and zone+ (all three slopes one error down, up; the error holds the fit's and the masses' 10 per cent)
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys; sys.dont_write_bytecode = True; os.environ["WBM21_ANG"] = "4"
from pathlib import Path
import json
A_ = sys.argv[1:]; H27 = Path(__file__).resolve().parent; O27 = H27.parents[1] / "_external_data" / "wbm27"
if A_[0] == "law":
    sys.argv[1:] = ["none"]; from wbm27_read import *
    D, up, dn = data(), data(.1), data(-.1); mid = (D["m1"] >= .4) & (D["m1"] <= 1); Z = [(.62, 0., .29)]                    # WBM23's row for 3 to 30 au: g +0.62 (error 0.29), t 0.00
    for a, b in ((25, 100), (100, 500)): k = mid & (D["s"] >= a) & (D["s"] < b); f, u, d = fit(D, k), fit(up, k), fit(dn, k); e = float(np.hypot(f["ge"], abs(u["g"] - d["g"]) / 2)); Z.append((f["g"], f["t"], e)); print("%d to %d au: g %+.3f t %.3f, error of g %.2f (fit %.2f, masses %.2f)" % (a, b, f["g"], f["t"], e, f["ge"], abs(u["g"] - d["g"]) / 2))
    V = {"zone": [(g, t) for g, t, e in Z], "zone-": [(g - e, t) for g, t, e in Z], "zone+": [(g + e, t) for g, t, e in Z]}; print(V); json.dump(V, open(O27 / "zones.json", "w")); sys.exit()
sys.path.insert(0, str(H27.parents[1] / "closure_2026_12_25" / "WBM21_hidden_share_by_sign"))
from wbm21_lib import *
import wbm20_pop as PP
LAW = json.load(open(O27 / "zones.json")); READS = ("main", "heavy", "zone", "zone-", "zone+"); _rate = PP.HD.rate


class Zoned(np.ndarray): zones = None


def rate(O, p):
    z = getattr(p, "zones", None)
    if z is None: return _rate(O, p)
    k = np.digitize(O["a"], (30., 100.)); g, t = np.array(z)[k].transpose(-1, *range(k.ndim)); q = [float(x) for x in np.asarray(p)]; q[5], q[6] = g, t; return _rate(O, q)


PP.HD.rate = rate
for n, z in LAW.items(): p = P0.copy().view(Zoned); p.zones = z; PP.VAR[n] = dict(p=p, keep=K0)

if __name__ == "__main__":
    t0 = time.time()
    if A_[0] == "kick": tables(*A_[1:4]); print("kick", *A_[1:4], "%.0f s" % (time.time() - t0), flush=True)
    if A_[0] == "sky":
        foot, n, s0 = A_[1], int(A_[2]), int(A_[3]); N = counts(); R = {}
        for r in READS: Ds, J, T, B, NL = together(SETS, foot, r); R[r] = T
        cl = kinds(Ds, J); fs = np.load(OUT21 / ("shares_%s.npz" % foot))["phi"]; pops = {}; i0 = 0
        for k, D in Ds.items(): m = len(D["s"]); pops[k] = Pop(D, k, "zone"); pops[k].F = share(fs[i0:i0 + m], pops[k].F); i0 += m
        for tr in (0, 1):
            Q = []
            for i in range(n): y, u = (np.concatenate(x) for x in zip(*[y_of(D, sky20(D, foot, tr, np.random.default_rng([27, 31, s0 + i, tr, len(k)]), pops[k])[0], N) for k, D in Ds.items()])); Q.append([fit21(J, cl, y, u, B, R[r], NL)[0][0] for r in READS])
            Q = np.array(Q); np.savez(O27 / ("sky_%s_%d_%d.npz" % (foot, tr, s0)), Q=Q); print(foot, "truth", tr, "seed", s0, "|", "  ".join("%s %.3f" % z for z in zip(READS, Q.mean(0))), "| scatter %.3f | %.0f s" % (Q[:, 0].std(ddof=1), time.time() - t0), flush=True)
    if A_[0] == "sum":
        import re; T_ = (H27.parents[1] / "closure_2026_12_25/WBM21_hidden_share_by_sign/a1_read.out").read_text(); row = lambda t: [float(x) for x in re.search(re.escape(t) + r"\s+[A-Z ]+?\s+(-?[\d.]+) / (-?[\d.]+)", T_).groups()]; W_ = []
        for f, foot in enumerate(("can", "alt")):
            b, e = (float(x) for x in re.search(r"^%s share of the boost (-?[\d.]+) \+- ([\d.]+)" % foot, T_, re.M).groups()); piece = float(re.search(r"^%s share.*?'ratios': ([\d.]+)" % foot, T_, re.M)[1]); hv = row("hidden stars heavy")[f]; Q = [np.concatenate([np.load(p)["Q"] for p in sorted(O27.glob("sky_%s_%d_*.npz" % (foot, tr)))]) for tr in (0, 1)]; rng = np.random.default_rng(1)

            def way(Q, k=2): m = [q.mean(0) for q in Q]; x = np.mean([(a[k] - a[0]) / (a[1] - a[0]) for a in m]); return x, b + x * (hv - b), (b - m[0][0]) / (m[1][0] - m[0][0]), m
            x, w1, w2, m = way(Q); bs = np.array([way([q[rng.integers(0, len(q), len(q))] for q in Q])[:3] for _ in range(500)]).std(0); law1 = abs(way(Q, 4)[1] - way(Q, 3)[1]) / 2; law2 = np.mean([abs(a[4] - a[3]) / 2 for a in m]); sl = m[1][0] - m[0][0]; E1, E2 = np.sqrt(e ** 2 - piece ** 2 + law1 ** 2 + bs[1] ** 2), np.sqrt((e ** 2 - piece ** 2) / sl ** 2 + law2 ** 2 + bs[2] ** 2)
            print("%s: %d skies a truth | read with old law, heavy, zones: Newton %.3f %.3f %.3f, the law %.3f %.3f %.3f | x = %.2f +- %.2f" % (foot, len(Q[0]), *m[0][:3], *m[1][:3], x, bs[0])); print("   A1 %.2f +- %.2f, heavy row %.2f | way 1: %.2f +- %.2f, %.1f errors from Newton, %.1f from the law | way 2: %.2f +- %.2f, %.1f from Newton, %.1f from the law | this law's own error %.3f / %.3f, skies %.3f / %.3f" % (b, e, hv, w1, E1, abs(w1) / E1, abs(1 - w1) / E1, w2, E2, abs(w2) / E2, abs(1 - w2) / E2, law1, law2, bs[1], bs[2])); mn = (row("hidden stars many")[f] - b); W_.append(((w1, E1), (w2, E2), (w1 + mn, E1))); print("   way 1 with WBM24's step (+%.2f): %.2f +- %.2f, %.1f from Newton, %.1f from the law" % (mn, w1 + mn, E1, abs(w1 + mn) / E1, abs(1 - w1 - mn) / E1))
        for w in (0, 1, 2): n0, n1 = zip(*[(abs(W_[f][w][0]) / W_[f][w][1], abs(1 - W_[f][w][0]) / W_[f][w][1]) for f in (0, 1)]); print("%s: %s" % (("way 1", "way 2", "way 1 with WBM24")[w], "FAVOURS NEWTON" if max(n0) < 2 and min(n1) >= 3 else "LEANS NEWTON" if max(n0) < 2 and min(n1) >= 2 else "FAVOURS THE BOOST" if max(n1) < 2 and min(n0) >= 3 else "LEANS TO THE BOOST" if max(n1) < 2 and min(n0) >= 2 else "CANNOT TELL"))
