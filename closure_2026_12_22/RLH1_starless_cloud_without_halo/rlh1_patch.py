"""RLH1: how firm is the patch width? The law with the thin-gas rule, with the own temperature curve, and by hydrogen mass. Usage: python3 -I rlh1_patch.py"""
import sys, os, math, json
L = os.path.dirname(os.path.abspath(__file__)); src = open(os.path.join(L, "rlh1.py")).read().split("# ---- K1, K2")[0].replace("os.path.dirname(os.path.abspath(__file__))", "L"); sys.argv = ["x"]; exec(src)
T0_, G0_ = TT.copy(), GAM.copy(); n0 = np.geomspace(1.2e-3, .5, 56); R = {}
print("patch width kpc / true centre column, at hydrogen masses 3e5, 4.89e5, 1e6, 3.39e6, 3.98e6 Msun")
for ft, a0 in A0.items():
    for tag, cut, hot, u in (("all gas feeds", 0, 1, "HM01"), ("thin gas below 5.4e-5 does not", 5.4e-5, 1, "HM01"), ("below 4e-4 does not", 4e-4, 1, "HM01"), ("below 6.6e-4 does not", 6.6e-4, 1, "HM01"), ("all gas, 1.2 times hotter", 0, 1.2, "HM01"), ("all gas, 1.2 times cooler", 0, 1 / 1.2, "HM01"), ("all gas, background HM12", 0, 1, "HM12")):
        TT, GAM = T0_ * hot, G0_; r, Y, M = solve(n0, a0, cut=cut); e = share(u, "A")[0]; cl = [Cloud(r, Y[:, k], e) for k in range(len(n0)) if n0[k] > 1.3 * cut]; hm = np.log([c.M for c in cl]); i = np.argsort(hm); g = lambda v, m: float(np.exp(np.interp(math.log(m), hm[i], np.log(np.maximum(v, 1e-6))[i])))
        out = [(g(np.array([c.fw for c in cl]), m), g(np.array([c.N0 for c in cl]), m)) for m in (3e5, 4.89e5, 1e6, 3.39e6, 3.98e6)]; R[f"{ft}|{tag}"] = out; print(f"{ft:9s} {tag:32s} " + "   ".join(f"{a:.2f} / {b:.1e}" for a, b in out))
json.dump(R, open(os.path.join(L, "rlh1_patch.json"), "w"), indent=1)
