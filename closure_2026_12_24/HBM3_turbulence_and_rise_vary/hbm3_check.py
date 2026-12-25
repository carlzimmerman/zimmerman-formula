"""the new likelihood with all weight on one node must equal HBM1's own function there"""
import numpy as np, time, hbm3, os; L = hbm3.L; hbm3.setFW(); d = hbm3.pickle.load(open(hbm3.hbm2.W + "/samples.pkl", "rb"))
L.SF, L.TF = hbm3.SG, hbm3.TG; mv = lambda T: np.ascontiguousarray(np.moveaxis(T, (-2, -1), (0, 1))); L.F50A, L.F50B = mv(hbm3.FW["A"]), mv(hbm3.FW["B"])
for n, k in (("A", "SA"), ("C", "C")):
    p = f"{hbm3.W}/LL_{n}_3.npy"
    if not os.path.exists(p): print(n, "table not there yet"); continue
    LL = np.load(p).astype(float); S = d[k]; S.LL = mv(LL); X = hbm3.S3(S, LL, hbm3.SG, hbm3.TG); print(n, "finite", np.isfinite(LL).all())
    for D, s, f, sg, rt in ((0, .3, .5, 8., .5), (-.5, .3, .5, 8., .5), (-.5, .1, .9, 9., .74), (.2, .05, .1, 6., .26)):
        a = L.loglike(S, "canonical", D, s, f, 1., sg, rt, .3, .1, (5.5, 0, .2, .08)); t = time.time(); b = hbm3.loglike(X, "canonical", D, s, f, 1., sg, rt, .3, .1, .03, .003, (5.5, 0, .2, .08), dict(adc=True, det=True)); t1 = time.time()
        c = hbm3.loglike(X, "canonical", D, s, f, 1., sg, rt, .3, .1, 1., .2, (5.5, 0, .2, .08), dict(adc=True, det=True)); print(n, D, s, f, sg, rt, "HBM1 %.2f new %.2f | with spread %.2f, %.1f ms" % (a, b, c, 1e3 * (time.time() - t1)))
