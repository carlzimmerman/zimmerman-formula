"""HBM1 looks AFTER THE FACT (written after A and B were seen to differ). usage: hbm1_after.py LABEL...
 AasB   sample A read as sample B is: Leisman's published W50 and its error, B's detection rule
 AasB2  the same, only the galaxies RAW10 kept
 Bfast / Barec   sample B by telescope;  Bfar  B beyond 40 Mpc;  Afar  A within B's distance range is all of A, so not run"""
import sys, os, json, time, math, pickle, warnings; warnings.filterwarnings("ignore", category=RuntimeWarning)
import numpy as np, hbm1_lib as L
W = os.path.join(L.REPO, "_external_data", "hbm1"); K = "canonical"
LE = {"AGC " + r["AGC"]: r for r in L.vtab(os.path.join(L.REPO, "real_research", "data", "alfalfa_huds_leisman2017.tsv"))}
def asB(strong=False):
    rows = []
    for r in L.sample_A():
        if strong and r["weak"]: continue
        l = LE[r["name"]]; n = dict(r); n.update(W=float(l["W50"]), eW=float(l["e_W50"]), survey="ALFALFA"); rows.append(n)
    S = L.Sample(rows, np.array([L.width_like(r["W"], r["eW"], L.W50B) for r in rows]), "B"); S.setV(K, L.lawg(S.Mb, S.R, L.A0[K])); return S
def subB(f):
    B = L.sample_B(); S = pickle.load(open(os.path.join(W, "samples.pkl"), "rb"))["SB"]; return S.take(np.array([f(r) for r in B]))
J = dict(AasB=lambda: asB(), AasB2=lambda: asB(True), Bfast=lambda: subB(lambda r: r["survey"] == "FASHI"), Barec=lambda: subB(lambda r: r["survey"] != "FASHI"), Bfar=lambda: subB(lambda r: r["D"] > 40))
for lab in sys.argv[1:]:
    t = time.time(); S = J[lab](); fix = dict(dF=0.0) if lab in ("AasB", "AasB2", "Barec") else dict(dA=0.0) if lab == "Bfast" else {}
    lp, fr = L.make_lp(None, S, K, fix); c, d = L.sample(lp, fr, nw=48, nstep=2400, burn=900, seed=5)
    json.dump(dict(lab="after:" + lab, n=S.n, post=L.summ(c, fr), diag=d, sd=float(c[:, 0].std())), open(os.path.join(W, "run_after_" + lab + ".json"), "w")); print(lab, S.n, L.summ(c, fr)["D"], d, round(time.time() - t), flush=True)
