"""HBM1 main run. usage: hbm1.py prep | run LABEL... | sum      (labels: see JOBS)"""
import sys, os, json, math, time, io, contextlib, warnings; warnings.filterwarnings("ignore", category=RuntimeWarning)
import numpy as np, pickle, hbm1_lib as L
W = os.path.join(L.REPO, "_external_data", "hbm1"); PK = os.path.join(W, "samples.pkl")
LC2 = (("R1", "NFW"), ("R2", "DC14"))
def prep():
    A, B = L.sample_A(), L.sample_B(); LA = np.array([L.line_like(r["v"], r["f"], r["rms"], r["cz"]) for r in A]); assert np.isfinite(LA.max((1, 2, 3))).all()
    SA, SB = L.Sample(A, LA, "A"), L.Sample(B, np.array([L.width_like(r["W"], r["eW"], L.W50B) for r in B]), "B")
    B2 = [r for r in B if r["W20"] > 0]; S2 = L.Sample(B2, np.array([L.width_like(r["W20"], r["eW20"], L.W20B) for r in B2]), "B")
    d = os.path.join(L.REPO, "closure_2026_12_09", "LAW2_first_principles_search"); sys.path.insert(0, d); cwd = os.getcwd(); os.chdir(d)
    with contextlib.redirect_stdout(io.StringIO()):
        import law2_core as C
    os.chdir(cwd); LC = C.LC
    out = {}
    for S, rows in ((SA, A), (SB, B), (S2, B2)):
        for k, a0 in L.A0.items(): S.setV(k, L.lawg(S.Mb, S.R, a0)); S.setV(k + "x10", L.lawg(S.Mb, S.R, 10 * a0))
        ob = [dict(name=r["name"], R=np.array([r["R"]]), gbar=np.array([L.G * r["Mb"] * L.MSUN / (r["R"] * L.KPC) ** 2]), gobs=np.array([1e-12]), lMs=math.log10(r["Ms"]), lMHI=math.log10(r["Mg"] / 1.33), lMb=math.log10(r["Mb"]), rh=max(r["rh"], .05), s=.2) for r in rows]
        for rel, prof in LC2:
            ref = np.array(LC["run_lcdm"](ob, rel, prof, {}, 11)[2], float); S.setV(rel + prof, ref); print(S.kind, S.n, rel, prof, "median log10 (halo pull / law pull)", round(float(np.median(ref - L.lawg(S.Mb, S.R, L.A0["canonical"]))), 3))
    sysx = {}
    for lab, S, rows in (("A", SA, A), ("B", SB, B)):
        Ms, Mg = np.array([r["Ms"] for r in rows]), np.array([r["Mg"] for r in rows]); g0 = L.lawg(Ms + Mg, S.R, L.A0["canonical"])
        sysx[lab] = dict(stars=float(np.median(L.lawg(1.5 * Ms + Mg, S.R, L.A0["canonical"]) - g0)), gas=float(np.median(L.lawg(Ms + 1.1 * Mg, S.R, L.A0["canonical"]) - g0)),
                         H0=float(np.median(L.lawg((Ms + Mg) * (70 / 73) ** 2, S.R * 70 / 73, L.A0["canonical"]) + math.log10(70 / 73) - g0)), disc=.025)
    from types import SimpleNamespace
    ld = lambda S, rows: 0
    pickle.dump(dict(SA=SA, SB=SB, S2=S2, weak=[r["weak"] for r in A], sys=sysx), open(PK, "wb")); print("outside errors", sysx)
    import csv                                            # control 4: RAW10's own row
    R = list(csv.DictReader(open(os.path.join(L.R10, "raw10_table.csv")))); f = lambda k: np.array([float(r[k]) for r in R if r["kind"] == "hud"]); q = f("q"); si = np.maximum(np.sqrt(1 - np.clip((q * q - .09) / .91, 0, 1)), math.sin(math.radians(10)))
    go = (0.926 * f("W50") / 2 / si * 1e3) ** 2 / (f("R_kpc") * L.KPC); print("control 4, RAW10 row:", [round(float(np.median(np.log10(go) - L.lawg(f("Mb"), f("R_kpc"), a))), 3) for a in L.A0.values()])
def jobs(ft):
    J = {"joint": {}, "A": dict(only="A"), "B": dict(only="B"), "f1": dict(fix=dict(f=1.0)), "noadc": dict(opt=dict(adc=False)), "q02": dict(fix=dict(q0=.2)), "q05": dict(fix=dict(q0=.5)), "nodet": dict(opt=dict(det=False)), "sig10": dict(sigp=(10, 1.5)),
         "W20": dict(W20=True), "f0": dict(fix=dict(f=0.0)), "g0": dict(fix=dict(gA=0.0, gB=0.0)), "Astrong": dict(strong=True), "x10": dict(key=ft + "x10")}
    if ft == "canonical": J.update({"halo_" + a + b: dict(key=a + b) for a, b in LC2})
    return J
def run(labels):
    d = pickle.load(open(PK, "rb"))
    for lab in labels:
        ft, j = lab.split(":"); o = jobs(ft)[j]; t = time.time(); a, b = d["SA"], d["S2"] if o.get("W20") else d["SB"]
        if o.get("strong"): a = a.take(~np.array(d["weak"]))
        if o.get("only") == "A": b = None
        if o.get("only") == "B": a = None
        lp, fr = L.make_lp(a, b, o.get("key", ft), o.get("fix"), o.get("sigp", (7.5, 1.5)), o.get("opt")); big = j in ("joint", "A", "B")
        c, dg = L.sample(lp, fr, nw=40 if big else 32, nstep=4000 if big else 2400, burn=1200 if big else 900, seed=77); r = dict(lab=lab, post=L.summ(c, fr), diag=dg, sd=float(c[:, 0].std()), corr={L.NM[k]: round(float(np.corrcoef(c[:, 0], c[:, i])[0, 1]), 2) for i, k in enumerate(fr)})
        json.dump(r, open(f"{W}/run_{ft}_{j}.json", "w")); print(lab, "done", f"{time.time()-t:.0f} s", dg, flush=True)
if __name__ == "__main__":
    if sys.argv[1] == "prep": prep()
    elif sys.argv[1] == "run": run(sys.argv[2:])
