"""OLR1 step 2: put the new random points into the copied trees, and checks (b) and (c): the light round the places by bin and ring, against the lanes' old random points. No light of a lens is printed.
python3 -W ignore -B olr1_put.py -> trees new (places that pass the rule) and plain (places without a rule), olr1_put.out"""
import os, sys, shutil, subprocess; sys.dont_write_bytecode = True; ME = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(ME)); EXT = os.path.join(REPO, "_external_data"); UP = os.path.join(REPO, "closure_2026_12_22"); O1 = os.path.join(EXT, "olr1"); OUT = []; BAD = 0
os.environ["WFI7_CAT"] = os.path.join(EXT, "wfi10", "ML", "bgs-groups-dr1-v1.0.fits"); os.environ["WFI7_STORE"] = os.path.join(EXT, "kwh2"); sys.path[:0] = [os.path.join(UP, "WFI7_equal_mass_by_light"), os.path.join(UP, "CLF5_lone_galaxies_weigh_the_clock")]; sys.argv = ["x"]
import numpy as np, wfi7_shear as WS, wfi7_new as WN; from clf5_lib import ED, NR, BE, NB; from scipy.stats import chi2; WS.ED = WN.ED = ED; WS.NR = WN.NR = NR
def say(s=""): print(s, flush=True); OUT.append(s)
def test(ok, s):
    global BAD; BAD += not ok; say(("PASS " if ok else "FAIL ") + s)
L = {k: np.load(os.path.join(EXT, k, "lenses.npz")) for k in ("clf5", "kwh2")}; S = {k: dict(np.load(os.path.join(EXT, k, "sums.npz"))) for k in L}; Z = {k: v["z"] for k, v in L.items()}; TAG = {"0.2": {}, "0.3": dict(dz=.3), "left": {}, "far": dict(bins=(2, 3)), "box": dict(shape=1)}
NEW = {}
for rule in ("sight", "none"):
    f = np.load(f"{O1}/places_clf5_{rule}.npz"); NEW["clf5", rule] = {"R0.2": f["R"], "R0.3": f["R3"]}; f = np.load(f"{O1}/places_kwh2_{rule}.npz"); NEW["kwh2", rule] = {"R" + t: np.array([WN.join(f["R"][i], Z["kwh2"], **kw) for i in (0, 1)]) for t, kw in TAG.items()}
def light(R, k, pt, c):
    """light per ring round places, and its error from leaving out patches"""
    r = R.sum(0)[k]; n = int(pt.max()) + 1; a, w = (np.array([np.bincount(pt[k], r[:, q, i], n) for i in range(NR)]).T for q in (c, 2)); u = np.bincount(pt[k], minlength=n) > 0; a, w = a[u], w[u]; m = len(a); v = (a.sum(0) - a) / (w.sum(0) - w); return a.sum(0) / w.sum(0), v, m
SK = {"clf5": "KiDS", "kwh2": "DECADE"}; say("rings, kpc: " + " ".join(f"{a:.0f}-{b:.0f}" for a, b in zip(ED[:-1], ED[1:]))); say("light round places, Msun/pc^2, last four rings; the first eight by their mean")
for lane in L:
    pt = S[lane]["pt"]; b = L[lane]["b"]
    for rule in ("sight", "none"):
        tot = [0, 0]; dif = 0.
        for x in range(NB):
            k = b == x; y, v, m = light(NEW[lane, rule]["R0.2"], k, pt, 0); d = v - v.mean(0); C = (m - 1) / m * d.T @ d; e = np.sqrt(np.diag(C)); w = 1 / e[:8] ** 2; g = np.r_[w / w.sum(), np.zeros(NR - 8)]; q, vq, _ = light(NEW[lane, rule]["R0.2"], k, pt, 1); dq = vq - vq.mean(0); Cq = (m - 1) / m * dq.T @ dq; hq = float(q @ np.linalg.inv(Cq) @ q) * (m - NR - 2) / (m - 1); tot[0] += hq; tot[1] += NR
            say(f"{SK[lane]}, {rule}, bin {BE[x]}-{BE[x + 1]}: inside 216 kpc {g @ y:+.2f} +- {np.sqrt(g @ C @ g):.2f}; then " + " ".join(f"{a:+.2f}+-{s:.2f}" for a, s in zip(y[8:], e[8:])) + f"; cross shear chi-square {hq:.1f} for {NR}")
            if rule == "none":
                o, vo, _ = light(S[lane]["R0.2"], k, pt, 0); z_ = (v - vo) - (v - vo).mean(0); Cz = (m - 1) / m * z_.T @ z_; t = np.abs(y - o)[:11] / np.sqrt(np.diag(Cz))[:11]; dif = max(dif, t.max())
        test(chi2.sf(tot[0], tot[1]) > .01, f"(c) {SK[lane]}, {rule}: cross shear of the places, all bins, chi-square {tot[0]:.1f} for {tot[1]}, p {chi2.sf(tot[0], tot[1]):.3f}")
        if rule == "none": test(dif < 2.5, f"(b) {SK[lane]}: plain places against the old random points of the lane, largest difference among the 44 voting rings {dif:.1f} errors, line 2.5")
for tree, rule in (("new", "sight"), ("plain", "none")):
    T = f"{O1}/{tree}"
    if not os.path.isdir(T): subprocess.run(["bash", f"{O1}/run/tree.sh", tree], cwd=REPO, check=True)
    for lane in L: s = dict(S[lane]); s.update(NEW[lane, rule]); p = f"{T}/_external_data/{lane}/sums.npz"; assert not os.path.islink(p) and not os.path.islink(os.path.dirname(p)); np.savez(p + ".tmp.npz", **s); os.replace(p + ".tmp.npz", p)
    f = np.load(f"{O1}/places_lgl1_{rule}.npz"); p = f"{T}/_external_data/lgl1/sums_main.npz"; s = dict(np.load(os.path.join(EXT, "lgl1", "sums_main.npz"))); assert s["R0.2"].shape == f["R"].shape and int(s["NR"]) == 60; s["R0.2"], s["R0.3"] = f["R"], f["R3"]; np.savez(p + ".tmp.npz", **s); os.replace(p + ".tmp.npz", p); say(f"tree {tree}: random sums replaced in clf5, kwh2, lgl1 (main)")
say("ALL PASS" if not BAD else f"{BAD} FAIL"); say("OLR1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(ME + "/olr1_put.out", "w").write("\n".join(OUT) + "\n")
