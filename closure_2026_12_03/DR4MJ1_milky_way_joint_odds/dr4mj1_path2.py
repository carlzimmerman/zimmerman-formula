#!/usr/bin/env python3
"""DR4MJ1 twin T5: an independent second path for the headline joint numbers (ln BF_J and Delta_J per R0; J3 and J4;
both footings). Separate code from dr4mj1.py: its own file parsing, explicit full covariance matrices inverted one by
one (no Sherman-Morrison), its own linear interpolation in s for KZD1, its own max-shifted sums for the marginals.
The model curves come from the same sealed machinery (MWB1 Sealed / LFL1 Halo), which is the record's only source.
POST HOC, information only. kappa = 1/2 and 5.41 FITTED; footings never pooled; Rule 6 stays ADOPTED; adopts nothing.
"""
import os, sys, json, math, importlib.util
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sp = importlib.util.spec_from_file_location("lfl1", os.path.join(ROOT, "closure_2026_11_28/LFL1_like_for_like_milky_way/lfl1_score.py"))
LF = importlib.util.module_from_spec(sp); sp.loader.exec_module(LF)
SE = LF.MW.Sealed(LF.MW.load_sealed()); HA = LF.Halo(SE)
grid = [float(x) for x in SE.sg]; floor = SE.floors["P2"]
R0LIST = (8.122, 8.178, 8.275, 8.34)
KPCM = 3.0856775814913673e19


def mean_exp(vals):
    """ln of the mean of exp(-x/2) over a flat list, with an explicit max shift."""
    t = [-0.5 * v for v in vals]; mx = max(t)
    return mx + math.log(sum(math.exp(a - mx) for a in t) / len(t))


def lin(xs, ys, x):
    for i in range(len(xs) - 1):
        if xs[i] <= x <= xs[i + 1]:
            w = (x - xs[i]) / (xs[i + 1] - xs[i]); return ys[i] * (1 - w) + ys[i + 1] * w
    raise ValueError(x)


cur = json.load(open(os.path.join(ROOT, "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/sb1_dr4_mwb1.json")))["curve"]
Rm, Vd, sd, nfrac = np.array(cur["R"]), np.array(cur["V"]), np.array(cur["sigma_stat"]), float(cur["norm_frac"])
kz = json.load(open(os.path.join(ROOT, "closure_2026_12_02/KZD1_vertical_force_self_built/kzd1_dr4.json")))
kp = json.load(open(os.path.join(ROOT, "closure_2026_12_02/KZD1_vertical_force_self_built/kzd1_predictions.json")))
cells = [(6.0, 1.1), (7.0, 1.1), (7.0, 2.0), (8.0, 1.1), (8.0, 2.0), (9.0, 1.1), (9.0, 2.0), (10.0, 1.1), (10.0, 2.0)]
ix = [[tuple(c) for c in kz["grid_cells"]].index(c) for c in cells]
kmeas = np.array([kz["Kz_grid"][i] for i in ix])
kcov = np.zeros((9, 9))
for a in range(9):
    kcov[a, a] += kz["Kz_grid_stat"][ix[a]] ** 2
for vec in kz["systematics"].values():
    v = np.array([vec[i] for i in ix]); kcov += np.outer(v, v)
ocr = json.load(open(os.path.join(ROOT, "closure_2026_12_02/OCR1_outer_curve_cepheids_rrlyrae/ocr1_dr4_prexm_results.json")))["headline"]["alt"]
qac = json.load(open(os.path.join(ROOT, "closure_2026_12_02/QAC1_quasar_solar_acceleration/qac1_dr4.json")))["score"]
slist = kp["s_list"]; labs = kp["s_labels"]


def chi2_curve(model, R0):
    """model(R) -> (NS, N) ; full covariance per s, inverted explicitly."""
    R = Rm * 8.122 / R0; M = model(R); out = []
    u = nfrac * Vd
    for j in range(len(grid)):
        C = np.diag(sd ** 2 + (floor * M[j]) ** 2) + np.outer(u, u)
        r = Vd - M[j]; out.append(float(r @ np.linalg.inv(C) @ r))
    return out


def chi2_kz(tab):
    nodes = [np.array(tab[f"B1_{l}"]["Kz_grid"], float).ravel()[ix] for l in labs]
    out = []
    for s in grid:
        mv = np.array([lin(slist, [n[c] for n in nodes], s) for c in range(9)])
        C = kcov + np.diag((0.05 * mv) ** 2); r = kmeas - mv
        out.append(float(r @ np.linalg.inv(C) @ r))
    return out


def run(foot):
    mods = [lambda R: SE.curve("RMv", foot, R)] + [(lambda i: (lambda R: HA.curve(str(i), foot, R)))(i) for i in range(4)]
    ktabs = [kp["predictions"][foot]["RMv"]] + [kp["predictions"]["footing_independent"]["LCDM_predicted"][f"M{i}"] for i in range(4)]
    res = {}
    cC = {(r, k): chi2_curve(mods[k], R0LIST[r]) for r in range(4) for k in range(5)}
    cK = {k: chi2_kz(ktabs[k]) for k in range(5)}
    cO, cQ = {}, {}
    for k in range(5):
        v30, v60 = mods[k](np.array([30.0])), mods[k](np.array([60.0]))
        cO[k] = [((ocr["s_corr"] - math.log(v60[j, 0] / v30[j, 0]) / math.log(2)) / ocr["sig_corr"]) ** 2 for j in range(len(grid))]
        v0 = mods[k](np.array([8.122]))
        for r in range(4):
            cQ[(r, k)] = [((qac["g_R"] - (v0[j, 0] * 1e3) ** 2 / (R0LIST[r] * KPCM)) / qac["sigma_total"]) ** 2 for j in range(len(grid))]
    for jn, useQ in (("J3", False), ("J4", True)):
        tot = {}
        for r in range(4):
            for k in range(5):
                tot[(r, k)] = [cC[(r, k)][j] + cK[k][j] + cO[k][j] + (cQ[(r, k)][j] if useQ else 0.0) for j in range(len(grid))]
        lnF = mean_exp([x for r in range(4) for x in tot[(r, 0)]])
        lnL = mean_exp([x for r in range(4) for k in range(1, 5) for x in tot[(r, k)]])
        deltas = [min(min(tot[(r, k)]) for k in range(1, 5)) - min(tot[(r, 0)]) for r in range(4)]
        res[jn] = dict(lnBF=lnF - lnL, delta=deltas)
    return res


if __name__ == "__main__":
    import subprocess
    p1 = json.loads(subprocess.run([sys.executable, "-I", "-B", os.path.join(HERE, "dr4mj1.py"), "--joint-only"], capture_output=True, text=True).stdout.strip().splitlines()[-1])
    lines = ["DR4MJ1 twin T5: independent second path vs dr4mj1.py (tolerance 1e-6). POST HOC, information only."]
    ok = True
    for foot in ("canonical", "alt"):
        r = run(foot)
        for j in ("J3", "J4"):
            dl = abs(r[j]["lnBF"] - p1[foot][j]); dd = max(abs(a - b) for a, b in zip(r[j]["delta"], p1[foot]["delta"][j]))
            ok &= dl < 1e-6 and dd < 1e-6
            lines.append(f"  [{foot}] {j}: path2 ln BF {r[j]['lnBF']:+.9f} (path1 {p1[foot][j]:+.9f}, |diff| {dl:.1e}); Delta " +
                         " / ".join(f"{x:+.6f}" for x in r[j]["delta"]) + f" (max |diff| {dd:.1e})")
    lines.append(f"T5 -> {'PASS' if ok else 'FAIL'}")
    print("\n".join(lines)); open(os.path.join(HERE, "dr4mj1_path2.out"), "w").write("\n".join(lines) + "\n")
