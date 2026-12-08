#!/usr/bin/env python3
"""EBM3: a co-moving unbound population fitted to Devine's ten published tail counts, asked to predict the rest.
Criteria: EBM3_CRITERIA.md (committed alone first). Reuses EBM1 and EBM2 helpers unchanged (sha256-checked) and
EBM2's A = 0 cells as paired zero points (same three base mocks). Stages, one thread, niced:
  python3 -I -B ebm3.py --smoke     (throwaway seed and made-up parameters: plumbing only, no fit, not graded)
  python3 -I -B ebm3.py --mocks  > ebm3_mocks.out      (fits the population to the tail, builds the mocks)
  python3 -I -B ebm3.py --fit    > ebm3_fit.out
  python3 -I -B ebm3.py --words  > ebm3_words.out
  python3 -I -B ebm3.py --mutate > ebm3_MUTATE.out
"""
import sys
sys.dont_write_bytecode = True
import argparse, csv, hashlib, importlib.util, json, math
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
EBM2 = REPO / "closure_2026_12_08/EBM2_rising_tail_planted_mocks"
EBM2_SHA = "a9936c3541d0f9aeec38072ca956c154b5cc8411e99e3446dbc0fd11d23fc865"
SEEDS = [3101, 3102, 3103]
SIG = np.round(np.arange(0.05, 1.0001, 0.01), 2)
F0 = np.round(np.arange(0.0, 0.00601, 0.0002), 4)
KG = np.arange(0.0, 3001.0, 2.0)
C_REAL = [(1.0019, 0.0195), (1.0044, 0.0225), (1.0093, 0.0201), (1.0882, 0.0351)]     # his four widest bins
STEP_LINE = 1.0531
R_O = {"canonical": (1.1700, 0.0500), "alt": (1.1625, 0.0525)}
R_H = {"canonical": (1.0188, 0.0334), "alt": (1.0183, 0.0325)}
S_SLOPE = {"canonical": 0.5969, "alt": 0.6126}
BANDS = ((1.5, 2.0), (2.0, 2.5), (2.5, 3.0))
TAIL3 = [59, 28, 22]


def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def I5(x): return int(round(x * 1e5))


def load():
    if sha(EBM2 / "ebm2.py") != EBM2_SHA: raise SystemExit("ebm2.py sha256 differs")
    sp = importlib.util.spec_from_file_location("ebm2", EBM2 / "ebm2.py")
    M = importlib.util.module_from_spec(sp); sp.loader.exec_module(M)
    E = M.load_ebm1(); E.ROWS = HERE / "rows"
    return M, E


def his_pairs(E, P):
    if sha(E.HIS_CAT) != E.HIS_CAT_SHA: raise SystemExit("his catalogue differs")
    rows = list(csv.DictReader(open(E.HIS_CAT, newline="")))
    t1 = np.array([str(r["tier1"]).strip().lower() in ("1", "true", "t", "yes") for r in rows])
    f = lambda k: np.array([float(r[k]) for r in rows])
    s_au, v2d, mt = f("s_au"), f("v_2d_kms"), f("mass_tot_msun")
    vc = np.sqrt(P.G * mt * P.MSUN / (s_au * P.AU)) / 1e3                      # km/s
    vt = v2d / vc
    k = t1 & (vt < 3.0)
    return s_au[k], vt[k], vc[k]


def gauss_p(vc, sig, a, b): return np.exp(-(a * vc) ** 2 / (2 * sig ** 2)) - np.exp(-(b * vc) ** 2 / (2 * sig ** 2))


def weights(E, law):
    lo, hi = E.EDGES_AU[:-1], E.EDGES_AU[1:]
    w = (hi ** 2 - lo ** 2) if law == "area" else (hi - lo)
    return w / w[-1]


def bin_data(E, s, vt):
    N = np.array([np.sum((s >= E.EDGES_AU[i]) & (s < E.EDGES_AU[i + 1])) for i in range(10)], float)
    t = np.array([np.sum((s >= E.EDGES_AU[i]) & (s < E.EDGES_AU[i + 1]) & (vt >= 1.5)) for i in range(10)], float)
    return N, t


def bin_probs(E, s, vc, sig):
    pk, pt, bands = [], [], []
    for i in range(10):
        x = vc[(s >= E.EDGES_AU[i]) & (s < E.EDGES_AU[i + 1])]
        pk.append(float(np.mean(gauss_p(x, sig, 0.0, 3.0)))); pt.append(float(np.mean(gauss_p(x, sig, 1.5, 3.0))))
        bands.append([float(np.mean(gauss_p(x, sig, a, b))) for a, b in BANDS])
    return np.array(pk), np.array(pt), np.array(bands)


def fit_pop(E, s, vt, vc, law="area", sig_fixed=None):
    N, t = bin_data(E, s, vt); w = weights(E, law); prof = {}
    for sig in (SIG if sig_fixed is None else [sig_fixed]):
        pk, pt, _ = bin_probs(E, s, vc, sig)
        T = KG[None, :, None] * (w * pt)[None, None, :] + F0[:, None, None] * N[None, None, :]
        chi = ((t[None, None, :] - T) ** 2 / np.maximum(T, 1.0)).sum(-1)
        i = np.unravel_index(int(chi.argmin()), chi.shape)
        prof[float(sig)] = (float(chi[i]), float(KG[i[1]]), float(F0[i[0]]))
    sig = min(prof, key=lambda k: prof[k][0]); chi, K, f0 = prof[sig]
    ok = sorted(k for k in prof if prof[k][0] <= chi + 1.0)
    pk, pt, bands = bin_probs(E, s, vc, sig)
    p7 = float(np.mean(np.random.default_rng(7).chisquare(7, 2_000_000) > chi))
    # P5: band fractions over bins >= 2 kAU, population plus floor (the floor carries his own shape)
    pop_b = (K * w[5:, None] * bands[5:]).sum(0); fl = f0 * N[5:].sum() * np.array(TAIL3) / sum(TAIL3)
    fr = (pop_b + fl) / (pop_b + fl).sum(); n3 = sum(TAIL3)
    chi5 = float(sum((c - n3 * e) ** 2 / (n3 * e) for c, e in zip(TAIL3, fr)))
    return {"law": law, "sigma_v": sig, "K": K, "f0": f0, "chi2": round(chi, 3), "p_7dof": p7,
            "sigma_range_dchi2_1": [ok[0], ok[-1]], "at_grid_edge": bool(sig in (SIG[0], SIG[-1]) or K >= KG[-1] or f0 >= F0[-1]),
            "N_his": N.tolist(), "t_his": t.tolist(), "T_model": [round(float(x), 2) for x in K * w * pt + f0 * N],
            "share_of_bin": [round(float(x), 4) for x in K * w * pk / N], "p_kept": pk.tolist(), "w": w.tolist(),
            "P5": {"model_fractions": [round(float(x), 4) for x in fr], "his_counts": TAIL3, "chi2_2dof": round(chi5, 2),
                   "p": math.exp(-chi5 / 2), "word": "PASS" if math.exp(-chi5 / 2) >= 0.01 else "FAIL"}}


def add_pop(E, base, par, his_tail, seed, mutate=False):
    rng = np.random.default_rng([seed, 31 + int(mutate)])
    s, vt = base["s_au"], base["vt"]; vc = base["vp_kms"] / base["vt"]; sig = par["sigma_v"]
    ai, av, npop, nfl = [], [], [], []
    for b in range(10):
        inb = np.flatnonzero((s >= E.EDGES_AU[b]) & (s < E.EDGES_AU[b + 1]) & (vt < 3.0))
        Nh = par["N_his"][b]; pop_h = par["K"] * par["w"][b] * par["p_kept"][b]; fl_h = par["f0"] * Nh
        Bb = Nh - pop_h - fl_h
        m, nf = int(round(len(inb) * pop_h / Bb)), int(round(len(inb) * fl_h / Bb))
        npop.append(m); nfl.append(nf)
        if m:
            pkj = gauss_p(vc[inb], sig, 0.0, 3.0); j = rng.choice(inb, m, p=pkj / pkj.sum())
            if mutate: v = vt[rng.choice(inb, m)]
            else:
                u = rng.random(m) * gauss_p(vc[j], sig, 0.0, 3.0)
                v = sig * np.sqrt(-2.0 * np.log1p(-u)) / vc[j]
            ai.append(j); av.append(v)
        if nf:
            j = rng.choice(inb, nf); ai.append(j)
            av.append(vt[rng.choice(inb, nf)] if mutate else rng.choice(his_tail, nf))
    ai = np.concatenate(ai).astype(int) if ai else np.empty(0, int); av = np.concatenate(av) if av else np.empty(0)
    out = {k: np.concatenate([base[k], base[k][ai]]) for k in ("s_au", "M1", "M2", "d_obs")}
    out["vt"] = np.concatenate([base["vt"], av]); out["vp_kms"] = np.concatenate([base["vp_kms"], av * vc[ai]])
    out["n_U"] = int(len(ai)); out["n_pop"] = npop; out["n_floor"] = nfl
    return out


def cell(M, E, u, ref):
    c = M.stat_cell(E, u, ref); c["n_pop"] = u["n_pop"]; c["n_floor"] = u["n_floor"]; return c


def do_mocks(smoke=False):
    M, E = load(); P = E.pipe()
    s, vt, vc = his_pairs(E, P)
    his_tail = vt[(s >= 2000.0) & (vt >= 1.5)]
    ref_mock = E.make_mock(P, E.REF_SEED, "N", 0.0); ref = E.his_stat(ref_mock["s_au"], ref_mock["vt"])
    if smoke:
        N, t = bin_data(E, s, vt); w = weights(E, "area"); pk, pt, _ = bin_probs(E, s, vc, 0.30)
        par = {"sigma_v": 0.30, "K": 100.0, "f0": 0.001, "N_his": N.tolist(), "w": w.tolist(), "p_kept": pk.tolist()}
        base = E.make_mock(P, 31337, "N", 0.0); u = add_pop(E, base, par, his_tail, 31337)
        print("smoke (made-up parameters, throwaway seed): members", u["n_pop"], "floor", u["n_floor"],
              "v~ max %.3f" % u["vt"][len(base["vt"]):].max(), "N_his", [int(x) for x in N], "t_his", [int(x) for x in t])
        return
    z = json.load(open(EBM2 / "ebm2_mocks.json"))["cells"]
    pop = fit_pop(E, s, vt, vc)
    out = {"pop": pop, "cells": {}, "rows": {}, "info_pop": {}}
    print("POP", json.dumps({k: pop[k] for k in ("sigma_v", "K", "f0", "chi2", "p_7dof", "sigma_range_dchi2_1", "at_grid_edge",
                                                  "t_his", "T_model", "share_of_bin", "P5")}), flush=True)
    variants = {"CMlo": fit_pop(E, s, vt, vc, sig_fixed=pop["sigma_range_dchi2_1"][0]),
                "CMhi": fit_pop(E, s, vt, vc, sig_fixed=pop["sigma_range_dchi2_1"][1]),
                "CMflat": fit_pop(E, s, vt, vc, law="flat")}
    for k, v in variants.items():
        out["info_pop"][k] = v
        print("POP", k, json.dumps({q: v[q] for q in ("sigma_v", "K", "f0", "chi2", "p_7dof", "share_of_bin")}), flush=True)
    for seed in SEEDS:
        base = E.make_mock(P, seed, "N", 0.0)
        chk = M.stat_cell(E, dict(base, n_U=0), ref)["C_wide"]
        assert abs(chk - z[M.name("N", "S1", 0.0, seed)]["C_wide"]) < 1e-12, "base mock differs from EBM2's"
        todo = [("CM", pop)] + ([(k, v) for k, v in variants.items()] if seed == SEEDS[0] else [])
        for tag, par in todo:
            nm = f"N_{tag}_s{seed}"; u = add_pop(E, base, par, his_tail, seed)
            out["cells"][nm] = cell(M, E, u, ref); out["rows"][nm] = E.write_row(nm, u, vt_cut=3.0)
            print(nm, "members", sum(u["n_pop"]), u["n_pop"][5:], "floor", sum(u["n_floor"]), "rows", out["rows"][nm],
                  "C_wide %.4f" % out["cells"][nm]["C_wide"], "tail", [round(x, 4) for x in out["cells"][nm]["f_tail"][5:]], flush=True)
    json.dump(out, open(HERE / "ebm3_mocks.json", "w"), indent=1)


def do_fit():
    M, E = load()
    if sha(E.PIPE) != E.PIPE_SHA: raise SystemExit("pipeline sha256 differs")
    for nm in json.load(open(HERE / "ebm3_mocks.json"))["rows"]:
        _, rc, dt = E.fit_one(nm); print(nm, rc, f"{dt:.0f} s", flush=True)


def w_p1(shift, s):
    if 100000 + I5(shift) >= I5(STEP_LINE): return "PREDICTS THE STEP"
    if I5(shift) <= max(2 * I5(s), 2000): return "NO STEP"
    return "PART OF THE STEP"


def w_p2(Do, s, Ro, sRo):
    if 100000 + I5(Do) >= I5(Ro) - I5(sRo): return "REPRODUCES OUR READING"
    if I5(Do) <= max(2 * I5(s), 2000): return "DOES NOT MOVE OURS"
    return "CARRIES PART"


def w_primary(p2, p3, p4):
    if p2 == "REPRODUCES OUR READING" and p3 and p4: return "A CO-MOVING POPULATION FITTED TO THE TAIL ACCOUNTS FOR BOTH READINGS"
    if p2 == "DOES NOT MOVE OURS": return "IT DOES NOT ACCOUNT FOR THEM"
    return "IT ACCOUNTS FOR PART"


def shifts(M, E, tag, seeds, mk, z, zf, f):
    """Paired shifts against EBM2's A = 0 cells for one footing."""
    a0 = lambda s: M.name("N", "S1", 0.0, s)
    fit = {s: E.read_fit(f"N_{tag}_s{s}")[f] for s in seeds}
    Do, sDo, dl = M.paired([zf[a0(s)][f]["g"] for s in seeds], [fit[s]["g"] for s in seeds], 0.0025)
    Dh, sDh, hl = M.paired([z[a0(s)]["C_wide"] / S_SLOPE[f] for s in seeds], [mk[f"N_{tag}_s{s}"]["C_wide"] / S_SLOPE[f] for s in seeds], 0.003)
    Dc = [M.paired([z[a0(s)]["C"][b] for s in seeds], [mk[f"N_{tag}_s{s}"]["C"][b] for s in seeds], 0.003) for b in (6, 7, 8, 9)]
    return {"D_o": round(Do, 5), "s_Do": round(sDo, 5), "pairs_o": dl, "D_h": round(Dh, 5), "s_Dh": round(sDh, 5),
            "kappa": round(float(np.mean([fit[s]["kappa"] for s in seeds])), 4),
            "G_abs": round(float(np.mean([fit[s]["g"] for s in seeds])), 5),
            "C_shift": [round(x[0], 5) for x in Dc], "C_shift_err": [round(x[1], 5) for x in Dc]}


def do_words():
    M, E = load(); m = json.load(open(HERE / "ebm3_mocks.json")); mk = m["cells"]; pop = m["pop"]
    z = json.load(open(EBM2 / "ebm2_mocks.json"))["cells"]; e2 = json.load(open(EBM2 / "ebm2.json")); zf = e2["fits"]
    out = {"pop": pop, "info_pop": m["info_pop"], "EBM2_controls": {"K2": e2["K2"]["word"]}, "footings": {}, "lean": {}}
    print("population:", json.dumps({k: pop[k] for k in ("sigma_v", "K", "f0", "chi2", "p_7dof", "sigma_range_dchi2_1", "at_grid_edge")}))
    print("  his tail counts", [int(x) for x in pop["t_his"]], "model", pop["T_model"]); print("  share of bin", pop["share_of_bin"])
    print("  P5", json.dumps(pop["P5"]))
    for f in ("canonical", "alt"):
        Ro, sRo = R_O[f]; Rh, sRh = R_H[f]
        x = shifts(M, E, "CM", SEEDS, mk, z, zf, f)
        p1 = w_p1(x["C_shift"][3], x["C_shift_err"][3]); p2 = w_p2(x["D_o"], x["s_Do"], Ro, sRo)
        lines3 = [I5(c) + 2 * I5(e) for c, e in C_REAL[:3]]
        p3 = all(100000 + I5(x["C_shift"][i]) <= lines3[i] for i in range(3))
        p4 = 100000 + I5(x["D_h"]) <= I5(Rh) + 2 * I5(sRh)
        pw = w_primary(p2, p3, p4); k1 = e2["footings"][f]["K1"]
        flags = []
        if pop["p_7dof"] < 0.01: flags.append("TAIL FIT POOR")
        if pop["P5"]["word"] != "PASS": flags.append("TAIL SHAPE NOT HIS")
        if not (0.95 < x["kappa"] < 1.05): flags.append("KAPPA OUTSIDE THE FROZEN WINDOW")
        info = {t: shifts(M, E, t, SEEDS[:1], mk, z, zf, f) for t in ("CMlo", "CMhi", "CMflat")}
        out["footings"][f] = {"K1_from_EBM2": k1, "CM": x, "P1": p1, "P2": p2, "P3": "INNER BINS STAY FLAT" if p3 else "INNER BINS LIFTED",
                              "P4": "HIS READING KEPT" if p4 else "HIS READING NOT KEPT", "PRIMARY": pw, "flags": flags,
                              "share_of_our_excess": round(x["D_o"] / (Ro - 1), 3), "info": info}
        out["lean"][f] = {"dO": I5(x["D_o"]), "sO": I5(x["s_Do"]), "rO": I5(Ro), "srO": I5(sRo), "dH": I5(x["D_h"]), "rH": I5(Rh),
                          "srH": I5(sRh), "c": [100000 + I5(v) for v in x["C_shift"][:3]], "l": lines3,
                          "p2": ["REPRODUCES OUR READING", "DOES NOT MOVE OURS", "CARRIES PART"].index(p2), "p3": p3, "p4": p4,
                          "primary": ["A CO-MOVING POPULATION FITTED TO THE TAIL ACCOUNTS FOR BOTH READINGS", "IT DOES NOT ACCOUNT FOR THEM",
                                      "IT ACCOUNTS FOR PART"].index(pw)}
        print(f"== {f}: K1 (EBM2) {k1} | PRIMARY: {pw} | flags {flags}")
        print(f"   P2 ours: T_o {1 + x['D_o']:.4f} +- {x['s_Do']:.4f} (pairs {x['pairs_o']}, abs {x['G_abs']:.4f}, kappa {x['kappa']}) -> {p2};"
              f" share of our excess {out['footings'][f]['share_of_our_excess']}")
        print(f"   P1 his widest bin: C_4 {1 + x['C_shift'][3]:.4f} +- {x['C_shift_err'][3]:.4f} (his 1.0882 +- 0.0351) -> {p1}")
        print(f"   P3 inner bins: {[round(1 + v, 4) for v in x['C_shift'][:3]]} against lines {[v / 1e5 for v in lines3]} -> {out['footings'][f]['P3']}")
        print(f"   P4 his pooled: T_h {1 + x['D_h']:.4f} +- {x['s_Dh']:.4f} -> {out['footings'][f]['P4']}")
        for t, v in info.items():
            ip = m["info_pop"][t]
            print(f"   info {t}: sigma_v {ip['sigma_v']}, K {ip['K']}, f0 {ip['f0']}, chi2 {ip['chi2']}: T_o {1 + v['D_o']:.4f}, C_4 {1 + v['C_shift'][3]:.4f},"
                  f" T_h {1 + v['D_h']:.4f}, kappa {v['kappa']}")
    json.dump(out, open(HERE / "ebm3.json", "w"), indent=1)


def do_mutate():
    M, E = load(); P = E.pipe(); m = json.load(open(HERE / "ebm3_mocks.json")); pop = m["pop"]
    z = json.load(open(EBM2 / "ebm2_mocks.json"))["cells"]; zf = json.load(open(EBM2 / "ebm2.json"))["fits"]
    s, vt, vc = his_pairs(E, P); his_tail = vt[(s >= 2000.0) & (vt >= 1.5)]
    ref_mock = E.make_mock(P, E.REF_SEED, "N", 0.0); ref = E.his_stat(ref_mock["s_au"], ref_mock["vt"])
    mk = {}
    for seed in SEEDS:
        base = E.make_mock(P, seed, "N", 0.0); nm = f"N_CMmut_s{seed}"; u = add_pop(E, base, pop, his_tail, seed, mutate=True)
        mk[nm] = cell(M, E, u, ref); E.write_row(nm, u, vt_cut=3.0)
        _, rc, dt = E.fit_one(nm); print(nm, "members", u["n_U"], rc, f"{dt:.0f} s", flush=True)
    out = {"cells": mk, "footings": {}}
    for f in ("canonical", "alt"):
        x = shifts(M, E, "CMmut", SEEDS, mk, z, zf, f)
        p1 = w_p1(x["C_shift"][3], x["C_shift_err"][3]); p2 = w_p2(x["D_o"], x["s_Do"], *R_O[f])
        ok = (p2 == "DOES NOT MOVE OURS") and (p1 == "NO STEP")
        out["footings"][f] = {"CMmut": x, "P1": p1, "P2": p2, "reads_as_required": ok}
        print(f"== MUTATE {f}: P2 {p2} (D_o {x['D_o']:+.4f} +- {x['s_Do']:.4f}) | P1 {p1} (shift {x['C_shift'][3]:+.4f} +- {x['C_shift_err'][3]:.4f})"
              f" | reads as required: {ok}")
    json.dump(out, open(HERE / "ebm3_MUTATE.json", "w"), indent=1)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    for k in ("smoke", "mocks", "fit", "words", "mutate"): ap.add_argument("--" + k, action="store_true")
    a = ap.parse_args()
    if a.smoke: do_mocks(smoke=True)
    if a.mocks: do_mocks()
    if a.fit: do_fit()
    if a.words: do_words()
    if a.mutate: do_mutate()
