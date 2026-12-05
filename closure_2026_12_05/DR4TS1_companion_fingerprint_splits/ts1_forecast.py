#!/usr/bin/env python3
"""DR4TS1 forecasts (criteria FROZEN_CRITERIA.md, 2fed88a0a8, sections 3-4).  Mock skies only: no data vtilde is formed here.
Every non-REF sky analysed exactly as the data (rule M, REF subtracted with the sky's own masks); per test and family the mean and
SD of the headline statistic; separations boost vs companions; known answers KA1, KA2 and the T4 twin TW-4.
  caffeinate -i nice -n 17 python3 -I -B ts1_forecast.py [--nproc 2]
POST HOC, information only. The registered Gaia DR4 wide-binary label stays UNDECIDED on both footings.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import argparse, json, math, os, time
import multiprocessing as mp
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ts1_lib as Y  # noqa: E402
sys.path.pop(0)
L = Y.L
PARTS = os.path.join(Y.WORK, "parts")
GL = {}
lines = []
FAM_ORDER = ["N", "C", "HI", "LO", "Tc1", "Ta1", "Tc2", "Ta2", "LEAK"]


def P(s=""):
    print(s, flush=True); lines.append(s)


def part(t, fam, k):
    return np.load(os.path.join(PARTS, f"{t}_{fam}_{k:03d}.npz"))


def one(arg):
    t, fam, k, scale = arg
    z = part(t, fam, k)
    obs = dict(sk=z["sk"], dist=z["dist"], g1=z["g1"], g2=z["g2"])
    sky = {}
    for key in ("nss1", "nss2", "S1", "S2"):
        if key in z.files:
            sky[key] = z[key].astype(float) if key.startswith("S") else z[key]
    vt = z["vt"] * scale
    st, _ = Y.analyse(vt, z["sk"], obs, GL["pin"][t], t, GL["ref"][t], sky=sky)
    return arg, {k2: v["Y"] for k2, v in st.items()}, {k2: [v.get("nA"), v.get("nB")] for k2, v in st.items()}, \
        {k2: [v.get("PA"), v.get("PB"), v.get("core"), v.get("tail")] for k2, v in st.items()}


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--nproc", type=int, default=2)
    a = ap.parse_args()
    t0 = time.time()
    P("DR4TS1 forecasts on mock skies (no data vtilde formed). " + Y.HDR)
    smp = L.load()
    model = Y.Model()
    GL["pin"], GL["ref"] = {}, {}
    for t in ("U", "V"):
        GL["pin"][t] = Y.pair_inputs(smp[t], t)
        VT = np.stack([part(t, "REF", k)["vt"] for k in range(64)]); SK = np.stack([part(t, "REF", k)["sk"] for k in range(64)])
        GL["ref"][t] = Y.Ref(VT, SK, model)
    del smp
    jobs = []
    for t in ("U", "V"):
        for fam in FAM_ORDER:
            for k in range(Y.NSKY[t][fam]):
                jobs.append((t, fam, k, 1.0))
        for k in range(Y.NSKY[t]["N"]):
            jobs.append((t, "N", k, 1.10))
    R = {}
    with mp.get_context("fork").Pool(a.nproc) as Pp:
        for i, (arg, ys, ns, ps) in enumerate(Pp.imap_unordered(one, jobs, chunksize=1)):
            R[arg] = (ys, ns, ps)
            if (i + 1) % 25 == 0:
                print(f"  {i + 1}/{len(jobs)} skies analysed ({time.time() - t0:.0f} s)", flush=True)
    out = {"families": {}, "KA1": {}, "KA2": {}, "TW4": {}, "sep": {}, "power": {}, "counts": {}}
    for t in ("U", "V"):
        keys = sorted(R[(t, "N", 0, 1.0)][0].keys())
        fam_stats = {}
        for fam in FAM_ORDER:
            K = Y.NSKY[t][fam]
            arr = {k2: np.array([R[(t, fam, k, 1.0)][0][k2] for k in range(K)], float) for k2 in keys}
            fam_stats[fam] = {k2: dict(mu=float(np.nanmean(v)), sd=float(np.nanstd(v, ddof=1)), sem=float(np.nanstd(v, ddof=1) / math.sqrt(np.isfinite(v).sum())),
                                       n=int(np.isfinite(v).sum())) for k2, v in arr.items()}
            cnt = {k2: np.array([R[(t, fam, k, 1.0)][1][k2] for k in range(K)], float) for k2 in keys}
            out["counts"].setdefault(t, {})[fam] = {k2: [float(np.nanmean(c[:, 0])) if c.ndim == 2 and np.isfinite(c[:, 0].astype(float)).any() else None,
                                                         float(np.nanmean(c[:, 1])) if c.ndim == 2 and np.isfinite(c[:, 1].astype(float)).any() else None]
                                                    for k2, c in ((k3, np.array([[np.nan if x is None else x for x in R[(t, fam, k, 1.0)][1][k3]] for k in range(K)], float)) for k3 in keys)}
            pa = {k2: np.array([[np.nan if x is None else x for x in R[(t, fam, k, 1.0)][2][k2]] for k in range(K)], float) for k2 in keys}
            for k2 in keys:
                fam_stats[fam][k2]["PA_PB_core_tail_mean"] = [float(np.nanmean(pa[k2][:, j])) if np.isfinite(pa[k2][:, j]).any() else None for j in range(4)]
        out["families"][t] = fam_stats
        # KA1
        ka1 = {}
        for k2 in keys:
            s = fam_stats["N"][k2]
            ka1[k2] = dict(mu=s["mu"], sem=s["sem"], z=s["mu"] / s["sem"] if s["sem"] > 0 else None, ok=bool(abs(s["mu"]) <= 3 * s["sem"]))
        out["KA1"][t] = ka1
        # TW-4
        K = Y.NSKY[t]["N"]
        for pool in ("wide", "close"):
            k2 = f"T4:{pool}"
            if k2 in keys:
                d = np.array([R[(t, "N", k, 1.10)][0][k2] - R[(t, "N", k, 1.0)][0][k2] for k in range(K)])
                out["TW4"].setdefault(t, {})[k2] = dict(mean_change=float(np.nanmean(d)), ok=bool(abs(np.nanmean(d)) < 0.005))
        # KA2 (U)
        if t == "U":
            for k2 in ("T1:wide", "T2:close", "T2:far5", "T4:wide"):
                s = fam_stats["C"][k2]
                out["KA2"][k2] = dict(mu=s["mu"], sem=s["sem"], z=s["mu"] / s["sem"], ok=bool(s["mu"] > 0 and s["mu"] >= 3 * s["sem"]))
        # separations
        sep, pw = {}, {}
        for k2 in keys:
            sC = fam_stats["C"][k2]
            for tm in Y.TEMPL:
                sT = fam_stats[tm][k2]
                den = math.sqrt((sT["sd"] ** 2 + sC["sd"] ** 2) / 2)
                v = abs(sT["mu"] - sC["mu"]) / den if den > 0 else float("nan")
                sep.setdefault(k2, {})[tm] = v
                pw.setdefault(k2, {})[tm] = bool(v >= 2)
        out["sep"][t], out["power"][t] = sep, pw
    # ---------------- print
    for t in ("U", "V"):
        heads = [f"{a}:{b}" for a, b in Y.HEADLINE[t]]
        P(f"\n=== sample {t}: headline statistics, mean (SD) over skies; Y = DD = P(A) - P(B) (T4: S4 = tail excess - core excess)")
        P("  key | " + " | ".join(FAM_ORDER))
        for k2 in heads + [k for k in sorted(out["families"][t]["N"]) if k not in heads]:
            row = " | ".join(f"{out['families'][t][f][k2]['mu']:+.4f} ({out['families'][t][f][k2]['sd']:.4f})" for f in FAM_ORDER)
            P(f"  {k2}{' [headline]' if k2 in heads else ''} | {row}")
        P(f"\n  separations |mu_T - mu_C| / sqrt((SD_T^2 + SD_C^2) / 2) and power (>= 2):")
        for k2 in heads + [k for k in sorted(out["sep"][t]) if k not in heads]:
            P(f"  {k2}: " + ", ".join(f"{tm} {out['sep'][t][k2][tm]:.2f}{'' if out['power'][t][k2][tm] else ' NO POWER'}" for tm in Y.TEMPL))
        P(f"\n  KA1 (Newton, no companions; |mean| <= 3 SEM):")
        for k2, v in out["KA1"][t].items():
            P(f"    {k2}: mean {v['mu']:+.4f}, SEM {v['sem']:.4f}, z {v['z']:+.2f} -> {'PASS' if v['ok'] else 'FAIL'}")
        P(f"  TW-4 (N skies, vtilde x 1.10; |mean change of S4| < 0.005): " +
          ", ".join(f"{k2} {v['mean_change']:+.4f} {'PASS' if v['ok'] else 'FAIL'}" for k2, v in out["TW4"].get(t, {}).items()))
    P("\n  KA2 (population C recovered, mean > 0 at >= 3 SEM):")
    for k2, v in out["KA2"].items():
        P(f"    {k2}: mean {v['mu']:+.4f}, SEM {v['sem']:.4f}, z {v['z']:+.2f} -> {'PASS' if v['ok'] else 'FAIL'}")
    P("\n  mean group sizes (A / B) on skies, U, family N and C, headline keys:")
    for f in ("N", "C"):
        P(f"    {f}: " + "; ".join(f"{a}:{b} {out['counts']['U'][f][f'{a}:{b}']}" for a, b in Y.HEADLINE["U"] if a != "T4"))
    P(f"\nwall {time.time() - t0:.0f} s. " + Y.HDR)
    json.dump(out, open(os.path.join(Y.HERE, "ts1_forecast.json"), "w"), indent=1, default=float)
    open(os.path.join(Y.HERE, "ts1_forecast.out"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
