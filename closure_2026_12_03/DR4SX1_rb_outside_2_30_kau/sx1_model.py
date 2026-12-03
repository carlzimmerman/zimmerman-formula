#!/usr/bin/env python3
"""DR4SX1 model step (run before FROZEN_CRITERIA.md was written; model and registered 2-30 kAU catalogue only).

The r_b denominator outside 2-30 kAU: DP8's Newtonian model population (the frozen wbp.make_population, thermal eccentricities,
DR4 error model) EXTENDED through its own smin_kAU / smax_kAU arguments to 0.3-100 kAU, in four chunks of 1,250,000 draws with
seeds default_rng([20261216, k]), k = 0..3 (chunked only to keep memory low).  Cached in the lane's scratch folder.

K0 (extension check): DP8's seven registered r_b on the registered 2-30 kAU catalogue (published velocities, d < 250 pc asserted)
recomputed against the extended population, printed beside the 12-02 values (sepbins_dr4.out).  Information: the thermal and flat
Newtonian model medians per bin, no noise and with noise (the eccentricity bracket).
No pair outside 2-30 kAU is read here.  kappa = 1/2 FITTED; footings never pooled; adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import importlib.util, json, os, socket
import numpy as np


def _no_net(*a, **k):
    raise RuntimeError("network access forbidden (DR4SX1)")


socket.socket.connect = socket.socket.connect_ex = socket.create_connection = socket.getaddrinfo = _no_net
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
SCR = os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract_bulk/sx1")
REL = os.path.join(ROOT, "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02")
CAT250 = os.path.join(REL, "wide_binaries_dr4.csv")
sys.path.insert(0, os.path.join(ROOT, "prep_2026/gaia_dr4_prep"))
import wide_binary_pipeline as wbp  # noqa: E402  (read-only)
_spec = importlib.util.spec_from_file_location("dp8_ro_sx1", os.path.join(ROOT, "dr4_push_2026_11_05/DP8_release_path_wiring/dp8_sepbins.py"))
dp8 = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(dp8)

SMIN, SMAX, NCHUNK, NPER, SEED = 0.3, 100.0, 4, 1_250_000, 20261216
EDGES_ALL = [0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0, 40.0, 50.0, 70.0, 100.0]
REG_RB = [0.0310, 0.0291, 0.0810, 0.0627, 0.0726, 0.0494, 0.1035]
REG_SIG = [0.0164, 0.0155, 0.0254, 0.0280, 0.0401, 0.0643, 0.0839]


def model_path(ecc="thermal"):
    return os.path.join(SCR, f"sx1_model_{ecc}_{SMIN:g}_{SMAX:g}_{NCHUNK}x{NPER}.npz")


def extended_model(ecc="thermal"):
    """(s_kAU, vt) of the extended model population (DP8's model_population maths: vt1 = hypot(pm + noise) 4.74e3 d_obs / vc_obs),
    plus the noiseless vt (information)."""
    p = model_path(ecc)
    if os.path.exists(p):
        z = np.load(p)
        return z["sk"], z["vt"], z["vt0"]
    sk, vt, vt0 = [], [], []
    for k in range(NCHUNK):
        pop = wbp.make_population(NPER, np.random.default_rng([SEED, k]), dr4=True, smin_kAU=SMIN, smax_kAU=SMAX, ecc=ecc)
        sk.append(pop["s_obs"] / wbp.KAU)
        vt.append(np.hypot(pop["pmx"] + pop["npmx"], pop["pmy"] + pop["npmy"]) * 4.74e3 * (pop["d_obs"] / 1000.) / pop["vc_obs"])
        vt0.append(np.hypot(pop["pmx"], pop["pmy"]) * 4.74e3 * (pop["d_obs"] / 1000.) / pop["vc_obs"])
        del pop
    sk, vt, vt0 = np.concatenate(sk), np.concatenate(vt), np.concatenate(vt0)
    tmp = p + ".tmp.npz"
    np.savez(tmp, sk=sk, vt=vt, vt0=vt0); os.replace(tmp, p)
    return sk, vt, vt0


def model_medians(sk, vt, edges):
    out = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (sk >= lo) & (sk < hi) & (vt < wbp.VTCAP)
        out.append((float(np.median(vt[m])), int(m.sum())))
    return out


def main():
    os.makedirs(SCR, exist_ok=True)
    lines = ["DR4SX1 model step: DP8's model population extended to 0.3-100 kAU (make_population smin/smax arguments; "
             f"{NCHUNK} x {NPER:,d} draws, seeds [20261216, k])"]
    skX, vtX, vt0X = extended_model("thermal")
    lines.append(f"  extended thermal population: {len(skX):,d} pairs after its selection")
    s, vt = dp8.read_catalogue(CAT250)
    dpc = np.array([float(x) for x in np.genfromtxt(CAT250, delimiter=",", names=True)["d_pc"]])
    assert np.max(dpc) < 250.0
    _, skD, vtD = dp8.model_population()
    rows_reg = dp8.sepbins_data(s, vt, skD, vtD)
    rows_ext = dp8.sepbins_data(s, vt, skX, vtX)
    res = {"K0": []}
    lines.append("  K0: the registered catalogue's seven bins, DP8's population vs the extended population (same data, same bootstrap)")
    mx = 0.0
    for a, b, r0, s0 in zip(rows_reg, rows_ext, REG_RB, REG_SIG):
        d = b["ratio"] - a["ratio"]; mx = max(mx, abs(d))
        res["K0"].append(dict(lo=a["lo"], hi=a["hi"], printed=r0, dp8_pop=a["ratio"], ext_pop=b["ratio"], diff=d, sig=a["sig_med"],
                              n_model_dp8=a["n_model"], n_model_ext=b["n_model"]))
        lines.append(f"    {a['lo']:4.0f}-{a['hi']:4.0f} kAU: printed {r0:+.4f} | DP8 pop {a['ratio']:+.4f} (n_model {a['n_model']:,d}) | "
                     f"extended {b['ratio']:+.4f} (n_model {b['n_model']:,d}) | diff {d:+.4f} = {d / a['sig_med']:+.2f} sigma_b")
    res["K0_max_abs_diff"] = mx
    lines.append(f"  K0 max |diff| {mx:.4f}")
    # eccentricity bracket and noise, per bin (model only)
    skF, vtF, vt0F = extended_model("flat")
    mt, mf = model_medians(skX, vtX, EDGES_ALL), model_medians(skF, vtF, EDGES_ALL)
    mt0, mf0 = model_medians(skX, vt0X, EDGES_ALL), model_medians(skF, vt0F, EDGES_ALL)
    lines.append("  model medians per bin (VTCAP 6): thermal with noise / thermal no noise / flat with noise / flat no noise; "
                 "flat / thermal - 1 (with noise)")
    res["medians"] = []
    for (lo, hi), a, a0, f, f0 in zip(zip(EDGES_ALL[:-1], EDGES_ALL[1:]), mt, mt0, mf, mf0):
        res["medians"].append(dict(lo=lo, hi=hi, thermal=a[0], thermal_nonoise=a0[0], flat=f[0], flat_nonoise=f0[0], n=a[1]))
        lines.append(f"    {lo:6.2f}-{hi:6.2f}: {a[0]:.4f} / {a0[0]:.4f} / {f[0]:.4f} / {f0[0]:.4f}  (n {a[1]:,d});  flat/thermal - 1 = "
                     f"{f[0] / a[0] - 1:+.4f}")
    lines.append("kappa = 1/2 FITTED; footings never pooled; adopts nothing. No line here says data confirm, support or rule out a theory.")
    json.dump(res, open(os.path.join(HERE, "sx1_model.json"), "w"), indent=1)
    open(os.path.join(HERE, "sx1_model.out"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
