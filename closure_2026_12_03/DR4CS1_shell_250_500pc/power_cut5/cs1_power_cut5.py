#!/usr/bin/env python3
"""DR4CS1 power estimate, extended copy (scratch, NOT IN FORCE): cs1_power.py's 1/Vmax scaling of the 7,416 registered
250 pc pairs, plus the registered cut 5 (parallax consistency |d1 - d2| < min(4 sigma_d, 8 pc)) modelled with the frozen
pipeline's DR4 error table sigma_plx(G, dr4=True). Reads ONLY the 250 pc catalogue (non-velocity columns for the cuts;
v_perp_kms only for the vtilde-error proper-motion term exactly as cs1_power.py uses it) and the frozen pipeline
(read-only). Reads no star beyond 250 pc, opens no network connection, fits nothing.

  python3 -B cs1_power_cut5.py <repo root>       (writes cs1_power_cut5.out / .json beside this file)

Cut-5 model (linear in the parallax errors; the true line-of-sight separation, <= 0.15 pc at 30 kAU, is ignored):
  stated sigma_d = D^2 hypot(s1, s2) / 1000 pc with s_i = f_stated * sigma_plx(G_i, dr4) (what the builder's sd is);
  true scatter of d1 - d2 is f_true * sigma_d;  P(pass) = 2 Phi(min(4 sigma_d, 8) / (f_true sigma_d)) - 1.
  f_stated = 1 (the table, primary), f_true = 1 (primary) or 1.073 (DR4NZ1 D2: stated parallax errors ~7 % small).
"""
import json, math, os, socket, sys
sys.dont_write_bytecode = True
import numpy as np
from math import erf


def _no_net(*a, **k):
    raise RuntimeError("network access forbidden (DR4CS1 scratch)")


socket.socket.connect = socket.socket.connect_ex = socket.create_connection = socket.getaddrinfo = _no_net
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(sys.argv[1])
sys.path.insert(0, os.path.join(REPO, "prep_2026/gaia_dr4_prep")); import wide_binary_pipeline as wbp; sys.path.pop(0)
CAT = os.path.join(REPO, "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/wide_binaries_dr4.csv")
OUT = []


def P(s=""):
    print(s, flush=True); OUT.append(s)


d = np.genfromtxt(CAT, delimiter=",", names=True)
n = len(d); s_au = d["sep_kAU"] * 1e3; M1, M2 = d["M1_msun"], d["M2_msun"]; Mt = M1 + M2; d0 = d["d_pc"]
assert d0.max() < 250.0
MG1, MG2 = wbp.MG_of_mass(M1), wbp.MG_of_mass(M2)
vc = np.sqrt(wbp.G * Mt * wbp.MSUN / (s_au * wbp.AU)) / 1e3
vt = d["v_perp_kms"] / vc                  # as cs1_power.py (250 pc sample, already analysed)
vphi = np.vectorize(lambda x: erf(x / math.sqrt(2.0)))
P(f"DR4CS1 cut-5 extension (scratch, NOT IN FORCE). Catalogue {os.path.relpath(CAT, REPO)}: {n} pairs, d {d0.min():.0f}-{d0.max():.0f} pc")


def passes(D, f_stated=1.0, f_true=1.0):
    G1 = MG1 + 5 * np.log10(D / 10.); G2 = MG2 + 5 * np.log10(D / 10.)
    plx = 1000. / D
    ok = (G1 < 17) & (G2 < 17)
    ok &= (plx / wbp.sigma_plx(G1, True) >= 40) & (plx / wbp.sigma_plx(G2, True) >= 40)
    spm = np.hypot(wbp.sigma_pm(G1, True), wbp.sigma_pm(G2, True))
    sig_vt = 4.74047 * spm * (D / 1000.) / vc
    ok &= sig_vt <= 0.1 * np.maximum(1.0, vt / 2)
    sd = D ** 2 * np.hypot(f_stated * wbp.sigma_plx(G1, True), f_stated * wbp.sigma_plx(G2, True)) / 1000.   # pc
    lim = np.minimum(4 * sd, 8.0)
    p5 = vphi(lim / (f_true * sd))
    return ok.astype(float), p5, sd


Dg = np.arange(25.0, 700.01, 1.0); w = Dg ** 2
RES = {"n_catalogue": n, "variants": {}}
for tag, fs, ft in (("table_ftrue1.000", 1.0, 1.0), ("table_ftrue1.073", 1.0, 1.073)):
    OK = np.zeros((len(Dg), n)); P5 = np.zeros((len(Dg), n)); SD = np.zeros((len(Dg), n))
    for k, D in enumerate(Dg):
        OK[k], P5[k], SD[k] = passes(D, fs, ft)
    in250 = Dg < 250.0
    Vmax_nc5 = (OK[in250] * w[in250, None]).sum(0)                  # cs1_power's normalisation (no cut 5)
    Vmax_c5 = (OK[in250] * P5[in250] * w[in250, None]).sum(0)      # consistent normalisation (cut 5 inside 250 as well)
    good = Vmax_nc5 > 0
    own = np.clip(np.round(d0).astype(int) - 25, 0, len(Dg) - 1)
    p5own = P5[own, np.arange(n)]
    P(f"\n=== variant {tag} (f_stated {fs}, f_true {ft})")
    P(f"cut-5 pass probability of the 7,416 pairs at their own distance: mean {p5own.mean():.4f}, min {p5own.min():.4f}")
    P(f"{'shell (pc)':>11s} {'N cs1':>7s} {'N +c5 shell':>11s} {'frac removed':>12s} {'N +c5 both':>10s} {'med M_tot':>9s} {'med M +c5':>9s} {'N M<1.2535 +c5':>14s} {'frac M<1.2535':>13s} {'med sd_d pc':>11s} {'frac 8pc binds':>14s}")
    RES["variants"][tag] = {}
    for lo, hi in [(25, 250), (250, 350), (250, 400), (250, 500), (350, 500), (250, 700)]:
        m = (Dg >= lo) & (Dg < hi)
        wt0 = (OK[m] * w[m, None]).sum(0)[good] / Vmax_nc5[good]                       # cs1_power
        wt1 = (OK[m] * P5[m] * w[m, None]).sum(0)[good] / Vmax_nc5[good]               # cut 5 in the shell only
        wt2 = (OK[m] * P5[m] * w[m, None]).sum(0)[good] / Vmax_c5[good]                # cut 5 in shell and in the 250 pc normalisation
        N0, N1, N2 = float(wt0.sum()), float(wt1.sum()), float(wt2.sum())
        Mg = Mt[good]

        def wmed(x, ww):
            o = np.argsort(x); c = np.cumsum(ww[o]) / ww.sum(); return float(x[o][np.searchsorted(c, 0.5)])
        med0, med2 = wmed(Mg, wt0), wmed(Mg, wt2)
        low2 = float(wt2[Mg < 1.2535].sum())
        # pair-weighted (by OK x D^2) median stated sigma_d and fraction of weight where the 8 pc limit binds (4 sd > 8)
        ww = (OK[m] * w[m, None])[:, good]
        sdm = SD[m][:, good]
        flat_w = ww.ravel() * np.repeat(1.0 / Vmax_nc5[good][None, :], m.sum(), 0).ravel()
        o = np.argsort(sdm.ravel()); cw = np.cumsum(flat_w[o]) / flat_w.sum()
        medsd = float(sdm.ravel()[o][np.searchsorted(cw, 0.5)])
        fb = float(flat_w[(4 * sdm.ravel()) > 8].sum() / flat_w.sum())
        RES["variants"][tag][f"{lo}-{hi}"] = dict(N_cs1=N0, N_cut5_shell_only=N1, frac_removed_by_cut5=1 - N1 / N0, N_cut5_consistent=N2,
                                                 median_Mtot_cs1=med0, median_Mtot_cut5=med2, N_Mtot_below_1p2535_cut5=low2,
                                                 frac_Mtot_below_1p2535_cut5=low2 / N2, median_sigma_d_pc=medsd, frac_weight_8pc_binds=fb)
        P(f"{lo:>5d}-{hi:<5d} {N0:7.0f} {N1:11.0f} {1 - N1 / N0:12.3f} {N2:10.0f} {med0:9.3f} {med2:9.3f} {low2:14.0f} {low2 / N2:13.3f} {medsd:11.2f} {fb:14.3f}")
P("\nN cs1 = cs1_power.py's count (no cut 5; should equal its 6,476 / 10,146 / 18,202 for 250-350 / 400 / 500).")
P("N +c5 shell = cut 5 applied in the shell, normalisation as cs1_power (the fraction removed is 1 - ratio).")
P("N +c5 both = cut 5 also inside 250 pc in the 1/Vmax normalisation (the consistent estimate; the 7,416 pairs passed cut 5).")
P("Counts remain upper bounds: chance alignment, extinction, crowding, close-pair resolution and the 8 pc tail of real errors not modelled.")
P("No star beyond 250 pc was read.")
json.dump(RES, open(os.path.join(HERE, "cs1_power_cut5.json"), "w"), indent=1)
open(os.path.join(HERE, "cs1_power_cut5.out"), "w").write("\n".join(OUT) + "\n")
