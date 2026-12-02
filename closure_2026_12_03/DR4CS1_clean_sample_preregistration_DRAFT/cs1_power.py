#!/usr/bin/env python3
"""DR4CS1 power estimate (DRAFT, NOT IN FORCE). Reads ONLY the registered 250 pc DR4 catalogue (7,416 pairs, already analysed)
and the frozen pipeline (read-only). It moves those pairs, as they are, to larger distances and asks which registered cuts they
would still pass (1/Vmax volume scaling). It reads no star beyond 250 pc, opens no network connection and fits nothing.
  python3 -I -B cs1_power.py      (writes cs1_power.out / cs1_power.json beside this file)
"""
import json, math, os, socket, sys
sys.dont_write_bytecode = True
import numpy as np


def _no_net(*a, **k):
    raise RuntimeError("network access forbidden (DR4CS1)")


socket.socket.connect = socket.socket.connect_ex = socket.create_connection = socket.getaddrinfo = _no_net
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(REPO, "prep_2026/gaia_dr4_prep")); import wide_binary_pipeline as wbp; sys.path.pop(0)
CAT = os.path.join(REPO, "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/wide_binaries_dr4.csv")
OUT = []


def P(s=""):
    print(s, flush=True); OUT.append(s)


d = np.genfromtxt(CAT, delimiter=",", names=True)
n = len(d); s_au = d["sep_kAU"] * 1e3; M1, M2 = d["M1_msun"], d["M2_msun"]; Mt = M1 + M2; d0 = d["d_pc"]
MG1, MG2 = wbp.MG_of_mass(M1), wbp.MG_of_mass(M2)
vc = np.sqrt(wbp.G * Mt * wbp.MSUN / (s_au * wbp.AU)) / 1e3          # km/s
vt = d["v_perp_kms"] / vc                                            # the pair's observed vtilde (250 pc sample, already seen)
gN = wbp.G * Mt * wbp.MSUN / (s_au * wbp.AU) ** 2
y_can = gN / wbp.A0_CAN; y_alt = gN / wbp.A0_ALT
P(f"DR4CS1 power (DRAFT, NOT IN FORCE). Catalogue {os.path.relpath(CAT, REPO)}: {n} pairs, d {d0.min():.0f}-{d0.max():.0f} pc")


def passes(D):
    """registered cuts that depend on distance, for every pair moved to distance D (pc); arrays of bool."""
    G1 = MG1 + 5 * np.log10(D / 10.); G2 = MG2 + 5 * np.log10(D / 10.)
    plx = 1000. / D
    ok = (G1 < 17) & (G2 < 17)
    ok &= (plx / wbp.sigma_plx(G1, True) >= 40) & (plx / wbp.sigma_plx(G2, True) >= 40)
    spm = np.hypot(wbp.sigma_pm(G1, True), wbp.sigma_pm(G2, True))
    sig_vt = 4.74047 * spm * (D / 1000.) / vc                          # proper-motion term of sigma(vtilde) only
    ok &= sig_vt <= 0.1 * np.maximum(1.0, vt / 2)
    return ok, sig_vt


Dg = np.arange(25.0, 700.01, 1.0); w = Dg ** 2
PASS = np.zeros((len(Dg), n), bool); SIG = np.zeros((len(Dg), n))
for k, D in enumerate(Dg):
    PASS[k], SIG[k] = passes(D)
in250 = Dg < 250.0
Vmax = (PASS[in250] * w[in250, None]).sum(0)                          # per pair, in units of pc^3/sr x d(pc)
own = PASS[np.searchsorted(Dg, np.clip(np.round(d0), 25, 700)), np.arange(n)]
P(f"check: {own.mean() * 100:.1f} % of the 7,416 pairs pass the modelled distance cuts at their own distance (should be near 100 %)")
good = Vmax > 0
P(f"pairs with Vmax > 0: {good.sum()}")
N250 = float(np.sum(Vmax[good] / Vmax[good]))
lowc = y_can < 2.37                                                     # DR4BT1's lowest-acceleration third edge, canonical
RES = {"n_catalogue": n, "check_pass_own_distance": float(own.mean()), "shells": {}}
P("\nShell counts by 1/Vmax volume scaling (registered cuts only; every non-distance cut assumed to pass at the 250 pc rate)")
P(f"{'shell (pc)':>12s} {'N pairs':>9s} {'x 250pc':>8s} {'N low-acc':>10s} {'x 250pc':>8s} {'median M_tot':>12s} {'median sig_vt':>13s} {'frac sig_vt>0.05':>16s}")
base_low = float(np.sum(lowc[good]))
for lo, hi in [(25, 250), (250, 350), (250, 400), (250, 500), (350, 500), (250, 600), (250, 700)]:
    m = (Dg >= lo) & (Dg < hi)
    wt = (PASS[m] * w[m, None]).sum(0)[good] / Vmax[good]              # expected number of copies of each pair in the shell
    N = float(wt.sum()); Nl = float(wt[lowc[good]].sum())
    Mtw = np.average(Mt[good], weights=np.maximum(wt, 1e-30))
    medM = float(np.interp(0.5, np.cumsum(np.sort(wt * 0 + 1)[np.argsort(Mt[good])] * wt[np.argsort(Mt[good])]) / wt.sum(), np.sort(Mt[good])))
    # pair-weighted noise index at a distance drawn in the shell (weighted by D^2 and passing)
    sv = (SIG[m] * PASS[m] * w[m, None]).sum(0)[good] / np.maximum((PASS[m] * w[m, None]).sum(0)[good], 1e-30)
    o = np.argsort(sv); cw = np.cumsum(wt[o]) / wt.sum(); medsv = float(sv[o][np.searchsorted(cw, 0.5)])
    f05 = float(np.sum(wt[sv > 0.05]) / wt.sum())
    # declared-shape boost r_b proxy: pair-weighted mean of (gamma(y) - 1), relative to the 250 pc sample
    prox = {}
    for g in (1.10, 1.137):
        for foot, y, a0 in (("canonical", y_can, wbp.A0_CAN), ("alt", y_alt, wbp.A0_ALT)):
            b = wbp.gamma_of_y(y, g, wbp.y_extN(a0)) - 1
            prox[f"{foot}_{g}"] = float(np.sum(wt * b[good]) / wt.sum())
    RES["shells"][f"{lo}-{hi}"] = dict(N=N, ratio=N / N250, N_low=Nl, ratio_low=Nl / base_low, mean_Mt=float(Mtw), median_Mt=medM,
                                     median_sig_vt=medsv, frac_sig_vt_gt_0p05=f05, boost_proxy=prox)
    P(f"{lo:>5d}-{hi:<5d} {N:9.0f} {N / N250:8.2f} {Nl:10.0f} {Nl / base_low:8.2f} {medM:12.2f} {medsv:13.3f} {f05:16.2f}")
P("\nDeclared-shape boost proxy (pair-weighted mean of gamma(y_N) - 1 at the projected separation; information, used only to scale")
P("ARA5's catalogue-route r_b from the 250 pc sample to each shell):")
for k, v in RES["shells"].items():
    P(f"  {k:>8s}: " + "  ".join(f"{kk} {vv:.4f}" for kk, vv in v["boost_proxy"].items()))
json.dump(RES, open(os.path.join(HERE, "cs1_power.json"), "w"), indent=1)
open(os.path.join(HERE, "cs1_power.out"), "w").write("\n".join(OUT) + "\n")


# ---------------------------------------------------------------- error scaling table (anchored to the registered 250 pc numbers)
# sigma_fit(gamma) ~ 0.0475 sqrt(2476 / N_low) (low-acceleration pairs carry the fit; canonical anchor);
# weighted-mean r_b error ~ 0.0092 sqrt(7416 / N); clean fractions C1 0.26 (DR4BT1 'strict': 1926 / 7416), C2 0.10
# (C1 x 0.39 both-quiet in DR4PMA1 x 0.94 VET1-type vetoes, independence assumed). Declared-shape r_b scaled from ARA5's
# 250 pc catalogue-route values (1.137: +0.0544) by the boost proxy ratio. Newton + noise r_b taken as +0.004 (DR4NZ1 + D3).
P("\nError scaling (canonical anchors; alt is similar: sigma_fit 0.0487, (b) 0.030). sys floor = 0.020 (frozen allowance (a));")
P("sys tonight = registered (b) 0.0412. Separations are (hypothesis - Newton) / sigma; statistical + the stated sys only.")
P(f"{'shell':>8s} {'set':>3s} {'N':>6s} {'N_low':>6s} {'s_fit':>6s} {'s_tot.020':>9s} {'s_tot.041':>9s} {'g1.10':>6s} {'g1.137':>7s} {'s_rb':>7s} {'rb1.10':>7s} {'rb1.137':>8s} {'z1.10':>6s} {'z1.137':>7s}")
TAB = []
k = 0.0544 / RES["shells"]["25-250"]["boost_proxy"]["canonical_1.137"]
for sh in ("25-250", "250-350", "250-400", "250-500", "250-700"):
    r = RES["shells"][sh]
    for cs, f in (("R", 1.0), ("C1", 0.26), ("C2", 0.10)):
        N, Nl = r["N"] * f, r["N_low"] * f
        sf = 0.0475 * math.sqrt(2476 / Nl); srb = 0.0092 * math.sqrt(7416 / N)
        t0, tA = math.hypot(sf, 0.020), math.hypot(sf, 0.0412)
        rb1, rb2 = r["boost_proxy"]["canonical_1.1"] * k, r["boost_proxy"]["canonical_1.137"] * k
        row = dict(shell=sh, set=cs, N=N, N_low=Nl, sigma_fit=sf, sigma_tot_floor=t0, sigma_tot_tonight=tA, z_g110=0.10 / t0,
                   z_g1137=0.137 / t0, sigma_rb=srb, rb_110=rb1, rb_1137=rb2, z_rb110=(rb1 - 0.004) / srb, z_rb1137=(rb2 - 0.004) / srb)
        TAB.append(row)
        P(f"{sh:>8s} {cs:>3s} {N:6.0f} {Nl:6.0f} {sf:6.3f} {t0:9.3f} {tA:9.3f} {0.10 / t0:6.1f} {0.137 / t0:7.1f} {srb:7.4f} {rb1:+7.3f} {rb2:+8.3f} {(rb1 - 0.004) / srb:6.1f} {(rb2 - 0.004) / srb:7.1f}")
RES["error_table"] = TAB
P("\nNo star beyond 250 pc was read. These are scalings of the 250 pc sample, upper bounds on counts (losses that grow with")
P("distance -- chance alignment, extinction, crowding, close-pair resolution -- are not modelled). Information for the owner only.")
json.dump(RES, open(os.path.join(HERE, "cs1_power.json"), "w"), indent=1)
open(os.path.join(HERE, "cs1_power.out"), "w").write("\n".join(OUT) + "\n")
