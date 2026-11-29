#!/usr/bin/env python3
"""NDT1 numbers (FROZEN_CRITERIA.md, sha256 in FROZEN_SHA256.txt; AMENDMENTS.md A1). N2 tail construction (T0 graded, T1 reported),
R-A / R-T static tests, N3a energy conditions, N3b stability (POST HOC per A1), N3d join, N4 H9-100/300 and KiDS P2 (PD1's line;
the KiDS gate is PD1's kids() transcribed, not imported), KA2-KA5, MT1, MT3. Read-only: RRG1 rrg1_budget.json, SRH1's srh1_lens.py
prefix (executed as RRG1 does), QX15 qx15.json, QX5's qx5.py loader prefix (as GB1/PD1 do).
  nice -n 19 python3 -I -B ndt1_numbers.py OUT.json [MT2]     (MT2: supply x 0.3)
Cold dark energy is a gravitating field component, never a particle. Footings never pooled. Adopts nothing.
kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math, io, contextlib, time, warnings
warnings.filterwarnings("ignore")
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
OUTF = sys.argv[1]; MODE = sys.argv[2] if len(sys.argv) > 2 else "main"; SMULT = 0.3 if MODE == "MT2" else 1.0
T0 = time.time(); LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
# ---------------- record inputs (read-only)
RR = json.load(open(os.path.join(REPO, "closure_2026_11_21", "RRG1_rearrangement_budget", "rrg1_budget.json")))["rows"]
SRC = os.path.join(REPO, "closure_2026_11_10", "SRH1_settled_radius_history", "srh1_lens.py"); code = open(SRC).read()
S_ = {"__file__": SRC, "__name__": "srh1_lens_lib"}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(code[:code.index("# ---------------- runs, checkpointed\n")], SRC, "exec"), S_)
halo, m_nfw = S_["halo"], S_["m_nfw"]; G, Msun, Mpc = S_["G"], S_["Msun"], S_["Mpc"]
KPC = 3.0857e19; CL = 2.99792458e8; K = 4 * math.pi; GYR = 3.15576e16
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
A0x = S_["A0"]; assert all(abs(A0x[f] / A0[f] - 1) < 1e-4 for f in A0)
A0 = {f: A0x[f] for f in A0}                       # SRH1's exact values (same footings, more digits)
Q15 = json.load(open(os.path.join(REPO, "closure_2026_11_06", "QX15_cmb_primary_likelihood", "qx15.json")))
def rho_d0(f): od = Q15["footings"][f]["main"]["theta"]["omega_d"]; return od * 3 * (1e5 / Mpc) ** 2 / (8 * math.pi * G)
MU_OUT = 8.89e6 / Mpc; MU_IN = {"canonical": 1.00 / Mpc, "alt": 0.765 / Mpc}; T0GYR = 13.8
FOOTS = ("canonical", "alt"); ZS = (0.0, 0.3); KS = (2, 3)
# supply tables (INVENTORY / CLA2 RESULT section 2 and cla2_posthoc_P1.out)
S1 = {"canonical": {(9.4, 0.0, 2): 0.844, (9.4, 0.0, 3): 0.873, (9.4, 0.3, 2): 0.856, (9.4, 0.3, 3): 0.894,
                    (10.45, 0.0, 2): 0.967, (10.45, 0.0, 3): 0.988, (10.45, 0.3, 2): 0.982, (10.45, 0.3, 3): 1.021},
      "alt": {(9.4, 0.0, 2): 0.766, (9.4, 0.0, 3): 0.792, (9.4, 0.3, 2): 0.777, (9.4, 0.3, 3): 0.811,
              (10.45, 0.0, 2): 0.877, (10.45, 0.0, 3): 0.895, (10.45, 0.3, 2): 0.890, (10.45, 0.3, 3): 0.924}}
S2 = {"canonical": {(9.4, 0.0, 2): 0.726, (9.4, 0.0, 3): 0.750, (9.4, 0.3, 2): 0.795, (9.4, 0.3, 3): 0.814,
                    (10.45, 0.0, 2): 1.163, (10.45, 0.0, 3): 1.179, (10.45, 0.3, 2): 1.181, (10.45, 0.3, 3): 1.174},
      "alt": {(9.4, 0.0, 2): 0.659, (9.4, 0.0, 3): 0.681, (9.4, 0.3, 2): 0.721, (9.4, 0.3, 3): 0.738,
              (10.45, 0.0, 2): 1.054, (10.45, 0.0, 3): 1.068, (10.45, 0.3, 2): 1.070, (10.45, 0.3, 3): 1.062}}
def Dsup(tab, f, lM, z, k):
    a, b = tab[f][(9.4, z, k)], tab[f][(10.45, z, k)]; t = min(max((lM - 9.4) / (10.45 - 9.4), 0.0), 1.0)
    return SMULT * 10 ** ((1 - t) * math.log10(a) + t * math.log10(b))
def row(f, z, k, lM): return RR[f"{f}|z{z}|k{k}|{float(lM)}"]
def Xlaw(x): x = np.asarray(x, float); return (np.sqrt(1 + 4 * x * x) - 1) / 2
def xs_of(S): return math.sqrt(S * S + S)
def w(s): return -s - np.log1p(-s)
def CRf(f, lM, z):
    Xs, xsc, xta, xf, rM = halo(f, lM, z); mt = float(m_nfw(xta / xsc))
    return (lambda x: Xs * np.asarray(m_nfw(np.minimum(np.asarray(x, float), xta) / xsc)) / mt), (Xs, xsc, xta, xf, rM)

def tail(f, lM, z, k, D, variant):
    r = row(f, z, k, lM); xk, xta = r["x_k"], r["x_ta"]; S = D * float(Xlaw(xk)); xs = xs_of(S)
    CR, (Xs, xsc, xta_h, xf, rM) = CRf(f, lM, z); Mb = 10 ** lM * Msun; rMk = rM / KPC
    out = dict(footing=f, logMb=lM, z=z, k=k, variant=variant, D=D, S=S, x_k=xk, x_s=xs, x_ta=xta, R_k_kpc=xk * rMk, R_s_kpc=xs * rMk,
               R_ta_kpc=xta * rMk, r_M_kpc=rMk, x_fold=xf)
    if xs >= xta: out["empty"] = True; return out, None
    x = np.geomspace(xs, xta, 4000)
    if variant == "T0": M = np.full_like(x, 1 + S)
    else: M = 1 + S + np.maximum(0.0, CR(x) - float(CR(max(xk, xs))))
    Mp = np.gradient(M, x) if variant == "T1" else np.zeros_like(x)
    g = M / x ** 2; s = g / (1 + g)
    divP = (Mp * x ** 4 + 2 * M ** 2 * x) / (x ** 2 + M) ** 2 / (K * x ** 2)
    Ntot = Mp / (K * x ** 2); Nd = Ntot - divP
    # KA2 / KA3
    ka2 = abs(xs ** 2 * (1 + S) / (xs ** 2 + 1 + S) - S) / S
    divP_fd = np.gradient(x ** 2 * s, x) / (K * x ** 2); Nd_fd = Ntot - divP_fd
    lhs = K * Nd_fd * x ** 2 * (x ** 2 + M) ** 2; rhs = Mp * ((x ** 2 + M) ** 2 - x ** 4) - 2 * M ** 2 * x
    ka3 = float(np.max(np.abs(lhs[2:-2] - rhs[2:-2]) / np.abs(rhs[2:-2])))
    Phi = np.concatenate([[0.0], np.cumsum(0.5 * (g[1:] + g[:-1]) * np.diff(x))])
    Ndp = np.gradient(Nd, x); m_req = -Ndp / g; mu_req = np.sqrt(K * np.abs(m_req)) / (rM / Mpc)       # per Mpc
    m_out = (MU_OUT * rM) ** 2 / K; Gam = np.abs(Ndp) / (m_out * g)
    rho_u = Mb / rM ** 3; Nbar = rho_d0(f) * (1 + z) ** 3
    vf2 = math.sqrt(G * Mb * A0[f]); c2 = CL ** 2 / vf2
    def at(rkpc):
        xx = rkpc / rMk
        if xx < xs or xx > xta: return None
        i = int(np.argmin(np.abs(x - xx))); return dict(N_dust_over_Nbar=float(Nd[i] * rho_u / Nbar), Q_minus_1=float(4 * math.pi * G * Nd[i] * rho_u / (MU_OUT ** 2 * CL ** 2)))
    pts = {"R_s": dict(N_dust_over_Nbar=float(Nd[0] * rho_u / Nbar)), "100kpc": at(100.0), "300kpc": at(300.0), "r_ta": dict(N_dust_over_Nbar=float(Nd[-1] * rho_u / Nbar))}
    tuned = {}
    for Dl in (0.01, 0.1, 1.0):
        ok = bool(np.all(Nd <= 0)); mt_ = np.abs(Nd) / (Phi + Dl); muk = np.sqrt(K * mt_) / (rM / Mpc)
        tuned[str(Dl)] = dict(exists=ok, mu_K_per_Mpc_min=float(muk.min()), mu_K_per_Mpc_max=float(muk.max()),
                              mu_over_mu_out_max=float(muk.max() / 8.89e6), mu_over_mu_in_max=float(muk.max() / (MU_IN[f] * Mpc)))
    ndp_sign = "positive" if np.all(Ndp[1:-1] > 0) else ("negative" if np.all(Ndp[1:-1] < 0) else "mixed")
    mpos = m_req[1:-1] > 0; RA_exists = False
    if np.all(mpos):
        mu_r = mu_req[1:-1]; flat = mu_r.max() / mu_r.min() <= 1.1 ** 0.5   # m ratio <= 1.1
        RA_exists = bool(flat and (abs(np.median(mu_r) / 8.89e6 - 1) <= 0.1 or np.median(mu_r) <= 1.1 * MU_IN[f] * Mpc))
    # energy conditions at 50 points (units M_b v_f^2 / r_M^3), m_out and tuned (Delta 0.1)
    idx = np.unique(np.linspace(0, len(x) - 1, 50).astype(int)); ec = {}
    for lab, mm in (("m_out", np.full_like(x, m_out)), ("tuned_0.1", np.abs(Nd) / (Phi + 0.1) if np.all(Nd <= 0) else None)):
        if mm is None: ec[lab] = None; continue
        L = Nd ** 2 / (2 * np.where(mm > 0, mm, np.inf)); W = w(s) / K; PA = s * s / (K * (1 - s))
        rho = Ntot * c2 + L + W; pr = L - W; pt = L - W + PA
        rhoK = Nd * c2 + L
        e = dict(WEC=bool(np.all(rho[idx] >= 0)), NEC_r=bool(np.all((rho + pr)[idx] >= 0)), NEC_t=bool(np.all((rho + pt)[idx] >= 0)),
                 DEC=bool(np.all((rho[idx] >= np.abs(pr[idx])) & (rho[idx] >= np.abs(pt[idx])))), SEC=bool(np.all((rho + pr + 2 * pt)[idx] >= 0)),
                 K_WEC=bool(np.all(rhoK[idx] >= 0)), K_NEC=bool(np.all((rhoK + L)[idx] >= 0)),
                 remainder_over_Nd_c2_at_Rs=float((L[0] + W[0]) / (abs(Nd[0]) * c2)),
                 DEC_worst=float(np.min((rho - np.maximum(np.abs(pr), np.abs(pt)))[idx] / np.maximum(rho[idx], 1e-300))))
        ec[lab] = e
    # stability (POST HOC per A1): T0 N0 = 0 -> omega^2 = 0; T1 growth from the dispersion
    tunit = rM / math.sqrt(vf2) / GYR; st = {}
    N0 = Ntot
    def gmax(N0v, sv, mm, xv, long=True):
        if N0v <= 0 or not np.isfinite(mm) or mm <= 0: return 0.0
        mu = math.sqrt(K * mm); ks = np.geomspace(2 * math.pi / xv, 2 * math.pi * mu, 200)
        num = mu ** 2 + (((1 - sv) ** 2 - 1) if long else -sv) * ks ** 2; den = mu ** 2 + ((1 - sv) ** 2 if long else (1 - sv)) * ks ** 2
        w2 = -K * N0v * num / den; return float(np.sqrt(max(0.0, -w2.min())))
    G_out = max(max(gmax(N0[i], s[i], m_out, x[i], L_) for L_ in (True, False)) for i in idx)
    st["omega2_identically_zero"] = bool(np.all(N0 == 0))
    st["t_grow_Gyr_m_out"] = (1 / G_out * tunit) if G_out > 0 else None
    # MT3: dust alone, N0 = N_dust < 0, m_out: Gamma_max^2 = |N_d| K (4 pi^2 - 1) at k = 2 pi mu
    Gm3 = math.sqrt(abs(Nd[0]) * K * (4 * math.pi ** 2 - 1)) if Nd[0] < 0 else 0.0
    st["MT3_dust_alone_t_grow_Gyr_at_Rs"] = (1 / Gm3 * tunit) if Gm3 > 0 else None
    st["MT3_unstable"] = bool(Gm3 > 0 and (1 / Gm3 * tunit) < T0GYR)
    # MT1: A+ law-on static tail (N_dust = 0): M' = 2 M x/(2x^2 + M) (HRE1 E4) from x_s
    Ml = np.empty_like(x); Ml[0] = 1 + S
    for i in range(1, len(x)):                       # RK4 on the log grid
        h_ = x[i] - x[i - 1]; f_ = lambda xx, MM: 2 * MM * xx / (2 * xx * xx + MM); y0 = Ml[i - 1]; x0 = x[i - 1]
        k1 = f_(x0, y0); k2 = f_(x0 + h_ / 2, y0 + h_ * k1 / 2); k3 = f_(x0 + h_ / 2, y0 + h_ * k2 / 2); k4 = f_(x0 + h_, y0 + h_ * k3)
        Ml[i] = y0 + h_ * (k1 + 2 * k2 + 2 * k3 + k4) / 6
    mt1 = dict(T0_min_Ndust_negative=bool(Nd.min() < 0), Aplus_M_ta=float(Ml[-1]), law_M_ta=float(1 + Xlaw(xta)),
               rel=float(abs(Ml[-1] / (1 + Xlaw(xta)) - 1)))
    def Meff(rkpc):
        xx = min(rkpc / rMk, xta)
        if xx <= xs: return float(1 + Xlaw(xx))
        return float(np.interp(xx, x, M))
    out.update(min_N_dust=float(Nd.min()), N_dust_at_Rs=float(Nd[0]), tail_dust_charge=float(np.trapz(Nd * K * x ** 2, x)),
               tail_total_charge=float(M[-1] - M[0]), points=pts, Qbar_minus_1=float(4 * math.pi * G * Nbar / (MU_OUT ** 2 * CL ** 2)),
               Meff={str(rk): dict(model=Meff(rk), law=float(1 + Xlaw(min(rk / rMk, xta)))) for rk in (100.0, 300.0)},
               Meff_ta=dict(model=float(M[-1]), law=float(1 + Xlaw(xta))), join_layer=-float(M[-1]),
               RA=dict(Ndust_prime_sign=ndp_sign, m_req_positive_everywhere=bool(np.all(mpos)), mu_req_per_Mpc=[float(mu_req[1:-1].min()), float(mu_req[1:-1].max())],
                       Gamma_stiff=[float(Gam[1:-1].min()), float(Gam[1:-1].max())], exists=RA_exists),
               RT=tuned, EC=ec, stability=st, MT1=mt1, KA2=ka2, KA3=ka3, R_s_over_R_fold=xs / xf)
    return out, (x, M, Nd)

RES = dict(lane="NDT1", mode=MODE, supply_mult=SMULT, criteria_sha256=open(os.path.join(HERE, "FROZEN_SHA256.txt")).read().split()[0], cells={}, KA={})
P(f"NDT1 numbers, mode {MODE} (supply x {SMULT}). [{time.time() - T0:.0f} s]")
# ---------------- N2 / N3 per cell
for f in FOOTS:
    for lM in (9.4, 10.45, 11.5):
        for z in ZS:
            for k in KS:
                for sup, tab in (("S1", S1), ("S2", S2), ("S3", None)):
                    D = Dsup(tab, f, lM, z, k) if tab else SMULT * row(f, z, k, lM)["s_k"]
                    for var in ("T0", "T1"):
                        if sup != "S1" and var == "T1": continue
                        o, _ = tail(f, lM, z, k, D, var); key = f"{f}|{lM}|z{z}|k{k}|{sup}|{var}"; RES["cells"][key] = o
                        if o.get("empty"): P(f"{key}: x_s >= x_ta, the law holds to turnaround (no tail)"); continue
                        if sup == "S1" or var == "T0":
                            P(f"{key}: D {o['D']:.3f} S {o['S']:.2f} R_s {o['R_s_kpc']:.1f} kpc (R_k {o['R_k_kpc']:.1f}, r_ta {o['R_ta_kpc']:.0f}); "
                              f"tail dust {o['tail_dust_charge']:+.3f} M_b, min N_d {o['min_N_dust']:.3e}; N_d/Nbar R_s {o['points']['R_s']['N_dust_over_Nbar']:+.3g}, "
                              f"100kpc {o['points']['100kpc']['N_dust_over_Nbar'] if o['points']['100kpc'] else float('nan'):+.3g}, "
                              f"300kpc {o['points']['300kpc']['N_dust_over_Nbar'] if o['points']['300kpc'] else float('nan'):+.3g}, r_ta {o['points']['r_ta']['N_dust_over_Nbar']:+.3g}; "
                              f"Meff 100/300 {o['Meff']['100.0']['model']/o['Meff']['100.0']['law']:.3f}/{o['Meff']['300.0']['model']/o['Meff']['300.0']['law']:.3f} of law; join {o['join_layer']:.2f} M_b")
                            P(f"    R-A: N_d' {o['RA']['Ndust_prime_sign']}, m_req>0 {o['RA']['m_req_positive_everywhere']}, mu_req {o['RA']['mu_req_per_Mpc'][0]:.3g}-{o['RA']['mu_req_per_Mpc'][1]:.3g}/Mpc, "
                              f"Gamma_stiff {o['RA']['Gamma_stiff'][0]:.2e}-{o['RA']['Gamma_stiff'][1]:.2e}, exists {o['RA']['exists']}; R-T(0.1) exists {o['RT']['0.1']['exists']} mu_K "
                              f"{o['RT']['0.1']['mu_K_per_Mpc_min']:.3g}-{o['RT']['0.1']['mu_K_per_Mpc_max']:.3g}/Mpc; KA2 {o['KA2']:.1e} KA3 {o['KA3']:.1e}; "
                              f"Q-1 at R_s {o['points']['R_s']['N_dust_over_Nbar'] * o['Qbar_minus_1']:.3e} (bg {o['Qbar_minus_1']:.3e})")
                            e0 = o["EC"]["m_out"]; et = o["EC"]["tuned_0.1"]
                            P(f"    EC m_out: " + ", ".join(f"{kk} {vv}" for kk, vv in e0.items()) + ("; tuned: " + ", ".join(f"{kk} {vv}" for kk, vv in et.items()) if et else "; tuned: n/a"))
                            P(f"    stability: omega^2 == 0 {o['stability']['omega2_identically_zero']}, t_grow(m_out) {o['stability']['t_grow_Gyr_m_out']}; MT3 t_grow {o['stability']['MT3_dust_alone_t_grow_Gyr_at_Rs']}; "
                              f"MT1 {o['MT1']}")
# ---------------- KA4 (CPF1 A2)
ka4 = {}
for lM, ref in ((9.4, 0.052), (10.45, 0.171), (10.7, 0.226), (10.9, 0.281)):
    rM = math.sqrt(G * 10 ** lM * Msun / A0["canonical"]); v = 2.727 / (1 + float(Xlaw(100 * KPC / rM))); ka4[str(lM)] = dict(val=v, ref=ref, pass_=bool(abs(v - ref) <= 0.001))
RES["KA"]["KA4"] = dict(rows=ka4, pass_=all(r_["pass_"] for r_ in ka4.values()))
P("KA4 CPF1 A2: " + ", ".join(f"{k_} {v_['val']:.4f} (ref {v_['ref']})" for k_, v_ in ka4.items()) + f" -> {'PASS' if RES['KA']['KA4']['pass_'] else 'FAIL'}")
# ---------------- N4 H9-100/300
H9 = {}
for f in FOOTS:
    for lM in (9.4, 10.45, 10.7, 10.9):
        for z in ZS:
            for k in KS:
                r = row(f, z, k, lM); xk = r["x_k"]; CR, (Xs, xsc, xta, xf, rM) = CRf(f, lM, z); rMk = rM / KPC
                for sup in ("S1", "S2", "S3"):
                    D = Dsup(S1 if sup == "S1" else S2, f, lM, z, k) if sup != "S3" else SMULT * r["s_k"]
                    S = D * float(Xlaw(xk)); xs = xs_of(S); rr = {}
                    for rk in (100.0, 300.0):
                        xx = min(rk / rMk, xta); law = 1 + float(Xlaw(xx))
                        m0 = 1 + min(float(Xlaw(xx)), S); m1 = m0 + (max(0.0, float(CR(xx)) - float(CR(max(xk, xs)))) if xx > xs else 0.0)
                        rr[str(rk)] = dict(T0=m0 / law, T1=m1 / law)
                    H9[f"{f}|{lM}|z{z}|k{k}|{sup}"] = dict(D=D, S=S, R_s_kpc=xs * rMk, ratios=rr, R_s_over_R_fold=xs / xf)
RES["H9"] = H9
for f in FOOTS:
    for sup in ("S1", "S2", "S3"):
        sel = [v for kk, v in H9.items() if kk.startswith(f + "|") and kk.endswith(sup) and ("|10.7|" in kk or "|10.9|" in kk)]
        m100 = min(v["ratios"]["100.0"]["T0"] for v in sel); m300 = min(v["ratios"]["300.0"]["T0"] for v in sel)
        m100b = min(v["ratios"]["100.0"]["T1"] for v in sel); m300b = min(v["ratios"]["300.0"]["T1"] for v in sel)
        rf = [v["R_s_over_R_fold"] for kk, v in H9.items() if kk.startswith(f + "|") and kk.endswith(sup) and "z0.3" in kk and ("|10.7|" in kk or "|10.9|" in kk)]
        RES.setdefault("H9_summary", {})[f"{f}|{sup}"] = dict(min100_T0=m100, min300_T0=m300, min100_T1=m100b, min300_T1=m300b,
            amount_100=("LIFTED" if m100 >= 0.794 else "STANDS"), amount_300=("LIFTED" if m300 >= 0.794 else "STANDS"), R_s_over_R_fold_z03=[min(rf), max(rf)])
        P(f"[{f}] H9 KiDS cells (10.7/10.9) {sup}: min ratio T0 100 kpc {m100:.3f} -> {RES['H9_summary'][f'{f}|{sup}']['amount_100']}, 300 kpc {m300:.3f} -> "
          f"{RES['H9_summary'][f'{f}|{sup}']['amount_300']}; T1 {m100b:.3f} / {m300b:.3f}; R_s/R_fold(z0.3) {min(rf):.3f}-{max(rf):.3f} (E4 {1.004 if f == 'canonical' else 1.050})")
for kk, v in H9.items():
    if kk.endswith("S1"): P(f"  {kk}: D {v['D']:.3f} S {v['S']:.2f} R_s {v['R_s_kpc']:.0f} kpc; ratio 100 {v['ratios']['100.0']['T0']:.3f} (T1 {v['ratios']['100.0']['T1']:.3f}), 300 {v['ratios']['300.0']['T0']:.3f} (T1 {v['ratios']['300.0']['T1']:.3f})")
# ---------------- KiDS P2 (PD1's pointwise line, 59 points)
src = open(os.path.join(REPO, "closure_2026_11_06", "QX5_cluster_terms", "qx5.py")).read(); cut = src.index("XC, SP, EL, LE, GR = ")
NS = {"__file__": os.path.join(REPO, "closure_2026_11_06", "QX5_cluster_terms", "qx5.py"), "__name__": "qx5_lib"}
_a = sys.argv; sys.argv = [sys.argv[0]]
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src[:cut], "qx5_lib", "exec"), NS)
sys.argv = _a; LE = NS["lensing"](); G5 = NS["G"]
def glaw(gN, a0): return 0.5 * gN + math.sqrt(0.25 * gN * gN + a0 * gN)
LMS = [8.0, 9.0, 9.4, 10.0, 10.45, 10.7, 10.9, 11.2, 11.5]
KI = {}
for f in FOOTS:
    a0 = A0[f]
    for z in ZS:
        for k in KS:
            lxk = np.log10([row(f, z, k, m)["x_k"] for m in LMS]); lsk = np.log10([row(f, z, k, m)["s_k"] for m in LMS])
            for sup in ("S1", "S3", "inf"):
                for var in ("T0", "T1"):
                    if sup == "inf" and var == "T1": continue
                    sh = []
                    for p in LE:
                        Mb = p["Mb"]; lM = math.log10(Mb / Msun); R = math.sqrt(G5 * Mb / p["gbar"]); rM = math.sqrt(G5 * Mb / a0); xx = R / rM
                        lMc = min(max(lM, LMS[0]), LMS[-1]); xk = 10 ** float(np.interp(lMc, LMS, lxk))
                        if sup == "inf": S = math.inf
                        elif sup == "S1": S = Dsup(S1, f, lM, z, k) * float(Xlaw(xk))
                        else: S = SMULT * 10 ** float(np.interp(lMc, LMS, lsk)) * float(Xlaw(xk))
                        M = 1 + min(float(Xlaw(xx)), S)
                        if var == "T1" and math.isfinite(S):
                            xs = xs_of(S)
                            if xx > xs:
                                CR, hh = CRf(f, lMc, z); M += max(0.0, float(CR(xx)) - float(CR(max(xk, xs)))) * 1.0
                        sh.append(math.log10(G5 * M * Mb / R ** 2 / glaw(p["gbar"], a0)))
                    sh = np.array(sh); KI[f"{f}|z{z}|k{k}|{sup}|{var}"] = dict(status="PASS" if np.all(np.abs(sh) <= 0.05) else "FAIL",
                        max_abs=float(np.max(np.abs(sh))), n_over=int(np.sum(np.abs(sh) > 0.05)), mean=float(sh.mean()), n=len(sh))
RES["KiDS"] = KI
for kk, v in KI.items(): P(f"KiDS {kk}: {v['status']} max |shift| {v['max_abs']:.3f} ({v['n_over']}/{v['n']} over), mean {v['mean']:+.3f}")
RES["KA"]["KA5"] = dict(max_abs=max(KI[f"{f}|z{z}|k{k}|inf|T0"]["max_abs"] for f in FOOTS for z in ZS for k in KS))
RES["KA"]["KA5"]["pass_"] = bool(RES["KA"]["KA5"]["max_abs"] < 1e-9)
c_main = [v for kk, v in RES["cells"].items() if not v.get("empty")]
RES["KA"]["KA2"] = dict(max=max(v["KA2"] for v in c_main)); RES["KA"]["KA2"]["pass_"] = bool(RES["KA"]["KA2"]["max"] <= 1e-9)
c_t0 = [v for kk, v in RES["cells"].items() if not v.get("empty") and kk.endswith("T0")]
RES["KA"]["KA3"] = dict(max=max(v["KA3"] for v in c_t0)); RES["KA"]["KA3"]["pass_"] = bool(RES["KA"]["KA3"]["max"] <= 1e-5)
P(f"KA2 max {RES['KA']['KA2']['max']:.1e} -> {'PASS' if RES['KA']['KA2']['pass_'] else 'FAIL'}; KA3 (T0) max {RES['KA']['KA3']['max']:.1e} -> {'PASS' if RES['KA']['KA3']['pass_'] else 'FAIL'}; "
  f"KA5 {RES['KA']['KA5']['max_abs']:.1e} -> {'PASS' if RES['KA']['KA5']['pass_'] else 'FAIL'}")
RES["seconds"] = round(time.time() - T0, 1); RES["log"] = LOG
P(f"done [{RES['seconds']} s]")
json.dump(RES, open(OUTF, "w"), indent=1, default=float)
