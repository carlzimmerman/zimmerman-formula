"""CHQ1 Q1: can m_X be forced?  Dark SU(N) confinement tied to QCD at a unification scale, the mirror/twin route,
transfer ratios from an SM + X chemical-equilibrium solver, look-elsewhere nulls N1, N2, controls K1a-c.
Spec: FROZEN_CRITERIA.md (committed alone first).  usage: python3 -B chq1_q1.py [MUTATE]  -> chq1_q1[_MUTATE].json/.out
Adopts nothing; kappa = 1/2 and 5.41 FITTED; no network."""
import sys, math, json
from fractions import Fraction as Fr
import numpy as np
from scipy.integrate import solve_ivp
import chq1_guard as GD

MUT = len(sys.argv) > 1 and sys.argv[1] == "MUTATE"
TAG = "_MUTATE" if MUT else ""
OUT = []
def P(s=""): print(s, flush=True); OUT.append(s)

# ---------------- constants written in FROZEN_CRITERIA.md
MZ, ASMZ, DAS = 91.1876, 0.1180 * (1.1 if MUT else 1.0), 0.0009
MT, MB, MC = 172.7, 4.18, 1.27
MP = 0.938272
R_REC = 0.1209 / 0.02236
R_P = 0.1200 / 0.02237
SIG_P = R_P * math.hypot(0.0012 / 0.1200, 0.00015 / 0.02237)
MU_LIST = {"GUT 2e16": 2e16, "reduced Planck 2.435e18": 2.435e18, "Planck 1.221e19": 1.221e19}
AU_UNIFIED = 24.3                      # MSSM unified alpha^-1 (recalled textbook number; DEPARTURE D1)
TWO_PI = 2 * math.pi

def b0(N, nf): return 11.0 * N / 3.0 - 2.0 * nf / 3.0
def b1(N, nf): return 34.0 * N * N / 3.0 - (10.0 / 3.0) * N * nf - ((N * N - 1.0) / N) * nf

# ---------------- 1-loop QCD with thresholds
def ainv_run(ainv, mu0, mu1, nf, N=3):  # alpha^-1(mu1) from alpha^-1(mu0)
    return ainv + b0(N, nf) / TWO_PI * math.log(mu1 / mu0)

def qcd_lambda3(asmz, scale=1.0):
    """Lambda^(3) at 1 loop; quark thresholds scaled by `scale` (mirror) with alpha matched at scale*m_t from SM."""
    a = 1.0 / asmz
    if scale == 1.0:
        a_c = ainv_run(ainv_run(a, MZ, MB, 5), MB, MC, 4)
        return MC * math.exp(-TWO_PI * a_c / b0(3, 3))
    # mirror: SM alpha at mu_H = scale*m_t (run up from MZ with SM content), then down with twin thresholds
    muH = scale * MT
    aH = ainv_run(ainv_run(a, MZ, MT, 5), MT, muH, 6) if muH > MT else ainv_run(a, MZ, muH, 5)
    a_b = ainv_run(aH, muH, scale * MB, 5)
    a_c = ainv_run(a_b, scale * MB, scale * MC, 4)
    return scale * MC * math.exp(-TWO_PI * a_c / b0(3, 3))

def alpha3_inv_at(MU, asmz):
    return ainv_run(ainv_run(1.0 / asmz, MZ, MT, 5), MT, MU, 6)

# ---------------- 2-loop scale where alpha reaches 1 (scheme proxy)
def mu_at_alpha1(ainv_start, mu_start, N, nf, loops):
    B0, B1 = b0(N, nf), b1(N, nf)
    def rhs(t, y):
        al = y[0]
        return [-(B0 / TWO_PI) * al ** 2 - ((B1 / (8 * math.pi ** 2)) * al ** 3 if loops == 2 else 0.0)]
    ev = lambda t, y: y[0] - 1.0; ev.terminal = True
    s = solve_ivp(rhs, [0.0, -200.0], [1.0 / ainv_start], events=ev, rtol=1e-10, atol=1e-14, max_step=0.5)
    return mu_start * math.exp(s.t_events[0][0]) if len(s.t_events[0]) else float("nan")

def qcd_mu1(asmz, loops):  # same proxy on the QCD side: run MZ -> mb -> mc with 1-loop matching, then nf=3
    a = 1.0 / asmz
    a_c = ainv_run(ainv_run(a, MZ, MB, 5), MB, MC, 4)
    return mu_at_alpha1(a_c, MC, 3, 3, loops)

# ---------------- transfer ratio: SM + X chemical equilibrium (exact rationals)
def transfer_ratio(op):
    """mu in units of mu_Q.  Returns (n_X / n_B, B / (B - L) with X decoupled).  Fermion asym ~ g mu, boson ~ 2 g mu."""
    muQ = Fr(1); muL = -3 * muQ                         # sphaleron, 3 generations equal
    # hypercharge zero (X has Y = 0 for both operators): 6 mu_Q - 6 mu_L + 14 mu_H = 0
    muH = (6 * muL - 6 * muQ) / 14
    muu, mud, mue = muQ + muH, muQ - muH, muL - muH
    nB = Fr(1, 3) * (18 * muQ + 9 * muu + 9 * mud)
    nL = 6 * muL + 3 * mue
    if op == "O_B":   muX = muu + 2 * mud                 # X <-> u d d
    elif op == "O_L": muX = muL + muH                     # X <-> L H
    else: muX = Fr(0)
    nX = 2 * muX                                          # complex scalar, one dof, boson factor 2
    return abs(nX / nB), nB / (nB - nL)

# ---------------- confinement alphabet
CP = MP / qcd_lambda3(ASMZ)
def member_R(N, nf, MU, ainv_U, c, scaling="N/3", asmz=ASMZ):
    cp = MP / qcd_lambda3(asmz)
    lam = MU * math.exp(-TWO_PI * ainv_U / b0(N, nf))
    mX = (N / 3.0 if scaling == "N/3" else 1.0) * cp * lam
    return c * mX / MP, mX, lam

def theory_err(N, nf, MU, pres, c):
    # (i) alpha_s(M_Z) +- 0.0009 (prescription S only moves alpha_D through alpha_3(M_U); U keeps alpha_D, moves C_p)
    Rs = []
    for s in (+1, -1):
        a = ASMZ + s * DAS
        aU = alpha3_inv_at(MU, a) if pres == "S" else AU_UNIFIED
        Rs.append(member_R(N, nf, MU, aU, c, asmz=a)[0])
    e1 = 0.5 * abs(math.log(Rs[0] / Rs[1]))
    # (ii) 2-loop vs 1-loop, dark minus QCD (calibration cancels the common part)
    aU = alpha3_inv_at(MU, ASMZ) if pres == "S" else AU_UNIFIED
    d = math.log(mu_at_alpha1(aU, MU, N, nf, 2) / mu_at_alpha1(aU, MU, N, nf, 1))
    q = math.log(qcd_mu1(ASMZ, 2) / qcd_mu1(ASMZ, 1))
    e2 = abs(d - q)
    return math.hypot(e1, e2)          # in ln R

def main():
    GD.disk_ok("q1 start")
    P(f"CHQ1 Q1 {'MUTATE (alpha_s x 1.1)' if MUT else 'main'}")
    P(f"targets: R_rec = {R_REC:.5f} (m_X = {R_REC*MP:.4f} GeV at c_T = 1); R_P = {R_P:.4f} +- {SIG_P:.4f} "
      f"(m_X = {R_P*MP:.4f} GeV); window +- {math.log10(1+SIG_P/R_P):.4f} dex")
    P(f"QCD 1-loop Lambda^(3) = {qcd_lambda3(ASMZ)*1e3:.2f} MeV, C_p = m_p / Lambda = {CP:.4f}")
    res = dict(targets=dict(R_rec=R_REC, R_P=R_P, sig_P=SIG_P, mX_rec=R_REC * MP, mX_P=R_P * MP), C_p=CP,
               Lambda3=qcd_lambda3(ASMZ), alpha_s=ASMZ)

    # transfer ratios
    cB, k1c = transfer_ratio("O_B"); cL, _ = transfer_ratio("O_L"); _, bbl = transfer_ratio(None)
    P(f"transfer ratios (sphalerons on, X decouples before EW): c(O_B: X<->udd) = {cB} = {float(cB):.4f}; "
      f"c(O_L: X<->LH) = {cL} = {float(cL):.4f}; candidate c = 1")
    P(f"K1c: B/(B-L) with X decoupled = {bbl} (textbook 28/79): {'PASS' if bbl == Fr(28, 79) else 'FAIL'}")
    CT = sorted({Fr(1), cB, cL})
    res["transfer"] = dict(c_OB=str(cB), c_OL=str(cL), alphabet=[str(c) for c in CT], K1c=str(bbl), K1c_pass=bbl == Fr(28, 79))
    P(f"m_X needed per c_T (renames the fit): " + ", ".join(f"c={c}: {R_P/float(c)*MP:.3f} GeV" for c in CT))

    # members
    mem = []
    for N in (2, 3, 4, 5):
        for nf in range(1, 7):
            for mlab, MU in MU_LIST.items():
                for pres in ("S", "U"):
                    if pres == "U" and mlab != "GUT 2e16": continue
                    aU = alpha3_inv_at(MU, ASMZ) if pres == "S" else AU_UNIFIED
                    for c in CT:
                        R, mX, lam = member_R(N, nf, MU, aU, float(c))
                        R1, _, _ = member_R(N, nf, MU, aU, float(c), scaling="1")
                        spin0 = (N % 2 == 0) and nf >= 2
                        te = theory_err(N, nf, MU, pres, float(c))
                        mem.append(dict(N=N, nf=nf, MU=mlab, pres=pres, c=str(c), R=R, R_scale1=R1, mX=mX, LamD=lam,
                                        aU_inv=aU, spin0=spin0, th_err_lnR=te,
                                        lands=abs(R - R_P) <= SIG_P,
                                        lands_th=abs(math.log(R / R_P)) <= math.hypot(SIG_P / R_P, te)))
    lg = np.array([math.log10(m["R"]) for m in mem])
    hits = sum(m["lands"] for m in mem); hits_th = sum(m["lands_th"] for m in mem)
    P(f"\nconfinement alphabet: {len(mem)} members (N 2-5, n_f 1-6, M_U x3 (S) + GUT (U), c_T x{len(CT)}); "
      f"pure glue n_f=0 excluded (no conserved baryon number): 4 x 3 x 2 x {len(CT)} would-be members")
    P(f"log10 R spans {lg.min():+.2f} .. {lg.max():+.2f} ({lg.max()-lg.min():.1f} decades); "
      f"members within 1 decade of R_P: {int(np.sum(np.abs(lg-math.log10(R_P))<1))}")
    P(f"lands (Planck 1 sigma): {hits};  lands with theory error in quadrature: {hits_th}")
    near = sorted(mem, key=lambda m: abs(math.log(m['R'] / R_P)))[:8]
    P("nearest members: N nf M_U pres c_T | R | m_X GeV | theory err (ln R) | spin0")
    for m in near:
        P(f"  {m['N']} {m['nf']} {m['MU']:24s} {m['pres']} {m['c']:>5s} | {m['R']:.4g} | {m['mX']:.4g} | {m['th_err_lnR']:.3f} | {m['spin0']}")
    s0 = [m for m in mem if m["spin0"]]
    P(f"spin-0 subset: {len(s0)} members, lands {sum(m['lands'] for m in s0)}")

    # nulls (K2)
    rng = np.random.default_rng(20261209); ND = 100000
    lo, hi = lg.min(), lg.max(); w = math.log10(1 + SIG_P / R_P); wl = -math.log10(1 - SIG_P / R_P)
    tgt = math.log10(R_P)
    draws = rng.uniform(lo, hi, size=(ND, len(mem)))
    nh = np.sum((draws >= tgt - wl) & (draws <= tgt + w), axis=1)
    pN1 = float(np.mean(nh >= hits)); meanN1 = float(nh.mean())
    T = rng.uniform(0, 2, size=ND)
    hT = np.array([np.sum(np.abs(10 ** lg - 10 ** t) <= SIG_P / R_P * 10 ** t) for t in T])
    pN2 = float(np.mean(hT >= hits))
    P(f"\nK2 null N1 (log-uniform over the members' span, {len(mem)} per draw): mean hits {meanN1:.3f}, "
      f"P(hits >= {hits}) = {pN1:.4f}")
    P(f"K2 null N2 (target log-uniform in [1,100]): P(hits >= {hits}) = {pN2:.4f}")
    # secondary null: each member keeps its own theory-error window (ln R half-width), positions log-uniform
    hw = np.array([math.hypot(SIG_P / R_P, m["th_err_lnR"]) for m in mem]) / math.log(10)
    d2 = rng.uniform(lo, hi, size=(20000, len(mem)))
    nh2 = np.sum(np.abs(d2 - tgt) <= hw[None, :], axis=1)
    pN1th = float(np.mean(nh2 >= hits_th))
    P(f"K2 null N1 with each member's theory-error window: mean hits {nh2.mean():.2f}, P(hits >= {hits_th}) = {pN1th:.4f}")
    Lt = [m for m in mem if m["lands_th"]] or [dict(R=float("nan"), th_err_lnR=float("nan"))]
    P(f"  the {len(Lt)} theory-error landers: R from {min(m['R'] for m in Lt):.3g} to {max(m['R'] for m in Lt):.3g}; "
      f"theory error (ln R) {min(m['th_err_lnR'] for m in Lt):.2f} .. {max(m['th_err_lnR'] for m in Lt):.1f}; "
      f"with error <= 10 x the Planck window: {sum(m['th_err_lnR'] <= 10 * SIG_P / R_P for m in Lt)} "
      f"(they land only because they predict nothing to better than a factor {math.exp(min(m['th_err_lnR'] for m in Lt)):.1f})")
    res["N1_th"] = dict(p=pN1th, mean=float(nh2.mean()), hits_th=hits_th)
    word_conf = "NO" if hits == 0 else ("FORCED" if (pN1 < 0.01 and any(m['lands'] and m['th_err_lnR'] <= 10 * SIG_P / R_P for m in mem)) else "NUMEROLOGY")
    P(f"WORD (confinement): {word_conf}")

    # theory error vs window
    te = np.array([m["th_err_lnR"] for m in mem])
    P(f"theory error per member (ln R): median {np.median(te):.3f}, min {te.min():.3f}; Planck window (ln) {SIG_P/R_P:.4f}: "
      f"median error = {np.median(te)/(SIG_P/R_P):.0f} x the window")

    # mirror / twin
    P("\nmirror / twin route (Z2 copy, v'/v = r):")
    mir = []
    lam0 = qcd_lambda3(ASMZ)
    for r in (1, 2, 3, 4, 5, 7, 10):
        lr = qcd_lambda3(ASMZ, scale=float(r)) / lam0
        mpp = (MP - 0.045) * lr + 0.045 * r
        for c in CT:
            R = float(c) * mpp / MP
            mir.append(dict(r=r, Lam_ratio=lr, mp_twin=mpp, c=str(c), R=R, lands=abs(R - R_P) <= SIG_P))
        P(f"  r = {r:2d}: Lambda'/Lambda = {lr:.4f}, m_p' = {mpp:.4f} GeV, R(c=1) = {mpp/MP:.4f}")
    mh = sum(m["lands"] for m in mir)
    # r needed for R_P at c = 1 (continuous, for information: it is a fit)
    from scipy.optimize import brentq
    f = lambda lr_: ((MP - 0.045) * qcd_lambda3(ASMZ, scale=math.exp(lr_)) / lam0 + 0.045 * math.exp(lr_)) / MP - R_P
    rneed = math.exp(brentq(f, 0.0, math.log(1e4)))
    P(f"  lands: {mh} of {len(mir)};  v'/v needed for R_P at c = 1 (a fit, information): {rneed:.1f}")
    P(f"  twin baryon is a fermion (spin 1/2), not the spin-0 X of the candidate")
    word_mir = "NO" if mh == 0 else "NUMEROLOGY"
    P(f"WORD (mirror): {word_mir}")

    # K1a, K1b
    k1a = qcd_lambda3(ASMZ, scale=1.0 + 0.0) / lam0
    k1a_m = ((MP - 0.045) * 1.0 + 0.045) / MP
    # planted: N=4, nf=2, M_U=2e16, c=2, closed form written out independently
    aU = 1.0 / ASMZ + (23.0 / 3.0) / (2 * math.pi) * math.log(MT / MZ) + 7.0 / (2 * math.pi) * math.log(2e16 / MT)
    lam_pl = 2e16 * math.exp(-2 * math.pi * aU / (44.0 / 3.0 - 4.0 / 3.0))
    R_pl = 2.0 * (4.0 / 3.0) * CP * lam_pl / MP
    R_code = member_R(4, 2, 2e16, alpha3_inv_at(2e16, ASMZ), 2.0)[0]
    P(f"\nK1a exact mirror: Lambda'/Lambda = {k1a:.15f}, m_p'/m_p = {k1a_m:.15f}: {'PASS' if abs(k1a-1)<1e-12 and abs(k1a_m-1)<1e-12 else 'FAIL'}")
    P(f"K1b planted (N=4, n_f=2, GUT, c=2): closed form {R_pl:.12g}, code {R_code:.12g}: {'PASS' if abs(R_pl/R_code-1)<1e-10 else 'FAIL'}")
    combined_hits = hits + mh
    word = "NO" if combined_hits == 0 else ("FORCED" if word_conf == "FORCED" else "NUMEROLOGY")
    P(f"\nQ1 WORD (combined): {word}")
    res.update(members=mem, mirror=mir, hits=hits, hits_th=hits_th, spin0_hits=sum(m['lands'] for m in s0),
               N1=dict(p=pN1, mean=meanN1), N2=dict(p=pN2), word_conf=word_conf, word_mirror=word_mir, word=word,
               span_decades=float(lg.max() - lg.min()), lg_min=float(lo), lg_max=float(hi), r_needed=rneed,
               theory_err_median_lnR=float(np.median(te)), window_lnR=SIG_P / R_P,
               K1a=dict(lam=k1a, mp=k1a_m, pass_=abs(k1a - 1) < 1e-12), K1b=dict(closed=R_pl, code=R_code, pass_=abs(R_pl / R_code - 1) < 1e-10),
               peak_rss_gb=GD.peak_rss_gb())
    GD.dump(res, f"chq1_q1{TAG}.json")
    open(GD.os.path.join(GD.HERE, f"chq1_q1{TAG}.out"), "w").write("\n".join(OUT) + "\n")

if __name__ == "__main__":
    main()
