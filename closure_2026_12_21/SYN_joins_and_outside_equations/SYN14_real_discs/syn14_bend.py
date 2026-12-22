"""SYN14 step 3: w1 of each real disc per unit extra pull along its axis. python3 -B syn14_bend.py -> _external_data/syn14_warps/bend.npz, syn14_bend.out. Reads no measured warp (only the paper's suppression factors, sizes, halos).
Rings of an exponential disc, stiffness of Newton plus the law (SYN12's operators, functions of q = G M_b/(a0 R_d^2) alone), held by the cold halo. Halo rigid, or live: rho_cold = rho(Phi) in the frame that falls with the galaxy.
Live halo, l = 1: psi = change of its potential for unit fall a_sys, in the disc's frame:  psi'' + 2 psi'/r - 2 psi/r^2 = kappa (psi + r), kappa = 4 pi G rho'/Phi'.  Without a_sys the halo's centre follows the disc entirely; what is left is only the lag psi."""
from syn14_pull import *
import syn12_disc as sd
from scipy.linalg import solve_banded
ED = os.path.join(HERE, *[".."] * 3, "_external_data", "syn14_warps"); O = open(os.path.join(HERE, "syn14_bend.out"), "w"); BAD = 0
def P(*a): print(*a, flush=True); print(*a, file=O, flush=True)
def ck(ok, m):
    global BAD; P(("PASS " if ok else "FAIL ") + m); BAD += not ok
from astropy.io import fits
S_ = np.load(ED + "/sources.npz"); N = np.load(ED + "/measurement/measurement/new_w1.npz"); H = np.load(ED + "/catalogue/catalogue/warp_halos.npy"); I = S_["rows"]; own = S_["own"]; Mb = S_["Mb"][own]; Ms = 10 ** S_["lm"][own]; D = S_["dD"]
c = fits.open(ED + "/catalogue/catalogue/warp_match.fits")[1].data[N["warp_match_row"][I]]
th = np.asarray(N["th50"], float)[I]; Re = th / 206265 * D * 1e3; Rd = np.clip(Re / 0.941, 0.3, 30); P(f"{len(I)} discs; R_e (their R_eff column over th50 x distance: median {np.median(H[I,4]/Re):.3f}); R_d (1, 16, 50, 84, 99 per cent) {np.percentile(Rd,[1,16,50,84,99]).round(2)} kpc; lg M_b {np.percentile(np.log10(Mb),[1,16,50,84,99]).round(2)}")
G_ = 4.30091e-6                                                                                         # kpc (km/s)^2 / Msun
Vv, rs, rh = 10 ** H[I, 9], 10 ** H[I, 11], 10 ** H[I, 13]; M200 = Vv ** 3 / (10 * G_ * 0.07); R200 = G_ * M200 / Vv ** 2; con = R200 / rs; nfw = 16 * np.pi * rh * rs ** 3 * (np.log(1 + con) - con / (1 + con)); P(f"halo from the paper's abundance matching: M_200/M_b (16, 50, 84) {np.percentile(M200/Mb,[16,50,84]).round(0)}; c {np.percentile(con,[16,50,84]).round(1)}; mass from its rho(r_s) over mass from V_vir {np.percentile(nfw/M200,[16,50,84]).round(2)}")
# ring operators against q
QG = np.geomspace(0.003, 60, 15); NB = sd.NB; TAB = []
for q in QG: SN, SL, E = sd.system(q, 1e-4); m = np.array([(sd.fields(0 * sd.R, q, 0.0, False)[0] * b * sd.dV).sum() for b in sd.BR]); TAB.append(np.concatenate([m, E / E.sum(), (0.5 * (SN + SN.T) / q).ravel(), (0.5 * (SL + SL.T) / q).ravel()]))
TAB = np.array(TAB); E2 = sd.system(1.0, 1e-2)[2]; E1 = sd.system(1.0, 1e-4)[2]; P(f"shape of the push with an outside field of 0.01 a0 instead of 0.0001: largest change {np.abs(E2/E2.sum()-E1/E1.sum()).max()/np.abs(E1/E1.sum()).max():.3f} of its peak")
ops = lambda q: np.array([np.interp(math.log(min(max(q, QG[0]), QG[-1])), np.log(QG), TAB[:, j]) for j in range(TAB.shape[1])])
# projection, window, matched filter: linear in the ring heights, so one vector
LX = 3 * 0.941; xx = np.linspace(-LX, LX, 201); yy = np.linspace(-14, 14, 1401); RXY = np.sqrt(xx[:, None] ** 2 + yy ** 2); wl = np.exp(-RXY); Ix = wl.sum(1); wl /= Ix[:, None]
def mf_vec(mid):
    """matched-filter w1 as a vector on midline values"""
    w = np.sqrt(Ix / Ix.max()); X_ = np.stack([np.ones_like(xx), xx, np.sqrt(np.abs(xx))], 1) * w[:, None]; row = np.linalg.pinv(X_)[2] * w; return 0.5 * LX ** -0.5 / (1.5 * 2.5) * (row @ mid)
BXY = np.einsum("jxy,xy->xj", sd.basis(RXY), wl); WV = mf_vec(BXY)                                                # projected edge-on, light-weighted
rr = (np.arange(1400) + 0.5) * 0.01; B1 = sd.basis(rr); sg = np.exp(-rr) * rr * 0.01
def gnfw(M, R2, rs_, g):
    """enclosed cold mass and density slope on a log grid of r [kpc], smooth end near R_200"""
    r = np.geomspace(1e-3, 30 * R2, 900); x = r / rs_; rho = x ** -g * (1 + x) ** (g - 3) * np.exp(-(r / (1.5 * R2)) ** 2); l = math.log(r[1] / r[0]); f = rho * r ** 3; m = np.concatenate([[0], np.cumsum(0.5 * (f[1:] + f[:-1])) * l]) + f[0] / (3 - g); k = M / np.interp(R2, r, m); return r, m * k, rho * k / (4 * np.pi)
def live(r, Mc, rho, Mb_, Rd_):
    """psi/r for unit a_sys, and its mean pull over a round disc (must be M_cold/M_b)"""
    l = math.log(r[1] / r[0]); x = r / Rd_; Md = Mb_ * (1 - (1 + x) * np.exp(-x)); k = 4 * np.pi * np.gradient(rho, r) * r ** 4 / (Mc + Md); n = len(r); A = np.zeros((3, n)); b = k * r                      # psi_ss + psi_s - 2 psi - k psi = k r
    A[1] = -2 / l ** 2 - 2 - k; A[0, 2:] = 1 / l ** 2 + 0.5 / l; A[2, :-2] = 1 / l ** 2 - 0.5 / l; A[1, 0] = -1 / l - 1; A[0, 1] = 1 / l; b[0] = 0; A[1, -1] = 1 / l + 2; A[2, -2] = -1 / l; b[-1] = 0; p = solve_banded((1, 1), A, b)
    dp = np.gradient(p, r); w = np.gradient(Md, r); return p / r, float(np.sum(w * (dp / 3 + 2 * p / (3 * r)) * np.gradient(r)) / Mb_)
def bend(q, Mb_, Rd_, M, R2, rs_, g, mode, stiff="law", power=None):
    """(w1, mean offset in kpc) per unit dA [m/s^2]; power = (mu, slope): the paper's bare power-law halo"""
    t = ops(q); m, E = t[:NB], t[NB:2 * NB]; SN = t[2 * NB:2 * NB + NB * NB].reshape(NB, NB) * q; SL = t[2 * NB + NB * NB:].reshape(NB, NB) * q; aR = GM * Mb_ / (Rd_ * 1e-3) ** 2 / q                             # = a0 [m/s^2]
    S = {"law": SN + SL, "newton": SN, "none": 1e-9 * SN}[stiff]; S = S - np.diag(S.sum(1)); R_ = rr * Rd_
    if power: Mr = power[0] * (R_ / (0.941 * Rd_)) ** (3 - power[1]); f = 1.0; E = m                               # M_halo(<R) in units of M_b here
    else: r, Mc, rho = gnfw(M, R2, rs_, g); Mr = np.interp(R_, r, Mc) / Mb_; f = Mc[-1] / (Mc[-1] + Mb_)
    nu = Mr * q / rr ** 3; mm = (B1 * sg).sum(1); Hm = np.einsum("ik,jk,k->ij", B1, B1, sg * nu); rhs = (E - (1 - f) * m) / aR
    if mode == "rigid": z = np.linalg.solve(S + Hm, rhs)
    else:
        # the halo's centre sits where its pull on the bent disc sums to the lag pull alone (weights H 1, not the mass), so the forces on the disc balance exactly
        h1 = Hm.sum(1); ps, chk = live(r, Mc, rho, Mb_, Rd_); P2 = h1 if mode == "live, rigid shape" else (B1 * sg * np.interp(R_, r, ps)).sum(1); z = np.linalg.pinv(S + Hm - np.outer(h1, h1) / h1.sum()) @ (rhs - P2 * rhs.sum() / P2.sum()); return float(WV @ z), chk / (Mc[-1] / Mb_)
    return float(WV @ z), float(mm @ z) * Rd_
if __name__ == "__main__":
    pick0 = np.random.default_rng(0).permutation(len(I))[:50]
    # control: the paper's own suppression without seeing, its halo, Newton's stiffness
    # The image step (seeing, pixels, the window of +-0.45 R_e that clips the light) is taken from their run without self-gravity, disc by disc; their full run then tests my stiffness.
    mu = N["sg_mu"][I]; zf = np.sqrt(np.abs(xx)); an = np.trapz(np.abs(xx) * (zf - zf.mean()), xx) / LX ** 3; un = an * 0.941 ** 2.5 / mu / (GM * Mb / (Rd * 1e-3) ** 2)          # Eq. 17 on z = |x|^0.5, the paper's in-plane halo-only bend
    own_ = {k: np.array([bend(1.0, Mb[i], Rd[i], 0, 0, 0, 0.5, "rigid", k, power=(mu[i], 0.5))[0] for i in range(len(I))]) / un for k in ("none", "newton")}
    ob = N["S2_mf_proj"][I] / own_["none"]; bad = ~(np.isfinite(ob) & (ob > 0) & (ob < 1.5)); med = float(np.median(ob[~bad])); ob[bad] = med; P(f"image step, theirs without self-gravity over my bare projection ({np.median(own_['none']):.3f}): (1, 16, 50, 84, 99) {np.percentile(ob,[1,16,50,84,99]).round(2)}; {bad.sum()} without a usable value get the median")
    S0 = N["S2_mf_fid"][I]; k = (S0 > 0.02) & (mu > 1e-3); rt = (own_["newton"] * ob / S0)[k]; ck(abs(np.median(rt) - 1) < 0.15, f"the paper's full suppression from my rings, its halo, Newton's stiffness: mine over theirs, median {np.median(rt):.3f} (16 to 84: {np.percentile(rt,16):.3f} to {np.percentile(rt,84):.3f}); their median {np.median(S0[k]):.3f}, {k.sum()} discs")
    d_ = [abs(bend(*q_, "live, rigid shape")[0] / bend(*q_, "rigid")[0] - 1) for q_ in [(GM * Mb[i] / (Rd[i] * 1e-3) ** 2 / A0["canonical"], Mb[i], Rd[i], M200[i], R200[i], rs[i], 0.5) for i in pick0]]; ck(max(d_) < 1e-6, f"halo that only shifts and does not change shape, through the live route, over the rigid route: largest difference {max(d_):.1e} (50 discs)")
    out = {}; cases = [(f, g, md) for f in FOOT for g in (0.5, 1.0) for md in ("rigid", "live")]
    for f, g, md in cases:
        q = GM * Mb / (Rd * 1e-3) ** 2 / A0[f]; v = np.array([bend(q[i], Mb[i], Rd[i], M200[i], R200[i], rs[i], g, md) for i in range(len(I))]); out[f"{f}|{g}|{md}"] = v[:, 0] * ob; out[f"{f}|{g}|{md}|x"] = v[:, 1]
        P(f"{f:9s} slope {g} {md:5s}: w1 for a pull of 1e-12 m/s^2 (16, 50, 84) {np.percentile(v[:,0]*ob*1e-12,[16,50,84])}; " + (f"offset for it {np.median(v[:,1])*1e-12*1e3:.0f} pc" if md == "rigid" else f"check, pull of the lagging halo on the disc over what balance asks (16, 50, 84): {np.percentile(v[:,1],[16,50,84]).round(3)}") + f"; negative {np.mean(v[:,0]<0):.3f}; outside the q table {np.mean((q<QG[0])|(q>QG[-1])):.3f}")
    for f in FOOT:
        for g in (0.5, 1.0): r_ = out[f"{f}|{g}|live"] / out[f"{f}|{g}|rigid"]; P(f"{f} slope {g}: live over rigid (16, 50, 84) {np.percentile(r_,[16,50,84]).round(2)}")
    i0 = int(np.argmin(np.abs(np.log10(Mb) - 10))); f = "canonical"; q0 = GM * Mb[i0] / (Rd[i0] * 1e-3) ** 2 / A0[f]
    P(f"one disc, lg M_b {np.log10(Mb[i0]):.2f}, R_d {Rd[i0]:.1f} kpc, slope 0.5: rigid {bend(q0,Mb[i0],Rd[i0],M200[i0],R200[i0],rs[i0],0.5,'rigid')[0]*1e-12:.2e}, halo x 2 {bend(q0,Mb[i0],Rd[i0],2*M200[i0],R200[i0]*2**(1/3),rs[i0]*2**(1/3),0.5,'rigid')[0]*1e-12:.2e}, Newton's stiffness {bend(q0,Mb[i0],Rd[i0],M200[i0],R200[i0],rs[i0],0.5,'rigid','newton')[0]*1e-12:.2e}, live {bend(q0,Mb[i0],Rd[i0],M200[i0],R200[i0],rs[i0],0.5,'live')[0]*1e-12:.2e}, live halo x 2 {bend(q0,Mb[i0],Rd[i0],2*M200[i0],R200[i0]*2**(1/3),rs[i0]*2**(1/3),0.5,'live')[0]*1e-12:.2e}")
    np.savez(ED + "/bend.npz", ob=ob, Rd=Rd, th=th, **out); P("ALL PASS" if not BAD else f"{BAD} FAIL"); sys.exit(1 if BAD else 0)
