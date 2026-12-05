#!/usr/bin/env python3
"""XF2: the A1 system evolved past a moving SPARC-mass disc. A copy of XF1's xf1_hydro.py (closure_2026_11_08/
XF1_moving_host_field, itself from MS3's hydro_ms3.py); the diff is committed as xf2_hydro.diff. Criteria
FROZEN_CRITERIA.md (e301144cbb) and DEPARTURES.md.

Unchanged from XF1: the (ln r, theta) grid, the HLL fluxes, minmod reconstruction, RK2, the ghost cells and the wind
boundary, the stiffness fluid (h = q/M^2), the signed advected tracer s (the phantom; the forces see q - 1 + s), the
force cadence (every 10 steps), checkpoint / SIGTERM / RSS guard.
Changed (each listed in the diff):
  - cells from xf2_cells.json; code units L0 = R_A, w, rho_h; the body is an exponential disc (or a point mass) as a
    finite-volume Poisson source (xf2_kernel.disc_source)
  - the force kernel is the NONLINEAR constraint solved directly each force update (xf2_kernel.Nonlinear.solve_chi),
    not XF1's linear response; the HEDGEHOG phantom is the nonlinear static state (xf2_kernel.static_solve)
  - start H: the frame AT REST for r < r_s with the phantom in place, wind beyond (the standing clock); HM = XF1's
    hedgehog (frame at wind speed everywhere); U = XF1's uniform; RING = a planted tracer ring (KA4)
  - the core (r < r_in): its static charge is held and the net charge flux through the inner face is added to it; it
    enters the forces as a face-0 flux (bookkeeping exact)
  - readouts: Gauss charge inside the readout spheres (time series), flags (floors, runaway speeds), l = 1 drift,
    in-plane charge force at the snapshots
  - --legsign -1 (T3: the Legendre force with the wrong sign)

  python3 xf2_hydro.py --cell M1e+10_w250 --foot canonical --start H --res A [--nowind] [--nograv] [--legsign -1] [--special]
POST HOC, information only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
"""
import os, sys, json, time, signal, argparse, resource, math
sys.dont_write_bytecode = True
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import xf2_kernel as K                                                         # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--cell", required=True); ap.add_argument("--foot", required=True, choices=("canonical", "alt"))
ap.add_argument("--special", action="store_true", help="cell from the 'special' list (T2, point-mass comparison)")
ap.add_argument("--start", choices=("H", "HM", "U", "RING"), required=True)
ap.add_argument("--res", choices=("A", "B"), required=True)
ap.add_argument("--nograv", action="store_true", help="body gravity and every force off (XF1 --nograv)")
ap.add_argument("--nowind", action="store_true", help="frame at rest everywhere, outer boundary at rest (C1)")
ap.add_argument("--legsign", type=float, default=1.0)
ap.add_argument("--domcell", default=None, help="C1: take the domain / t_end of this cell (default: --cell)")
ap.add_argument("--nforce", type=int, default=None, help="force cadence; default (D6): 10 (XF1) if the lag growth Gamma10 <= 10, else 0 = forces at both RK stages"); ap.add_argument("--chunk", type=int, default=64); ap.add_argument("--rss_mb", type=float, default=1500.0)
ap.add_argument("--tend", type=float, default=None)
a = ap.parse_args()

CJ = json.load(open(os.path.join(HERE, "xf2_cells.json")))
cell = (CJ["special"] if a.special else CJ["cells"])[a.foot][a.cell]
dom = CJ["cells"][a.foot][a.domcell] if a.domcell else cell
POINT = bool(cell["point"])
MINF = float(cell["M_inf"]); XE = float(cell["x_e"]); A0C = float(cell["a0_code"]); KQ = float(cell["kappa_q"])
RIN, ROUT, RS = float(dom["r_in"]), float(dom["r_out"]), float(dom["r_s"])
TEND = float(a.tend) if a.tend is not None else float(dom["t_end"])
RD = float(cell["Rd_over_RA"]); Z0 = float(cell["z0_over_Rd"]) * RD
RREAD = {k: float(v) for k, v in cell["r_read"].items()}
NFORCE = a.nforce          # resolved after the static state (D6)
tag = f"{a.cell}_{a.foot}_{a.start}_{a.res}" + ("_NOGRAV" if a.nograv else "") + ("_NOWIND" if a.nowind else "") + ("_LEGNEG" if a.legsign < 0 else "") \
      + (f"_dom{a.domcell}" if a.domcell else "") + (f"_t{TEND:g}" if a.tend is not None else "")
D = os.path.join(HERE, "work", "parts", tag); os.makedirs(D, exist_ok=True)
if os.path.exists(os.path.join(D, "done.json")):
    print("already done", tag); sys.exit(0)
PAR = dict(tag=tag, cell=a.cell, foot=a.foot, start=a.start, res=a.res, nograv=a.nograv, nowind=a.nowind, legsign=a.legsign, domcell=a.domcell,
           gpar=cell["gpar"], M_b=cell["M_b"], w_kms=cell["w_kms"], point=POINT, M_inf=MINF, x_e=XE, a0_code=A0C, kappa_q=KQ, rin=RIN, rout=ROUT, r_s=RS,
           tend=TEND, r_read=RREAD, nforce=NFORCE)

M2 = MINF ** 2
dln, NT = {"A": (0.05, 80), "B": (0.075, 54)}[a.res]
NR = int(round(np.log(ROUT / RIN) / dln))
re = RIN * np.exp(dln * np.arange(NR + 1))
te = np.linspace(0, np.pi, NT + 1)
G = 2
lr = np.log(RIN) + dln * (np.arange(-G, NR + G) + 0.5)
rcg = np.exp(lr)
dth = np.pi / NT
tcg = (np.arange(-G, NT + G) + 0.5) * dth
Rg, Tg = np.meshgrid(rcg, tcg, indexing="ij")
rm, rp = re[:-1][:, None], re[1:][:, None]
cm, cp = np.cos(te[:-1])[None, :], np.cos(te[1:])[None, :]
VOL = (rp ** 3 - rm ** 3) / 3 * (cm - cp)
RC = 0.75 * (rp ** 4 - rm ** 4) / (rp ** 3 - rm ** 3) * np.ones_like(cm)
TC = 0.5 * (te[:-1] + te[1:])[None, :] * np.ones_like(rm)
AR = (re ** 2)[:, None] * (cm - cp)
AT = np.sin(te)[None, :] * ((rp ** 2 - rm ** 2) / 2)
SRC_R = (AR[1:] - AR[:-1]) / VOL
SRC_T = (AT[:, 1:] - AT[:, :-1]) / VOL
OPS = K.Ops(re, te)
NL = K.Nonlinear(OPS, A0C, XE)
gsign = 0.0 if a.nograv else 1.0
FORCES_ON = not a.nograv
# ---------------------------------------------------------------- body (disc or point) and the nonlinear static state
T0s = time.monotonic()
SIG_B, F_IN, BODY_INFO = K.disc_source(OPS, RD, Z0, point=POINT)
PHI_B = OPS.poisson(SIG_B + OPS.inner_source(F_IN))
gbr, gbt = OPS.centroid_grad(PHI_B)
GRAV = gsign * gbr; GRAV_T = gsign * gbt                                       # inward body gravity (XF1 sign)
PHI1, KDQ_S, DF0_S, STATIC_INFO = K.static_solve(OPS, NL, SIG_B, F_IN)
DQ_S = (KDQ_S / KQ).reshape(NR, NT)                                            # static phantom, rho_h units
Q_STATIC = K.q_enclosed(OPS, KDQ_S, DF0_S, list(RREAD.values())); DF0_STATIC = DF0_S.copy()
STATIC_INFO.update(body=BODY_INFO, f_in_minmax=[float(np.min(F_IN)), float(np.max(F_IN))], wall_s=time.monotonic() - T0s, s_min=float(DQ_S.min()), s_max=float(DQ_S.max()),
                   Q_static={k: float(v) for k, v in zip(RREAD, Q_STATIC)}, core_Qk=float(2 * np.pi * np.sum(DF0_S * OPS.AR[0])))
# D6: lag growth of the force cadence, Gamma(N) = 0.5 * max(kq q_total) * N * dt_cap * t_end; N = 10 kept iff Gamma(10) <= 1
_W2 = float(np.max(KDQ_S + KQ)) if a.start in ("H", "HM") else KQ; _DTC = 0.4 * float(np.min(np.diff(re))); GAMMA10 = 0.5 * _W2 * 10 * _DTC * TEND
if NFORCE is None:                                         # D7: every phantom-carrying run without lag; U keeps XF1's cadence
    NFORCE = 0 if a.start in ("H", "HM") else 10
STATIC_INFO.update(max_kq_qtotal=_W2, Gamma10=GAMMA10, nforce=NFORCE); PAR["nforce"] = NFORCE; PAR["Gamma10"] = GAMMA10
# the static fixed point of the force kernel (reported): grad chi - grad Phi_q - body gravity at the static state
I = (slice(G, G + NR), slice(G, G + NT))
_tm, _tp = te[:-1], te[1:]
SC = ((_tp - _tm) / 2 - (np.sin(2 * _tp) - np.sin(2 * _tm)) / 4) / (np.cos(_tm) - np.cos(_tp))
CC = ((np.sin(_tp) ** 2 - np.sin(_tm) ** 2) / 2) / (np.cos(_tm) - np.cos(_tp))
SCg = np.concatenate([-SC[:G][::-1], SC, -SC[-G:][::-1]]); CCg = np.concatenate([CC[:G][::-1], CC, CC[-G:][::-1]])
SING = np.ones_like(Tg) * SCg[None, :]
wind_u = -CCg; wind_v = np.abs(SCg)
SINF = np.concatenate([np.zeros(G - 2), np.sin(te), np.zeros(G - 2)])
up_mask = np.cos(tcg) > 0
CORE = {"dQk": 0.0}                                                            # net kq * charge accreted through face 0

# start tracer (phantom) and its r^-3 continuation into the outer ghosts (XF1)
if a.start in ("H", "HM"):
    S_STATIC = DQ_S.copy()
elif a.start == "RING":
    R0 = RREAD["30RA"] / 3; Z0r = RREAD["30RA"] / 3; wdt = 0.15 * R0
    S_STATIC = np.exp(-(((RC * np.sin(TC) - R0) ** 2 + (RC * np.cos(TC) - Z0r) ** 2) / wdt ** 2))
else:
    S_STATIC = np.zeros((NR, NT))
S_GHOST = np.zeros((G, NT))
for k_ in range(G):
    S_GHOST[k_] = (S_STATIC[-1] * (RC[-1, 0] / rcg[G + NR + k_]) ** 3) if a.start in ("H", "HM") else 0.0
S_GHOST = np.concatenate([S_GHOST[:, :G][:, ::-1], S_GHOST, S_GHOST[:, -G:][:, ::-1]], axis=1)


def bc(W):
    q, u, v, c = W
    for k in range(G):
        for f_ in (q, u, c):
            f_[:, G - 1 - k] = f_[:, G + k]; f_[:, G + NT + k] = f_[:, G + NT - 1 - k]
        v[:, G - 1 - k] = -v[:, G + k]; v[:, G + NT + k] = -v[:, G + NT - 1 - k]
    for k in range(G):                                    # inner: transmit (XF1)
        sl_ = np.log(np.maximum(q[G + 1], 1e-14) / np.maximum(q[G], 1e-14))
        sl_ = np.clip(sl_, -2 * dln, 2 * dln)
        q[G - 1 - k] = q[G] * np.exp(-(k + 1) * sl_); v[G - 1 - k] = v[G]; u[G - 1 - k] = u[G]; c[G - 1 - k] = c[G]
    for k in range(G):                                    # outer
        i = G + NR + k
        if a.nowind:
            q[i] = 1.0; u[i] = 0.0; v[i] = 0.0; c[i] = S_GHOST[k] / q[i]
        else:
            q[i] = np.where(up_mask, 1.0, q[G + NR - 1]); u[i] = np.where(up_mask, wind_u, np.maximum(u[G + NR - 1], 0.0))
            v[i] = np.where(up_mask, wind_v, v[G + NR - 1]); c[i] = np.where(up_mask, 0.0, c[G + NR - 1])
    return W


def minmod(a_, b_):
    return np.where(a_ * b_ > 0, np.sign(a_) * np.minimum(np.abs(a_), np.abs(b_)), 0.0)


def hll(qL, uL, vL, qR, uR, vR, cL=None, cR=None):
    cs_L = np.sqrt(qL / M2); cs_R = np.sqrt(qR / M2)
    SL = np.minimum(uL - cs_L, uR - cs_R); SR = np.maximum(uL + cs_L, uR + cs_R)
    pL = qL ** 2 / (2 * M2); pR = qR ** 2 / (2 * M2)
    FL = (qL * uL, qL * uL * uL + pL, qL * uL * vL); FR = (qR * uR, qR * uR * uR + pR, qR * uR * vR)
    UL = (qL, qL * uL, qL * vL); UR = (qR, qR * uR, qR * vR)
    out = []
    for fl, fr, ul, ur in zip(FL, FR, UL, UR):
        fh = (SR * fl - SL * fr + SL * SR * (ur - ul)) / (SR - SL)
        out.append(np.where(SL >= 0, fl, np.where(SR <= 0, fr, fh)))
    if cL is not None:
        out.append(out[0] * np.where(out[0] > 0, cL, cR))
    return out


def recon_(f, ax):
    d = np.diff(f, axis=ax)
    if ax == 0:
        s = minmod(d[:-1], d[1:])
        fL = f[1:-1] + 0.5 * s; fR = f[1:-1] - 0.5 * s
        return fL[:-1], fR[1:]
    s = minmod(d[:, :-1], d[:, 1:])
    fL = f[:, 1:-1] + 0.5 * s; fR = f[:, 1:-1] - 0.5 * s
    return fL[:, :-1], fR[:, 1:]


FR_R = np.zeros((NR, NT)); FR_T = np.zeros((NR, NT)); CHI = PHI1.copy() if a.start in ("H", "HM") else np.zeros(NR * NT); KSTAT = dict(n=0, fail=0, it=0, refac=0, clip=0)
if a.start not in ("H", "HM"):
    DF0_S = np.zeros_like(DF0_S)                                               # U / RING: no phantom anywhere, the core included
F0FLUX = {"v": 0.0}                                                            # anomalous charge flux out through face 0 (per rhs call)


def core_flux0():
    """face-0 flux of the core's charge: the static per-theta dF_r0 plus the accreted charge as a monopole."""
    return DF0_S + CORE["dQk"] / (4 * np.pi * RIN ** 2)


def force_update(q, c):
    global FR_R, FR_T, CHI
    if not FORCES_ON:
        return
    dq = (q[I] - 1.0) + c[I] * q[I]
    src = KQ * dq.ravel() + OPS.inner_source(core_flux0())
    CHI, inf = NL.solve_chi(src, CHI)
    KSTAT["n"] += 1; KSTAT["it"] += inf["it"]; KSTAT["refac"] += inf["refac"]; KSTAT["fail"] += (not inf["ok"])
    PHIQ = OPS.poisson(src)
    cr, ct = OPS.centroid_grad(CHI); pr, pt = OPS.centroid_grad(PHIQ)
    FR_R = a.legsign * cr - pr; FR_T = a.legsign * ct - pt


def rhs_chunked(W, CHK):
    W = bc(W)
    q, u, v, c = W
    out = [np.empty((NR, NT)) for _ in range(4)]
    js = slice(G, G + NT); st = slice(G - 2, G - 2 + NT + 1)
    for i0 in range(0, NR, CHK):
        i1 = min(NR, i0 + CHK)
        gs = slice(i0, i1 + 2 * G)
        qL, qR = recon_(q[gs], 0); uL, uR = recon_(u[gs], 0); vL, vR = recon_(v[gs], 0); cL, cR = recon_(c[gs], 0)
        Fr = hll(np.maximum(qL[:, js], 1e-14), uL[:, js], vL[:, js], np.maximum(qR[:, js], 1e-14), uR[:, js], vR[:, js], cL[:, js], cR[:, js])
        if i0 == 0:                                       # XF2: anomalous charge flux through face 0 (q - 1 part and tracer part)
            mflux = Fr[0][0]; qup = np.where(mflux > 0, np.maximum(qR[0, js], 1e-14), np.maximum(qL[0, js], 1e-14))
            F0FLUX["v"] = float(2 * np.pi * np.sum((mflux * (1 - 1 / qup) + Fr[3][0]) * AR[0]))
        ts = slice(G + i0, G + i1)
        qL, qR = recon_(q[ts], 1); uL, uR = recon_(u[ts], 1); cL, cR = recon_(c[ts], 1)
        vL, vR = recon_(v[ts] / SING[ts], 1)
        vL = vL * SINF[None, :]; vR = vR * SINF[None, :]
        Ft = hll(np.maximum(qL[:, st], 1e-14), vL[:, st], uL[:, st], np.maximum(qR[:, st], 1e-14), vR[:, st], uR[:, st], cL[:, st], cR[:, st])
        qi, ui, vi = q[ts, js], u[ts, js], v[ts, js]
        pi_ = qi ** 2 / (2 * M2)
        ar, at_, vo, rc_ = AR[i0:i1 + 1], AT[i0:i1], VOL[i0:i1], RC[i0:i1]
        out[0][i0:i1] = -(Fr[0][1:] * ar[1:] - Fr[0][:-1] * ar[:-1] + Ft[0][:, 1:] * at_[:, 1:] - Ft[0][:, :-1] * at_[:, :-1]) / vo
        out[1][i0:i1] = -(Fr[1][1:] * ar[1:] - Fr[1][:-1] * ar[:-1] + Ft[2][:, 1:] * at_[:, 1:] - Ft[2][:, :-1] * at_[:, :-1]) / vo \
            + qi * vi * vi / rc_ + pi_ * SRC_R[i0:i1] - qi * GRAV[i0:i1] + qi * FR_R[i0:i1]
        out[2][i0:i1] = -(Fr[2][1:] * ar[1:] - Fr[2][:-1] * ar[:-1] + Ft[1][:, 1:] * at_[:, 1:] - Ft[1][:, :-1] * at_[:, :-1]) / vo \
            - qi * ui * vi / rc_ + pi_ * SRC_T[i0:i1] - qi * GRAV_T[i0:i1] + qi * FR_T[i0:i1]
        out[3][i0:i1] = -(Fr[3][1:] * ar[1:] - Fr[3][:-1] * ar[:-1] + Ft[3][:, 1:] * at_[:, 1:] - Ft[3][:, :-1] * at_[:, :-1]) / vo
    return out


def to_prim(U):
    q = np.maximum(U[0], 1e-14)
    return q, U[1] / q, U[2] / q, U[3] / q


DT_CAP = 0.4 * float(np.min(re[1:] - re[:-1]))
QVAC, VCLIP = 1e-6, 5.0


def dt_of(W):
    q, u, v = (x_[I] for x_ in W[:3])
    cs = np.sqrt(q / M2)
    drr = (re[1:] - re[:-1])[:, None]
    return min(0.4 * min(np.min(drr / (np.abs(u) + cs)), np.min(RC * dth / (np.abs(v) + cs))), DT_CAP)


# ---------------------------------------------------------------- readouts
RR = np.array(list(RREAD.values()))
DV = 2 * np.pi * VOL
MASK_RMAX = (RC <= float(dom["r_max"]))


def readout(U, parts=False):
    q, u, v, c = to_prim(U)
    dq = (q - 1.0) + U[3]
    Qk = K.q_enclosed(OPS, KQ * dq.ravel(), core_flux0(), RR)
    if parts:                                                  # XF2 (D1): the phantom tracer (+ core) and the host background compression q - 1
        Qs = K.q_enclosed(OPS, KQ * U[3].ravel(), core_flux0(), RR)
        return Qk / Q_STATIC, dq, Qs / Q_STATIC, (Qk - Qs) / Q_STATIC
    return Qk / Q_STATIC, dq


def diag(U, dq):
    q, u, v, c = to_prim(U)
    sp_ = np.hypot(u, v); absq = np.abs(q - 1.0) + np.abs(U[3])
    tot = float(np.sum((absq * DV)[MASK_RMAX])) + 1e-300
    flag = ((q <= QVAC) | (sp_ >= VCLIP * 0.999)) & MASK_RMAX
    l1 = float(np.sum((dq * RC * np.cos(TC) * DV)[MASK_RMAX])) / (float(np.sum((np.abs(dq) * RC * DV)[MASK_RMAX])) + 1e-300)
    return dict(flag_frac=float(np.sum((absq * DV)[flag])) / tot, n_flag=int(flag.sum()), max_speed=float(sp_.max()), q_min=float(q.min()), l1=l1,
                Qk_domain=float(KQ * np.sum(dq * DV)), core_dQk=CORE["dQk"])


def inplane(dq):
    """in-plane (theta nearest pi/2) radial force of the charge (incl. core) at the readouts over the static one (information)."""
    src = KQ * dq.ravel() + OPS.inner_source(core_flux0()); ph = OPS.poisson(src); gr, _ = OPS.centroid_grad(ph)
    src0 = KDQ_S + OPS.inner_source(DF0_STATIC); ph0 = OPS.poisson(src0); gr0, _ = OPS.centroid_grad(ph0)
    j = NT // 2 - 1 if NT % 2 == 0 else NT // 2
    jj = [j, j + 1] if NT % 2 == 0 else [j]
    g = gr[:, jj].mean(1); g0 = gr0[:, jj].mean(1)
    return {k: float(np.interp(np.log(r_), np.log(OPS.rc), g) / np.interp(np.log(r_), np.log(OPS.rc), g0)) for k, r_ in RREAD.items()}


# ---------------------------------------------------------------- init / resume
Wg = [np.zeros_like(Rg) for _ in range(4)]
ck = os.path.join(D, "state.npz")
TS = []
if os.path.exists(ck):
    z_ = np.load(ck, allow_pickle=True); U = [z_["q"], z_["mr"], z_["mt"], z_["s"]]; tnow = float(z_["t"]); nstep = int(z_["n"]); nsnap = int(z_["ns"])
    CORE["dQk"] = float(z_["core"]); CHI = z_["chi"]; TS = list(json.loads(str(z_["ts"]))); its = int(z_["its"])
    print(f"resume {tag} at t {tnow:.2f}", flush=True)
else:
    q0 = np.ones_like(RC)
    s0 = S_STATIC.copy()
    if a.nowind:
        u0 = 0 * RC; v0 = 0 * RC
    else:
        u0 = -CC[None, :] * np.ones_like(RC); v0 = SC[None, :] * np.ones_like(RC)
        if a.start == "H":                                 # the standing clock: frame at rest inside r_s
            rest = RC < RS; u0 = np.where(rest, 0.0, u0); v0 = np.where(rest, 0.0, v0)
    U = [q0.copy(), q0 * u0, q0 * v0, s0]; tnow = 0.0; nstep = 0; nsnap = 0; its = 0

SNAPS = [TEND * f for f in (0.2, 0.4, 0.6, 0.8, 0.9, 1.0)]
TSAMP = TEND / 400.0
stop = {"flag": False}
signal.signal(signal.SIGTERM, lambda *_: stop.update(flag=True))


def save_ck():
    np.savez(ck + ".tmp.npz", q=U[0], mr=U[1], mt=U[2], s=U[3], t=tnow, n=nstep, ns=nsnap, core=CORE["dQk"], chi=CHI, ts=json.dumps(TS), its=its)
    os.replace(ck + ".tmp.npz", ck)


def full(Ui):
    q, u, v, c = to_prim(Ui)
    Wg[0][I] = q; Wg[1][I] = u; Wg[2][I] = v; Wg[3][I] = c
    return Wg


def sample():
    f, dq, fs, fq = readout(U, parts=True); d = diag(U, dq)
    zc = float(np.sum(U[3] * RC * np.cos(TC) * DV) / (np.sum(U[3] * DV) + 1e-300))       # tracer centroid z (KA4)
    TS.append(dict(t=tnow, f=[float(x) for x in f], fs=[float(x) for x in fs], fq=[float(x) for x in fq], zc=zc, s_tot=float(np.sum(U[3] * DV)), **{k: d[k] for k in ("flag_frac", "max_speed", "l1", "Qk_domain", "core_dQk")}))


if nstep == 0:
    sample()
print(f"{tag} static: {json.dumps(STATIC_INFO, default=float)[:600]}", flush=True)
T0 = time.monotonic(); lastck = T0
W = full(U); force_update(W[0], W[3])
if nstep == 0:
    fr0 = float(np.max(np.hypot(FR_R - GRAV, FR_T - GRAV_T)) / max(float(np.max(np.abs(GRAV))), 1e-300)) if FORCES_ON else None
    STATIC_INFO["fixed_point_net_force_over_max_grav"] = fr0
    print(f"{tag} static fixed point: max|net force| / max gravity {fr0}", flush=True)
while nsnap < len(SNAPS):
    W = full(U)
    if NFORCE == 0 or nstep % NFORCE == 0:
        force_update(W[0], W[3])
    dt = min(dt_of(W), SNAPS[nsnap] - tnow)
    if dt < 1e-6:                                          # D7 stall guard
        tmp = os.path.join(D, "done.json.tmp")
        json.dump(dict(tag=tag, t=tnow, steps=nstep, wall_s=time.monotonic() - T0, NR=NR, NT=NT, par=PAR, static=STATIC_INFO, kernel=KSTAT, stalled=True,
                       readout_keys=list(RREAD), ts=TS, peak_rss_mb=0.0, args=vars(a)), open(tmp, "w"), indent=0, default=float)
        os.replace(tmp, os.path.join(D, "done.json")); print("STALLED", tag, "t", tnow, flush=True); sys.exit(5)
    if os.environ.get("XF2_DEBUG") and dt < 1e-4:
        q_, u_, v_ = (x_[I] for x_ in W[:3]); spd = np.hypot(u_, v_); ii = np.unravel_index(np.argmax(spd), spd.shape)
        print("DEBUG t", tnow, "dt", dt, "max speed", spd[ii], "at r", RC[ii], "theta", TC[ii], "q", q_[ii], "s", U[3][ii], "FR", FR_R[ii], FR_T[ii], "GRAV", GRAV[ii],
              "u,v", u_[ii], v_[ii], "nbr q", q_[max(ii[0]-2,0):ii[0]+3, max(ii[1]-2,0):ii[1]+3].round(4).tolist(), flush=True)
        np.savez(os.path.join(D, "debug.npz"), q=q_, u=u_, v=v_, s=U[3], FR=FR_R, FT=FR_T, RC=RC, TC=TC); sys.exit(9)
    k1 = rhs_chunked(W, a.chunk); fl1 = F0FLUX["v"]
    U1 = [U[k] + dt * k1[k] for k in range(4)]
    W = full(U1)
    if NFORCE == 0:                                       # D6: forces at the second RK stage too (no lag)
        force_update(W[0], W[3])
    k2 = rhs_chunked(W, a.chunk); fl2 = F0FLUX["v"]
    U = [0.5 * (U[k] + U1[k] + dt * k2[k]) for k in range(4)]
    U[0] = np.maximum(U[0], 1e-14)
    vac = U[0] < QVAC                                     # XF2 (D1): speed clip in near-vacuum cells only, |w| <= VCLIP w; counted and flagged
    if vac.any():
        for k_ in (1, 2):
            lim = VCLIP * U[0]; bad = vac & (np.abs(U[k_]) > lim)
            if bad.any():
                KSTAT["clip"] += int(bad.sum()); U[k_] = np.where(bad, np.sign(U[k_]) * lim, U[k_])
    CORE["dQk"] += -KQ * dt * 0.5 * (fl1 + fl2)          # outward flux leaves the core
    tnow += dt; nstep += 1
    if not np.all(np.isfinite(U[0])) or not np.all(np.isfinite(U[3])):
        json.dump(dict(tag=tag, error="non-finite", t=tnow, n=nstep), open(os.path.join(D, "error.json"), "w")); sys.exit(2)
    if tnow >= (its + 1) * TSAMP - 1e-12:
        its += 1; sample()
    if tnow >= SNAPS[nsnap] - 1e-12:
        q, u, v, c = to_prim(U)
        f, dq = readout(U); d = diag(U, dq)
        np.savez(os.path.join(D, f"snap_{nsnap:02d}.npz"), q=q, u=u, v=v, s=U[3], t=tnow, re=re, te=te, par=json.dumps(PAR), f=f,
                 diag=json.dumps(d), inplane=json.dumps(inplane(dq)), core=CORE["dQk"])
        nsnap += 1; save_ck()
        print(f"{tag} snap {nsnap}/{len(SNAPS)} t {tnow:.2f} steps {nstep} wall {time.monotonic() - T0:.0f}s f {np.round(f, 4).tolist()} diag {d} kernel {KSTAT}", flush=True)
    if nstep % 2000 == 0:
        rss_ = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 * 1024 if sys.platform == "darwin" else 1024)
        if rss_ > a.rss_mb:
            save_ck(); print(f"RSS GUARD: peak {rss_:.0f} MB > {a.rss_mb:.0f} MB, checkpointed", flush=True); sys.exit(4)
        if time.monotonic() - lastck > 120:
            save_ck(); lastck = time.monotonic()
        print(f"{tag} t {tnow:.3f} dt {dt:.2e} steps {nstep} wall {time.monotonic() - T0:.0f}s f {np.round(TS[-1]['f'], 4).tolist()}", flush=True)
    if stop["flag"]:
        save_ck(); print("SIGTERM: checkpointed", flush=True); sys.exit(3)
rss_ = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 * 1024 if sys.platform == "darwin" else 1024)
np.savez(os.path.join(D, "static.npz"), dq_static=DQ_S, df0=DF0_STATIC, phi1=PHI1.reshape(NR, NT), sig_b=SIG_B.reshape(NR, NT), re=re, te=te)
tmp = os.path.join(D, "done.json.tmp")
json.dump(dict(tag=tag, t=tnow, steps=nstep, wall_s=time.monotonic() - T0, NR=NR, NT=NT, par=PAR, static=STATIC_INFO, kernel=KSTAT,
               readout_keys=list(RREAD), ts=TS, peak_rss_mb=rss_, args=vars(a)), open(tmp, "w"), indent=0, default=float)
os.replace(tmp, os.path.join(D, "done.json"))
print("done", tag, flush=True)
