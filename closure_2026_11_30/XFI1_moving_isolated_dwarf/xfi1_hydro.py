#!/usr/bin/env python3
"""XFI1 Stage B: axisymmetric (ln r, theta) flow of the cosmic khronon frame past an ISOLATED Hernquist galaxy moving at V,
XF1's system with no host (x_e = 0) and the NONLINEAR force kernel. Lineage: closure_2026_11_08/XF1_moving_host_field/xf1_hydro.py
(AC15 S2 -> AC24 -> MS3 -> XF1); diff committed as xfi1_hydro.diff. Criteria: FROZEN_CRITERIA.md (XFI1, sha256 in FROZEN_SHA256.txt).

Code units: a (Hernquist scale), V, q_inf (the incoming cosmic charge).
  gravity of the body    -gpar/(r + 1)^2 radial, gpar = G M_b/(a V^2), analytic on the radial faces, face-averaged
  stiffness (AC15/XF1)   p = q^2/(2 M^2) on the fluid q only, M = V/c_s(q_inf)
  charge forces          dq = q - 1 + s; a_q = its multipole field (xf1_field.Multipole, l <= 24) on the radial faces;
                         Legendre field g_chi = -a_q/(1 - |a_q|/a0c) (QUMOND-type closure, exact for the spherical start);
                         net extra force on the frame -a_q x/(1 - x), x = |a_q|/a0c (capped 0.99, A1), face-averaged
  tracer s               the law's static phantom (HEDGEHOG start), advected with the frame; physical charge q + s
  twins                  --noadvect (T1: no flux of q and s), --nochargegrav (T2: frame force -g_N + g_chi only)
  python3 xfi1_hydro.py --foot canonical --cell 3 --start hedgehog --res coarse [--nowind] [--nograv] [--noadvect] [--nochargegrav]
Writes parts/<tag>/{state.npz (checkpoint), snap_XX.npz, done.json}. SIGTERM -> checkpoint and exit 3; rerun resumes.
One thread, RSS guard, nice it from the launcher. kappa = 1/2 and 5.41 FITTED; not theory closed. Adopts nothing.
"""
import os, sys, json, time, signal, argparse, resource, math
sys.dont_write_bytecode = True
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(REPO, "closure_2026_11_08", "XF1_moving_host_field"))
import xf1_field as XF                                                        # noqa: E402  (XF1's own module, read only)

ap = argparse.ArgumentParser()
ap.add_argument("--foot", required=True, choices=("canonical", "alt"))
ap.add_argument("--cell", type=int, required=True, help="index into xfi1_cells.json cells[foot]")
ap.add_argument("--bc", choices=("absorb", "reflect", "transmit"), default="transmit")
ap.add_argument("--start", choices=("uniform", "hedgehog"), required=True)
ap.add_argument("--res", choices=("coarse", "medium", "fine"), required=True)
ap.add_argument("--nograv", action="store_true", help="body and charge off (KA3)"); ap.add_argument("--nowind", action="store_true")
ap.add_argument("--noadvect", action="store_true", help="T1: no flux of q and s"); ap.add_argument("--nochargegrav", action="store_true", help="T2: frame force without the charge's own gravity")
ap.add_argument("--qinf_mult", type=float, default=1.0, help="reported bracket: q_inf x 200")
ap.add_argument("--tend", type=float, default=None); ap.add_argument("--rin", type=float, default=None); ap.add_argument("--rout", type=float, default=None)
ap.add_argument("--nforce", type=int, default=None); ap.add_argument("--chunk", type=int, default=64); ap.add_argument("--rss_mb", type=float, default=900.0)
ap.add_argument("--suffix", default="")
a = ap.parse_args()

CELLS = json.load(open(os.path.join(HERE, "xfi1_cells.json")))
cell = CELLS["cells"][a.foot][a.cell]
POINT = False; A_CODE = 1.0
GPAR = 0.0 if a.nograv else float(cell["gpar"]); KQ = float(cell["kappa_q"]) * a.qinf_mult; A0C = float(cell["a0_code"])
MINF = float(cell["M_inf"]) / math.sqrt(a.qinf_mult); XE = 0.0
RIN = a.rin if a.rin is not None else 0.05; ROUT = a.rout if a.rout is not None else 30.0; TEND = a.tend if a.tend is not None else 60.0
NFORCE = a.nforce if a.nforce is not None else 1     # A1: every step (the closure is stiff near |a_q| -> a0)
tag = f"{a.foot}_m{cell['logM']:g}_V{cell['V_kms']:g}_{a.start}_{a.res}" + ("_NOWIND" if a.nowind else "") + ("_NOGRAV" if a.nograv else "") \
      + ("_T1NOADVECT" if a.noadvect else "") + ("_T2NOCHARGEGRAV" if a.nochargegrav else "") + (f"_q{a.qinf_mult:g}" if a.qinf_mult != 1 else "") \
      + (f"_t{TEND:g}" if TEND != 60.0 else "") + a.suffix
D = os.path.join(HERE, "parts", tag); os.makedirs(D, exist_ok=True)
if os.path.exists(os.path.join(D, "done.json")):
    print("already done", tag); sys.exit(0)
PAR = dict(tag=tag, foot=a.foot, cell=a.cell, logM=cell["logM"], V_kms=cell["V_kms"], gpar=GPAR, M_inf=MINF, kappa_q=KQ, a0_code=A0C, a_pc=cell["a_pc"],
           r_read_code=[r_["r_code"] for r_ in cell["readouts"]], rin=RIN, rout=ROUT, tend=TEND, nograv=a.nograv, nowind=a.nowind, noadvect=a.noadvect,
           nochargegrav=a.nochargegrav, qinf_mult=a.qinf_mult, bc=a.bc, start=a.start, res=a.res, nforce=NFORCE)

M2 = MINF ** 2
dln, NT = {"coarse": (0.05, 80), "medium": (0.025, 160), "fine": (0.0125, 320)}[a.res]
NR = int(round(np.log(ROUT / RIN) / dln))
re = RIN * np.exp(dln * np.arange(NR + 1))                # radial edges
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
RC = 0.75 * (rp ** 4 - rm ** 4) / (rp ** 3 - rm ** 3) * np.ones_like(cm)   # volume centroid radius
TC = 0.5 * (te[:-1] + te[1:])[None, :] * np.ones_like(rm)
AR = (re ** 2)[:, None] * (cm - cp)
AT = np.sin(te)[None, :] * ((rp ** 2 - rm ** 2) / 2)
SRC_R = (AR[1:] - AR[:-1]) / VOL
SRC_T = (AT[:, 1:] - AT[:, :-1]) / VOL
gsign = 0.0 if a.nograv else 1.0
GRID = XF.Grid(re, te)
MP = XF.Multipole(GRID)


def cell_legendre(te_, lmax=XF.LMAX):
    """cell-averaged P_l over each theta cell, (1/(cm-cp)) int P_l dcos = [P_{l+1} - P_{l-1}]/((2l+1)(cm-cp)); l>0 moments of a
    theta-uniform charge then vanish exactly (A1; the midpoint table of xf1_field leaves O((l dtheta)^2) aliasing)."""
    from scipy.special import eval_legendre
    cm, cp = np.cos(te_[:-1]), np.cos(te_[1:]); W = np.zeros((lmax + 1, len(cm))); W[0] = 1.0
    for l in range(1, lmax + 1):
        W[l] = ((eval_legendre(l + 1, cm) - eval_legendre(l - 1, cm)) - (eval_legendre(l + 1, cp) - eval_legendre(l - 1, cp))) / ((2 * l + 1) * (cm - cp))
    return W


PL_CELL = cell_legendre(te)
GB_FACE = GPAR / (re + 1.0) ** 2                                   # Hernquist body field on the radial faces (inward)
GRAV = gsign * 0.5 * (GB_FACE[1:] + GB_FACE[:-1])[:, None] * np.ones((1, NT))   # face-averaged, as the charge forces
GRAV_T = np.zeros((NR, NT))
I = (slice(G, G + NR), slice(G, G + NT))
_tm, _tp = te[:-1], te[1:]
SC = ((_tp - _tm) / 2 - (np.sin(2 * _tp) - np.sin(2 * _tm)) / 4) / (np.cos(_tm) - np.cos(_tp))
CC = ((np.sin(_tp) ** 2 - np.sin(_tm) ** 2) / 2) / (np.cos(_tm) - np.cos(_tp))
SCg = np.concatenate([-SC[:G][::-1], SC, -SC[-G:][::-1]]); CCg = np.concatenate([CC[:G][::-1], CC, CC[-G:][::-1]])
SING = np.ones_like(Tg) * SCg[None, :]
wind_u = -CCg; wind_v = np.abs(SCg)
SINF = np.concatenate([np.zeros(G - 2), np.sin(te), np.zeros(G - 2)])
up_mask = np.cos(tcg) > 0
FORCES_ON = not a.nograv
ADV = 0.0 if a.noadvect else 1.0


def law(gN):
    return 0.5 * (gN + np.sqrt(gN * gN + 4 * gN * A0C))


def static_phantom():
    """the law's phantom of the Hernquist body, shell by shell from the enclosed phantom 4 pi g_q r^2 / kq (code units), with the
    phantom inside r_in put in the first shell, so the multipole field on every radial face r >= re[1] is the law's g_q."""
    gN = GPAR / (re + 1.0) ** 2; g = law(gN); gq = g * A0C / (A0C + g)
    Menc = 4 * np.pi * gq * re ** 2 / KQ
    dM = np.diff(Menc)
    shellV = 4 * np.pi / 3 * (re[1:] ** 3 - re[:-1] ** 3)
    return (dM / shellV)[:, None] * np.ones((1, NT)), float(Menc[0])


CORE = 0.0; S_STATIC = np.zeros((NR, NT)); S_GHOST = np.zeros((G, NT + 2 * G)); STATIC_INFO = None
if a.start == "hedgehog":
    S_STATIC, CORE = static_phantom()
    S_GHOST = np.zeros((G, NT))
    for k in range(G):
        S_GHOST[k] = S_STATIC[-1] * (RC[-1, 0] / rcg[G + NR + k]) ** 2          # the law's deep phantom falls as r^-2
    S_GHOST = np.concatenate([S_GHOST[:, :G][:, ::-1], S_GHOST, S_GHOST[:, -G:][:, ::-1]], axis=1)
    STATIC_INFO = dict(s_max=float(S_STATIC.max()), s_min=float(S_STATIC.min()), s_at_rout=float(S_STATIC[-1, 0]))
    print(f"{tag} static start: {STATIC_INFO}", flush=True)


def bc(W):
    q, u, v, c = W
    for k in range(G):                                    # theta axes: reflect v, even for the rest
        for f_ in (q, u, c):
            f_[:, G - 1 - k] = f_[:, G + k]; f_[:, G + NT + k] = f_[:, G + NT - 1 - k]
        v[:, G - 1 - k] = -v[:, G + k]; v[:, G + NT + k] = -v[:, G + NT - 1 - k]
    for k in range(G):                                    # inner
        q[G - 1 - k] = q[G + k]; v[G - 1 - k] = v[G + k]; c[G - 1 - k] = c[G + k]
        if a.bc == "reflect":
            u[G - 1 - k] = -u[G + k]
        elif a.bc == "absorb":
            u[G - 1 - k] = np.minimum(u[G], 0.0)
        else:                                             # transmit: q log-linear (index capped at 2), u, v, c zero-gradient
            sl_ = np.log(np.maximum(q[G + 1], 1e-14) / np.maximum(q[G], 1e-14))
            sl_ = np.clip(sl_, -2 * dln, 2 * dln)
            q[G - 1 - k] = q[G] * np.exp(-(k + 1) * sl_); v[G - 1 - k] = v[G]; u[G - 1 - k] = u[G]; c[G - 1 - k] = c[G]
    for k in range(G):                                    # outer
        i = G + NR + k
        if a.nowind:
            q[i] = 1.0
            u[i] = 0.0; v[i] = 0.0; c[i] = S_GHOST[k] / q[i]
        else:
            q[i] = np.where(up_mask, 1.0, q[G + NR - 1]); u[i] = np.where(up_mask, wind_u, np.maximum(u[G + NR - 1], 0.0))
            v[i] = np.where(up_mask, wind_v, v[G + NR - 1]); c[i] = np.where(up_mask, 0.0, c[G + NR - 1])
    return W


def minmod(a_, b_):
    return np.where(a_ * b_ > 0, np.sign(a_) * np.minimum(np.abs(a_), np.abs(b_)), 0.0)


def hll(qL, uL, vL, qR, uR, vR, cL=None, cR=None):
    """normal velocity u, tangential v; optional tracer concentration c (upwinded by the mass flux)."""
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


assert G == 2


def recon_(f, ax):
    d = np.diff(f, axis=ax)
    if ax == 0:
        s = minmod(d[:-1], d[1:])
        fL = f[1:-1] + 0.5 * s; fR = f[1:-1] - 0.5 * s
        return fL[:-1], fR[1:]
    s = minmod(d[:, :-1], d[:, 1:])
    fL = f[:, 1:-1] + 0.5 * s; fR = f[:, 1:-1] - 0.5 * s
    return fL[:, :-1], fR[:, 1:]


FR_R = np.zeros((NR, NT)); FR_T = np.zeros((NR, NT)); FPARTS = None       # charge forces on the frame at the centroids (code units)
NCAP = [0, 0, 0]                                                             # capped faces in the last update, faces per update


def force_update(q, c):
    global FR_R, FR_T, FPARTS
    if not FORCES_ON:
        return
    dq = (q[I] - 1.0) + c[I] * q[I]
    m = dq * GRID.dV; mom = MP.moments(m, Pl=PL_CELL)
    ar, at = MP.accel(mom, GRID.rc, GRID.re, GRID.tc, extra_point=CORE)   # G = 1 field on the radial faces; the static phantom inside r_in as a fixed core (HEDGEHOG)
    ar = ar * KQ / (4 * np.pi); at = at * KQ / (4 * np.pi)                # a_q (attractive toward positive charge)
    x = np.hypot(ar, at) / A0C; capped = x > 0.99; x = np.minimum(x, 0.99)          # A1: cap 0.99
    NCAP[0] = int(capped.sum()); NCAP[1] = int(x.size); NCAP[2] = max(NCAP[2], NCAP[0])
    if a.nochargegrav:                                                    # T2: frame force -g_N + g_chi (g_chi = -a_q/(1-x))
        fr_, ft_ = -ar / (1 - x), -at / (1 - x)
    else:                                                                 # -grad phi_q + grad chi = a_q - a_q/(1-x)
        fr_, ft_ = -ar * x / (1 - x), -at * x / (1 - x)
    FR_R = 0.5 * (fr_[1:] + fr_[:-1]); FR_T = 0.5 * (ft_[1:] + ft_[:-1])
    FPARTS = (0.5 * (ar[1:] + ar[:-1]), 0.5 * (at[1:] + at[:-1]))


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
        ts = slice(G + i0, G + i1)
        qL, qR = recon_(q[ts], 1); uL, uR = recon_(u[ts], 1); cL, cR = recon_(c[ts], 1)
        vL, vR = recon_(v[ts] / SING[ts], 1)
        vL = vL * SINF[None, :]; vR = vR * SINF[None, :]
        Ft = hll(np.maximum(qL[:, st], 1e-14), vL[:, st], uL[:, st], np.maximum(qR[:, st], 1e-14), vR[:, st], uR[:, st], cL[:, st], cR[:, st])
        qi, ui, vi = q[ts, js], u[ts, js], v[ts, js]
        pi_ = qi ** 2 / (2 * M2)
        ar, at_, vo, rc_ = AR[i0:i1 + 1], AT[i0:i1], VOL[i0:i1], RC[i0:i1]
        out[0][i0:i1] = ADV * -(Fr[0][1:] * ar[1:] - Fr[0][:-1] * ar[:-1] + Ft[0][:, 1:] * at_[:, 1:] - Ft[0][:, :-1] * at_[:, :-1]) / vo
        out[1][i0:i1] = -(Fr[1][1:] * ar[1:] - Fr[1][:-1] * ar[:-1] + Ft[2][:, 1:] * at_[:, 1:] - Ft[2][:, :-1] * at_[:, :-1]) / vo \
            + qi * vi * vi / rc_ + pi_ * SRC_R[i0:i1] - qi * GRAV[i0:i1] + qi * FR_R[i0:i1]
        out[2][i0:i1] = -(Fr[2][1:] * ar[1:] - Fr[2][:-1] * ar[:-1] + Ft[1][:, 1:] * at_[:, 1:] - Ft[1][:, :-1] * at_[:, :-1]) / vo \
            - qi * ui * vi / rc_ + pi_ * SRC_T[i0:i1] - qi * GRAV_T[i0:i1] + qi * FR_T[i0:i1]
        out[3][i0:i1] = ADV * -(Fr[3][1:] * ar[1:] - Fr[3][:-1] * ar[:-1] + Ft[3][:, 1:] * at_[:, 1:] - Ft[3][:, :-1] * at_[:, :-1]) / vo
    return out


def to_prim(U):
    q = np.maximum(U[0], 1e-14)
    return q, U[1] / q, U[2] / q, U[3] / q


DT_CAP = 0.4 * float(np.min(re[1:] - re[:-1]))          # the wind-speed CFL (|w| = V): binds only when the frame is at rest (no-wind holds)


def dt_of(W):
    q, u, v = (x_[I] for x_ in W[:3])
    cs = np.sqrt(q / M2)
    drr = (re[1:] - re[:-1])[:, None]
    dtf = 0.25 * float(np.min(np.sqrt(np.minimum(drr, RC * dth) / np.maximum(np.hypot(FR_R - GRAV, FR_T), 1e-300))))   # force limit (A1)
    return min(0.4 * min(np.min(drr / (np.abs(u) + cs)), np.min(RC * dth / (np.abs(v) + cs))), DT_CAP, dtf)


# ---------------------------------------------------------------- init / resume
Wg = [np.zeros_like(Rg) for _ in range(4)]
ck = os.path.join(D, "state.npz")
if os.path.exists(ck):
    z_ = np.load(ck); U = [z_["q"], z_["mr"], z_["mt"], z_["s"]]; tnow = float(z_["t"]); nstep = int(z_["n"]); nsnap = int(z_["ns"])
    print(f"resume {tag} at t {tnow:.2f}", flush=True)
else:
    r2 = RC
    q0 = np.ones_like(r2)
    s0 = S_STATIC.copy() if a.start == "hedgehog" else np.zeros_like(r2)
    if a.nowind:
        u0 = 0 * r2; v0 = 0 * r2
    else:
        u0 = -CC[None, :] * np.ones_like(r2); v0 = SC[None, :] * np.ones_like(r2)
    U = [q0.copy(), q0 * u0, q0 * v0, s0]; tnow = 0.0; nstep = 0; nsnap = 0

SNAPS = [TEND * f for f in (0.8, 0.85, 0.9, 0.95, 1.0)]
stop = {"flag": False}
signal.signal(signal.SIGTERM, lambda *_: stop.update(flag=True))


def save_ck():
    np.savez(ck + ".tmp.npz", q=U[0], mr=U[1], mt=U[2], s=U[3], t=tnow, n=nstep, ns=nsnap)
    os.replace(ck + ".tmp.npz", ck)


def full(Ui):
    q, u, v, c = to_prim(Ui)
    Wg[0][I] = q; Wg[1][I] = u; Wg[2][I] = v; Wg[3][I] = c
    return Wg


def force_diag():
    if not FORCES_ON or FPARTS is None:
        return dict(on=False)
    gmax = float(np.max(GRAV)) if gsign and np.max(GRAV) > 0 else None
    fmax = float(np.max(np.hypot(FR_R, FR_T)))
    return dict(on=True, max_force=fmax, max_force_over_max_grav=(fmax / gmax if gmax else None), capped_faces=NCAP[0], capped_faces_max=NCAP[2], faces=NCAP[1])


T0 = time.monotonic(); lastck = T0
W = full(U); force_update(W[0], W[3])
while nsnap < len(SNAPS):
    W = full(U)
    if nstep % NFORCE == 0:
        force_update(W[0], W[3])
    dt = min(dt_of(W), SNAPS[nsnap] - tnow)
    k1 = rhs_chunked(W, a.chunk)
    U1 = [U[k] + dt * k1[k] for k in range(4)]
    W = full(U1)
    k2 = rhs_chunked(W, a.chunk)
    U = [0.5 * (U[k] + U1[k] + dt * k2[k]) for k in range(4)]
    U[0] = np.maximum(U[0], 1e-14)
    tnow += dt; nstep += 1
    if not np.all(np.isfinite(U[0])) or not np.all(np.isfinite(U[3])):
        json.dump(dict(tag=tag, error="non-finite", t=tnow, n=nstep), open(os.path.join(D, "error.json"), "w")); sys.exit(2)
    if tnow >= SNAPS[nsnap] - 1e-12:
        q, u, v, c = to_prim(U)
        force_update(full(U)[0], full(U)[3])
        np.savez(os.path.join(D, f"snap_{nsnap:02d}.npz"), q=q, u=u, v=v, s=c * q, t=tnow, re=re, te=te, M=MINF, gpar=GPAR, kq=KQ, a0c=A0C,
                 fr=FR_R, ft=FR_T, core=CORE, par=json.dumps(PAR), fdiag=json.dumps(force_diag()))
        nsnap += 1; save_ck()
        print(f"{tag} snap {nsnap}/{len(SNAPS)} t {tnow:.2f} steps {nstep} wall {time.monotonic() - T0:.0f}s forces {force_diag()}", flush=True)
    if nstep % 2000 == 0:
        rss_ = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 * 1024 if sys.platform == "darwin" else 1024)
        if rss_ > a.rss_mb:
            save_ck(); print(f"RSS GUARD: peak {rss_:.0f} MB > {a.rss_mb:.0f} MB, checkpointed", flush=True); sys.exit(4)
        if time.monotonic() - lastck > 120:
            save_ck(); lastck = time.monotonic()
        print(f"{tag} t {tnow:.3f} dt {dt:.2e} steps {nstep} wall {time.monotonic() - T0:.0f}s", flush=True)
    if stop["flag"]:
        save_ck(); print("SIGTERM: checkpointed", flush=True); sys.exit(3)
rss_ = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 * 1024 if sys.platform == "darwin" else 1024)
json.dump(dict(tag=tag, t=tnow, steps=nstep, wall_s=time.monotonic() - T0, NR=NR, NT=NT, par=PAR, static=STATIC_INFO, forces=force_diag(),
               peak_rss_mb=rss_, args=vars(a)), open(os.path.join(D, "done.json"), "w"), indent=1, default=float)
print("done", tag, flush=True)
