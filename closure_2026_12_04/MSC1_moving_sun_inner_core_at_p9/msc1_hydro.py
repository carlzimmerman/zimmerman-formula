#!/usr/bin/env python3
"""MSC1 solver: a COPY of closure_2026_11_06/MS3_moving_sun_light/hydro_ms3.py (the original is not edited) with a
core mode for the moving Sun's inner core at P9 (h = q / chi_inf). Criteria: FROZEN_CRITERIA.md (03bb40e66a).

Legacy mode (no --core): every floating-point operation is MS3's (KA1 checks a coarse rerun against AC24 bit for bit).
  python3 -I -B msc1_hydro.py --M 234 --bc transmit --start uniform --res coarse --tend 1000

Core mode: code units R_A = 2 GM / w^2, w = 229.8 km/s, GM = 1/2, charge in chi_inf w^2 (h = q, M = 1);
domain [R_sun, 4 R_A]; inner wall; outer boundary by reading (S: ballistic Hoyle-Lyttleton inflow; N: zero inflow,
stagnation pressure on the face; static: no wind, wall). Frozen core mass in kg.
  python3 -I -B msc1_hydro.py --core 7.958e21 --foot canonical --reading S --res coarse [--twin T1] [--wind_mult 1e12]

Writes work/parts/<tag>/{state.npz (checkpoint), snap_XX.npz, done.json}; status line in work/status.txt.
SIGTERM -> checkpoint and exit 3; rerun with the same arguments resumes. kappa = 1/2 and 5.41 FITTED; adopts nothing.
"""
import os, sys, json, time, signal, argparse, resource, math
sys.dont_write_bytecode = True
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ap = argparse.ArgumentParser()
ap.add_argument("--M", type=float, default=1.0)
ap.add_argument("--bc", choices=("absorb", "reflect", "transmit"), default="reflect")
ap.add_argument("--start", choices=("uniform", "hedgehog"), default="uniform")
ap.add_argument("--res", choices=("coarse", "medium", "fine", "ultra"), required=True)
ap.add_argument("--mutate", action="store_true"); ap.add_argument("--nograv", action="store_true")
ap.add_argument("--nowind", action="store_true"); ap.add_argument("--tend", type=float, default=None)
ap.add_argument("--rin", type=float, default=2.0); ap.add_argument("--rout", type=float, default=2000.0)
ap.add_argument("--chunk", type=int, default=64); ap.add_argument("--rss_mb", type=float, default=1200.0)
ap.add_argument("--suffix", default="")
# MSC1 core mode
ap.add_argument("--core", type=float, default=0.0, help="frozen core mass in kg (0 = legacy MS3 mode)")
ap.add_argument("--foot", choices=("canonical", "alt"), default="canonical")
ap.add_argument("--reading", choices=("S", "N", "static"), default="S")
ap.add_argument("--twin", default="")
ap.add_argument("--wind_mult", type=float, default=1.0)
ap.add_argument("--seed", type=float, default=0.0, help="diagnostic: l=1 seed amplitude on the core")
ap.add_argument("--vacr", type=float, default=1e-6)
ap.add_argument("--vacfix", type=int, default=0, help="D3: 1 = near-vacuum wave-speed fix (core mode only)")
a = ap.parse_args()
VACFIX = bool(a.vacfix) and a.core > 0; VACR = a.vacr
CORE = a.core > 0
if a.tend is None:
    a.tend = 10.0 if CORE else 3000.0

# ---------------------------------------------------------------- MSC1 physical inputs (core mode)
Gn = 6.67430e-11; PC = 3.0856775814913673e16; MSUN = 1.98847e30; GMS = 1.32712440018e20; AU = 1.495978707e11
W = 229.8e3; RSUN = 6.957e8; LSTAR = 24.0; MU9 = 1e9 / (1e6 * PC); Kn = 4 * math.pi * Gn
RHO0 = {"canonical": 0.0447, "alt": 0.0514}


def units(foot):
    gamL = Kn * (LSTAR * PC) ** 2 / 2
    chi = 1 / gamL + MU9 ** 2 / Kn
    RA = 2 * GMS / W ** 2
    Mu = chi * W ** 2 * RA ** 3
    qw = RHO0[foot] * MSUN / PC ** 3 / (chi * W ** 2)
    return dict(chi=chi, RA=RA, Mu=Mu, qw=qw, rin=RSUN / RA, rout=4.0, tunit=RA / W)


if CORE:
    UN = units(a.foot)
    a.rin, a.rout = UN["rin"], UN["rout"]
    a.bc = "reflect"
    tag = f"core{a.core:.4g}_{a.foot}_{a.reading}_{a.res}" + (f"_{a.twin}" if a.twin else "") \
          + (f"_wind{a.wind_mult:g}" if a.wind_mult != 1.0 else "") + (f"_t{a.tend:g}" if a.tend != 10.0 else "") \
          + (f"_vf{a.vacr:g}" if VACFIX else "") + (f"_seed{a.seed:g}" if a.seed else "") + a.suffix
else:
    tag = f"M{a.M:g}_{a.bc}_{a.start}_{a.res}" + ("_MUTATE" if a.mutate else "") + ("_NOGRAV" if a.nograv else "") \
          + ("_NOWIND" if a.nowind else "") + (f"_t{a.tend:g}" if a.tend != 3000.0 else "") + a.suffix
D = os.path.join(HERE, "work", "parts", tag)
os.makedirs(D, exist_ok=True)
STATUS = os.path.join(HERE, "work", "status.txt")
if os.path.exists(os.path.join(D, "done.json")):
    print("already done", tag); sys.exit(0)

M2 = (1e3 if a.twin == "T1" else 1.0) if CORE else a.M ** 2       # T1: stiffness off by 1e3 in the equation of state
FLOOR = 1e-24 if CORE else 1e-14
dln, NT = {"coarse": (0.05, 80), "medium": (0.025, 160), "fine": (0.0125, 320), "ultra": (0.00625, 640)}[a.res]
NR = int(round(np.log(a.rout / a.rin) / dln))
re = a.rin * np.exp(dln * np.arange(NR + 1))            # radial edges
te = np.linspace(0, np.pi, NT + 1)
G = 2
rc_in = np.sqrt(re[:-1] * re[1:])
lr = np.log(a.rin) + dln * (np.arange(-G, NR + G) + 0.5)
rcg = np.exp(lr)
dth = np.pi / NT
tcg = (np.arange(-G, NT + G) + 0.5) * dth
Rg, Tg = np.meshgrid(rcg, tcg, indexing="ij")
rm, rp = re[:-1][:, None], re[1:][:, None]
cm, cp = np.cos(te[:-1])[None, :], np.cos(te[1:])[None, :]
VOL = (rp ** 3 - rm ** 3) / 3 * (cm - cp)
RC = 0.75 * (rp ** 4 - rm ** 4) / (rp ** 3 - rm ** 3) * np.ones_like(cm)   # volume centroid radius
TC = 0.5 * (te[:-1] + te[1:])[None, :] * np.ones_like(rm)
AR = (re ** 2)[:, None] * (cm - cp)                       # (NR+1, NT)
AT = np.sin(te)[None, :] * ((rp ** 2 - rm ** 2) / 2)      # (NR, NT+1)
SRC_R = (AR[1:] - AR[:-1]) / VOL
SRC_T = (AT[:, 1:] - AT[:, :-1]) / VOL
gsign = 0.0 if a.nograv else (-1.0 if a.mutate else 1.0)
GRAV = gsign * 0.5 / RC ** 2                             # inward acceleration magnitude GM/r^2, GM = 1/2
I = (slice(G, G + NR), slice(G, G + NT))
_tm, _tp = te[:-1], te[1:]
SC = ((_tp - _tm) / 2 - (np.sin(2 * _tp) - np.sin(2 * _tm)) / 4) / (np.cos(_tm) - np.cos(_tp))
CC = ((np.sin(_tp) ** 2 - np.sin(_tm) ** 2) / 2) / (np.cos(_tm) - np.cos(_tp))
SCg = np.concatenate([-SC[:G][::-1], SC, -SC[-G:][::-1]]); CCg = np.concatenate([CC[:G][::-1], CC, CC[-G:][::-1]])
SING = np.ones_like(Tg) * SCg[None, :]
wind_u = -CCg; wind_v = np.abs(SCg)
SINF = np.concatenate([np.zeros(G - 2), np.sin(te), np.zeros(G - 2)])
up_mask = np.cos(tcg) > 0
QW = 1.0


def hedgehog_q(r):
    return 1.0 + M2 * 0.5 / r


# ---------------------------------------------------------------- MSC1: ballistic primary stream (GM = 1/2, w = 1)
def ballistic(r, th):
    """primary (uncrossed) stream at (r, theta from the upstream axis): focusing factor n (AC15 grade.py:187-206, the
    first stream, in closed form n = |db/dr| / sin(theta)), u_r, v_theta, incoming flag."""
    th = np.clip(th, 1e-12, np.pi - 1e-12)
    A_ = (1 - np.cos(th)) / 2; B_ = np.sin(th)
    disc = np.sqrt(B_ * B_ + 4 * A_ / r)
    xp = (-B_ + disc) / (2 * A_)
    b = 1 / xp
    n = 1.0 / (r ** 2 * xp ** 2 * disc * np.sin(th))
    vt = b / r
    vr2 = np.maximum(1 + 1 / r - vt ** 2, 0.0)
    psi_p = np.pi - np.arctan(2 * b)
    inc = th < psi_p
    ur = np.where(inc, -np.sqrt(vr2), np.sqrt(vr2))
    return n, ur, vt, inc


if CORE:
    QWc = 0.0 if a.reading == "static" else UN["qw"] * a.wind_mult
    thm = np.where(tcg < 0, -tcg, np.where(tcg > np.pi, 2 * np.pi - tcg, tcg))
    avg = np.where(np.abs(np.sin(thm)) > 0, np.abs(SCg) / np.sin(thm), 1.0)          # point -> cell-average theta factor
    QB, UB, VB, INC = [], [], [], []
    for k in range(G):
        n_, ur_, vt_, inc_ = ballistic(rcg[G + NR + k], thm)
        QB.append(np.maximum(QWc * n_, FLOOR)); UB.append(ur_); VB.append(vt_ * avg); INC.append(inc_)
    n_f, ur_f, vt_f, inc_f = ballistic(re[-1], 0.5 * (te[:-1] + te[1:]))
    PEXT = np.where(inc_f, QWc * n_f * ur_f ** 2, 0.0)                               # Newtonian impact pressure
    VAC_Q = np.inf; VMAX = 3.0                   # D2: every cell; 3 exceeds every physical speed in the domain (2.87 at R_sun)


def bc(W):
    q, u, v = W
    for k in range(G):
        q[:, G - 1 - k] = q[:, G + k]; u[:, G - 1 - k] = u[:, G + k]; v[:, G - 1 - k] = -v[:, G + k]
        q[:, G + NT + k] = q[:, G + NT - 1 - k]; u[:, G + NT + k] = u[:, G + NT - 1 - k]; v[:, G + NT + k] = -v[:, G + NT - 1 - k]
    for k in range(G):
        q[G - 1 - k] = q[G + k]; v[G - 1 - k] = v[G + k]
        if a.bc == "reflect":
            u[G - 1 - k] = -u[G + k]
        elif a.bc == "absorb":
            u[G - 1 - k] = np.minimum(u[G], 0.0)
        else:
            sl_ = np.log(np.maximum(q[G + 1], 1e-14) / np.maximum(q[G], 1e-14))
            sl_ = np.clip(sl_, -2 * dln, 2 * dln)
            q[G - 1 - k] = q[G] * np.exp(-(k + 1) * sl_); v[G - 1 - k] = v[G]; u[G - 1 - k] = u[G]
    for k in range(G):
        i = G + NR + k
        if CORE:
            if a.reading == "S":
                q[i] = np.where(INC[k], QB[k], q[G + NR - 1]); u[i] = np.where(INC[k], UB[k], np.maximum(u[G + NR - 1], 0.0))
                v[i] = np.where(INC[k], VB[k], v[G + NR - 1])
            else:                                        # N / static: wall ghosts (slopes only); face flux set in rhs
                q[i] = q[G + NR - 1 - k]; u[i] = -u[G + NR - 1 - k]; v[i] = v[G + NR - 1 - k]
        elif a.nowind:
            q[i] = hedgehog_q(rcg[i]); u[i] = 0.0; v[i] = 0.0
        else:
            q[i] = np.where(up_mask, QW, q[G + NR - 1]); u[i] = np.where(up_mask, wind_u, np.maximum(u[G + NR - 1], 0.0))
            v[i] = np.where(up_mask, wind_v, v[G + NR - 1])
    return W


def minmod(a_, b_):
    return np.where(a_ * b_ > 0, np.sign(a_) * np.minimum(np.abs(a_), np.abs(b_)), 0.0)


def hll(qL, uL, vL, qR, uR, vR):
    cL = np.sqrt(qL / M2); cR = np.sqrt(qR / M2)
    if VACFIX:                                          # D3: a near-vacuum side's velocity does not set the wave speeds
        uRs = np.where(qR < VACR * qL, uL, uR); uLs = np.where(qL < VACR * qR, uR, uL)
        SL = np.minimum(uLs - cL, uRs - cR); SR = np.maximum(uLs + cL, uRs + cR)
    else:
        SL = np.minimum(uL - cL, uR - cR); SR = np.maximum(uL + cL, uR + cR)
    pL = qL ** 2 / (2 * M2); pR = qR ** 2 / (2 * M2)
    FL = (qL * uL, qL * uL * uL + pL, qL * uL * vL); FR = (qR * uR, qR * uR * uR + pR, qR * uR * vR)
    UL = (qL, qL * uL, qL * vL); UR = (qR, qR * uR, qR * vR)
    out = []
    for fl, fr, ul, ur in zip(FL, FR, UL, UR):
        fh = (SR * fl - SL * fr + SL * SR * (ur - ul)) / (SR - SL)
        out.append(np.where(SL >= 0, fl, np.where(SR <= 0, fr, fh)))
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


def rhs_chunked(W, CHK):
    W = bc(W)
    q, u, v = W
    out = [np.empty((NR, NT)) for _ in range(3)]
    js = slice(G, G + NT); st = slice(G - 2, G - 2 + NT + 1)
    for i0 in range(0, NR, CHK):
        i1 = min(NR, i0 + CHK)
        gs = slice(i0, i1 + 2 * G)
        qL, qR = recon_(q[gs], 0); uL, uR = recon_(u[gs], 0); vL, vR = recon_(v[gs], 0)
        Fr = hll(np.maximum(qL[:, js], FLOOR), uL[:, js], vL[:, js], np.maximum(qR[:, js], FLOOR), uR[:, js], vR[:, js])
        if CORE and a.reading != "S" and i1 == NR:      # MSC1 reading N / static: outer face = wall + external pressure
            Fr[0][-1] = 0.0; Fr[1][-1] = PEXT; Fr[2][-1] = 0.0
        ts = slice(G + i0, G + i1)
        qL, qR = recon_(q[ts], 1); uL, uR = recon_(u[ts], 1)
        vL, vR = recon_(v[ts] / SING[ts], 1)
        vL = vL * SINF[None, :]; vR = vR * SINF[None, :]
        Ft = hll(np.maximum(qL[:, st], FLOOR), vL[:, st], uL[:, st], np.maximum(qR[:, st], FLOOR), vR[:, st], uR[:, st])
        qi, ui, vi = q[ts, js], u[ts, js], v[ts, js]
        pi_ = qi ** 2 / (2 * M2)
        ar, at_, vo, rc_ = AR[i0:i1 + 1], AT[i0:i1], VOL[i0:i1], RC[i0:i1]
        out[0][i0:i1] = -(Fr[0][1:] * ar[1:] - Fr[0][:-1] * ar[:-1] + Ft[0][:, 1:] * at_[:, 1:] - Ft[0][:, :-1] * at_[:, :-1]) / vo
        out[1][i0:i1] = -(Fr[1][1:] * ar[1:] - Fr[1][:-1] * ar[:-1] + Ft[2][:, 1:] * at_[:, 1:] - Ft[2][:, :-1] * at_[:, :-1]) / vo \
            + qi * vi * vi / rc_ + pi_ * SRC_R[i0:i1] - qi * GRAV[i0:i1]
        out[2][i0:i1] = -(Fr[2][1:] * ar[1:] - Fr[2][:-1] * ar[:-1] + Ft[1][:, 1:] * at_[:, 1:] - Ft[1][:, :-1] * at_[:, :-1]) / vo \
            - qi * ui * vi / rc_ + pi_ * SRC_T[i0:i1]
    return out


assert a.chunk > 0
RHS = lambda W_: rhs_chunked(W_, a.chunk)


def to_prim(U):
    q = np.maximum(U[0], FLOOR)
    return q, U[1] / q, U[2] / q


def dt_of(W):
    q, u, v = (x_[I] for x_ in W)
    c = np.sqrt(q / M2)
    drr = (re[1:] - re[:-1])[:, None]
    return 0.4 * min(np.min(drr / (np.abs(u) + c)), np.min(RC * dth / (np.abs(v) + c)))


def core_mass(rcore):
    return 2 * np.pi * float(np.sum(np.maximum(0.5 * (1 / RC - 1 / rcore), 0.0) * VOL))


# ---------------------------------------------------------------- init / resume
Wg = [np.zeros_like(Rg) for _ in range(3)]
ck = os.path.join(D, "state.npz")
info = {}
if CORE:
    mtarget = a.core / UN["Mu"]
    lo_, hi_ = a.rin, a.rout
    assert core_mass(hi_) > mtarget, "core does not fit in the domain"
    for _ in range(200):
        mid = 0.5 * (lo_ + hi_)
        lo_, hi_ = (mid, hi_) if core_mass(mid) < mtarget else (lo_, mid)
    rcore = 0.5 * (lo_ + hi_)
    info = dict(r_core=rcore, m_code=mtarget, m_grid=core_mass(rcore), qw_used=QWc, **UN)
if os.path.exists(ck):
    z_ = np.load(ck); U = [z_["q"], z_["mr"], z_["mt"]]; tnow = float(z_["t"]); nstep = int(z_["n"]); nsnap = int(z_["ns"])
    print(f"resume {tag} at t {tnow:.3f}", flush=True)
elif CORE:
    qh = np.maximum(0.5 * (1 / RC - 1 / rcore), 0.0)
    inside = qh > 0
    if a.reading == "static":
        qo, uo, vo_ = np.full_like(RC, FLOOR), 0 * RC, 0 * RC
    else:
        n_, ur_, vt_, _ = ballistic(RC, TC)
        qo = np.maximum(QWc * n_, FLOOR); uo = ur_; vo_ = vt_ * (SC / np.sin(TC[0]))[None, :]
    qh = qh * (1 + a.seed * np.cos(TC))                 # diagnostic seed (0 in every graded run)
    q0 = np.where(inside, qh, qo); u0 = np.where(inside, 0.0, uo); v0 = np.where(inside, 0.0, vo_)
    U = [q0.copy(), q0 * u0, q0 * v0]; tnow = 0.0; nstep = 0; nsnap = 0
else:
    r2, t2 = RC, TC
    if a.nowind:
        q0 = hedgehog_q(r2); u0 = 0 * r2; v0 = 0 * r2
    else:
        q0 = hedgehog_q(r2) if a.start == "hedgehog" else np.ones_like(r2)
        u0 = -CC[None, :] * np.ones_like(r2); v0 = SC[None, :] * np.ones_like(r2)
    U = [q0.copy(), q0 * u0, q0 * v0]; tnow = 0.0; nstep = 0; nsnap = 0

if CORE:
    SNAPS = [a.tend * f for f in (0.6, 0.7, 0.8, 0.9, 1.0)]
else:
    SNAPS = [a.tend * f for f in (0.8, 0.85, 0.9, 0.95, 1.0)] if a.tend >= 100 else [a.tend]
stop = {"flag": False}
signal.signal(signal.SIGTERM, lambda *_: stop.update(flag=True))


def save_ck():
    np.savez(ck + ".tmp.npz", q=U[0], mr=U[1], mt=U[2], t=tnow, n=nstep, ns=nsnap)
    os.replace(ck + ".tmp.npz", ck)


def full(Ui):
    q, u, v = to_prim(Ui)
    Wg[0][I] = q; Wg[1][I] = u; Wg[2][I] = v
    return Wg


def status(msg):
    line = f"{time.strftime('%Y-%m-%dT%H:%M:%S')} {msg}"
    with open(STATUS, "a") as fh:
        fh.write(line + "\n")
    print(line, flush=True)


T0 = time.monotonic(); lastck = T0
status(f"start {tag} NR {NR} NT {NT} t {tnow:.3f}")
while nsnap < len(SNAPS):
    W = full(U)
    dt = min(dt_of(W), SNAPS[nsnap] - tnow)
    k1 = RHS(W)
    U1 = [U[k] + dt * k1[k] for k in range(3)]
    W = full(U1)
    k2 = RHS(W)
    U = [0.5 * (U[k] + U1[k] + dt * k2[k]) for k in range(3)]
    U[0] = np.maximum(U[0], FLOOR)
    if CORE and a.reading == "N":                        # D2: velocity limiter in near-vacuum cells (reading N only)
        qn_ = U[0]; vac = qn_ < VAC_Q
        if np.any(vac):
            U[1] = np.where(vac, np.clip(U[1] / qn_, -VMAX, VMAX) * qn_, U[1])
            U[2] = np.where(vac, np.clip(U[2] / qn_, -VMAX, VMAX) * qn_, U[2])
    tnow += dt; nstep += 1
    if not np.all(np.isfinite(U[0])):
        json.dump(dict(tag=tag, error="non-finite", t=tnow, n=nstep), open(os.path.join(D, "error.json"), "w")); sys.exit(2)
    if tnow >= SNAPS[nsnap] - 1e-12:
        q, u, v = to_prim(U)
        if CORE:
            np.savez(os.path.join(D, f"snap_{nsnap:02d}.npz"), q=q, u=u, v=v, t=tnow, re=re, te=te, M=a.M, M2=M2,
                     core_kg=a.core, foot=a.foot, reading=a.reading, twin=a.twin, wind_mult=a.wind_mult,
                     m_sum=2 * np.pi * float(np.sum(q * VOL)), **{k_: v_ for k_, v_ in info.items()})
        else:
            np.savez(os.path.join(D, f"snap_{nsnap:02d}.npz"), q=q, u=u, v=v, t=tnow, re=re, te=te, M=a.M)
        nsnap += 1; save_ck()
        status(f"{tag} snap {nsnap}/{len(SNAPS)} t {tnow:.3f} steps {nstep} wall {time.monotonic() - T0:.0f}s")
    if nstep % 2000 == 0:
        rss_ = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 * 1024 if sys.platform == 'darwin' else 1024)
        if rss_ > a.rss_mb:
            save_ck(); status(f'RSS GUARD {tag}: peak {rss_:.0f} MB > {a.rss_mb:.0f} MB, checkpointed'); sys.exit(4)
        if time.monotonic() - lastck > 120:
            save_ck(); lastck = time.monotonic()
        status(f"{tag} t {tnow:.4f} dt {dt:.2e} steps {nstep} wall {time.monotonic() - T0:.0f}s rss {rss_:.0f}MB")
    if stop["flag"]:
        save_ck(); status(f"SIGTERM {tag}: checkpointed"); sys.exit(3)
json.dump(dict(tag=tag, t=tnow, steps=nstep, wall_s=time.monotonic() - T0, NR=NR, NT=NT, args=vars(a), info=info,
               rss_MB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 * 1024 if sys.platform == 'darwin' else 1024)),
          open(os.path.join(D, "done.json"), "w"), indent=1)
status(f"done {tag}")
